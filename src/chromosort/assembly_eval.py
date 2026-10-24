"""FASTA-first, sequence-preserving evaluation and investigation launch queue."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

from . import __version__
from .manifest import InputBundle
from .multireference import write_tsv
from .provenance import check_digest, file_record, stable_id, write_json
from .reference_order import scan_fasta_lengths, main as sort_main


def single_reference_manifest(assembly, reference, paf, sample, command=None):
    assembly, reference, paf = (Path(p).expanduser().resolve() for p in (assembly, reference, paf))
    a, r, e = file_record(assembly), file_record(reference), file_record(paf)
    records, _ = scan_fasta_lengths(reference)
    return {"schema": "chromosort-input-v1", "assembly": {**a, "sample_id": sample, "stage": "input"},
            "references": [{"reference_id": "reference", "fasta": str(reference), "sha256": r["sha256"], "role": "backbone"}],
            "reference_sequences": [{"reference_id": "reference", "sequence_id": rec.name,
                "chromosome": rec.name, "output_group": sample, "backbone": True} for rec in records],
            "evidence": [{"evidence_id": "reference-alignment", "kind": "assembly_paf", **e,
                "assembly_sha256": a["sha256"], "reference_id": "reference", "reference_sha256": r["sha256"],
                "command": command or [], "provenance_status": "user_declared_existing_alignment"}]}


def write_dashboard(path, rows, digest):
    data = json.dumps(rows).replace("<", "\\u003c")
    content = """<!doctype html><html lang="en"><meta charset="utf-8"><title>ChromoSort assembly evaluation</title>
<style>body{font:16px system-ui;max-width:1200px;margin:30px auto;padding:24px;color:#234}table{border-collapse:collapse;width:100%}th,td{text-align:left;padding:12px;border-bottom:1px solid #ccd}input{width:95%;padding:10px}a{color:#176958}code{word-break:break-all}</style>
<h1>Assembly evaluation</h1><p>All input sequence is preserved. These findings request investigation; none proposes a cut or join.</p>
<p><a href="placement.contig_assignments.tsv">All placements</a> · <a href="placement.reference_candidates.tsv">Alternative placements</a> · <a href="decisions.tsv">Review queue TSV</a> · <a href="eval.json">Provenance</a></p>
<p>Initialize an investigation with <code>chromo investigate --project /local/project init --evaluation EVALUATION_DIRECTORY --sample SAMPLE --run RUN</code>, then run <code>chromo investigate --project /local/project serve</code>.</p>
<label>Paste the local investigation launch URL (including its token and source)<input id="launch" placeholder="http://127.0.0.1:PORT/#token=...&amp;source=..."></label><p id="status">The URL stays in this page; it is not saved or sent to another service.</p>
<table><thead><tr><th>Native contig</th><th>Reason to inspect</th><th>Handoff</th></tr></thead><tbody id="rows"></tbody></table>
<p>Review does not establish biological correctness. Preserve original read qualities, competing mappings and unresolved evidence. Realign after any changed FASTA.</p>
<script>const rows=__ROWS__,digest=__DIGEST__;
const esc=v=>String(v).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
document.getElementById('rows').innerHTML=rows.map((r,i)=>`<tr><td>${esc(r.target)}</td><td>${esc(r.reason)}</td><td><a href="#" data-index="${i}">Investigate</a></td></tr>`).join('');
document.getElementById('rows').onclick=e=>{const a=e.target.closest('[data-index]');if(!a)return;e.preventDefault();try{const u=new URL(document.getElementById('launch').value);if(u.protocol!=='http:'||u.hostname!=='127.0.0.1'||u.username||u.password)throw Error('Use the printed local 127.0.0.1 launch URL.');const p=new URLSearchParams(u.hash.slice(1));if(!p.get('token')||!p.get('source'))throw Error('Launch URL must include token and source.');const r=rows[Number(a.dataset.index)];p.set('contig',r.target);p.set('event',r.event_id);p.set('assembly_sha256',digest);p.delete('start');p.delete('end');u.hash=p.toString();window.open(u.href,'_blank','noopener');}catch(error){document.getElementById('status').textContent=error.message;}};</script></html>"""
    Path(path).write_text(content.replace("__DIGEST__", json.dumps(digest)).replace("__ROWS__", data))


def checked_bundle(path):
    """Pin metadata before parsing; never bless bytes replaced during validation."""
    path = Path(path).resolve()
    pinned = {str(path): file_record(path)}
    document = json.loads(path.read_text())
    for field in ('references', 'reference_sequences'):
        if isinstance(document.get(field), str):
            table = (path.parent / document[field]).resolve()
            pinned[str(table)] = file_record(table)
    bundle = InputBundle(path)
    expected = {str(bundle.assembly): bundle.assembly_digest,
                **{str(fasta): bundle.reference_digests[rid] for rid, fasta in bundle.reference_files.items()}}
    for item in bundle.evidence:
        expected[str(bundle.resolve(item['path']))] = item['sha256']
        if item.get('index_path'):
            expected[str(bundle.resolve(item['index_path']))] = item['index_sha256']
    for source, digest in expected.items():
        pinned[source] = {'path': source, 'sha256': digest}
    for item in pinned.values():
        check_digest(item['path'], item['sha256'])
    return bundle, list(pinned.values())


def run(args):
    from .workflow import DECISION_COLUMNS
    if args.min_aligned_bp < 1 or not 0 <= args.min_query_cov <= 1 or not 0 <= args.min_mapq <= 255:
        raise ValueError("Invalid evaluation alignment thresholds")
    out = Path(args.output_dir).expanduser().resolve()
    if out.exists():
        raise ValueError("Choose a new evaluation directory; existing evidence is never overwritten")
    if args.manifest:
        if args.ref_fasta or args.paf or args.assembly_fasta:
            raise ValueError("Use either --manifest or --assembly-fasta/--ref-fasta/--paf")
        bundle, inputs = checked_bundle(args.manifest)
    else:
        if not all((args.assembly_fasta, args.ref_fasta, args.paf, args.sample)):
            raise ValueError("Supply --manifest or --assembly-fasta, --ref-fasta, --paf and --sample")
        document = single_reference_manifest(args.assembly_fasta, args.ref_fasta, args.paf, args.sample,
                                             args.alignment_command)
        out.mkdir(parents=True)
        write_json(out / "manifest.json", document)
        bundle, inputs = checked_bundle(out / "manifest.json")
    if args.contigs and set(args.contigs) - set(bundle.query_by_name):
        raise ValueError("Requested contigs are absent from the exact assembly FASTA")
    if not any(e['kind'] in ('assembly_paf', 'assembly_coords') for e in bundle.evidence):
        raise ValueError("Assembly evaluation requires reference alignment evidence")
    out.mkdir(parents=True, exist_ok=True)
    sort_args = ["--manifest", str(bundle.path), "--retain-all", "--reports-only",
                 "--min-aligned-bp", str(args.min_aligned_bp), "--min-query-cov", str(args.min_query_cov),
                 "--min-mapq", str(args.min_mapq), "-o", str(out / "placement")]
    if args.include_secondary_paf:
        sort_args.append("--include-secondary-paf")
    sort_main(sort_args)
    with (out / "placement.contig_assignments.tsv").open() as handle:
        placements = list(csv.DictReader(handle, delimiter="\t"))
    if (len(placements) != len(bundle.query_records)
            or {p['contig'] for p in placements} != set(bundle.query_by_name)
            or any(p['kept'] != 'yes' for p in placements)):
        raise ValueError('Evaluation must retain every input contig exactly once')
    # A strong main placement can hide a smaller suspicious placement. Group by
    # declared biological output frame; alternative references are not votes.
    aligned_groups = defaultdict(set)
    with (out / "placement.reference_candidates.tsv").open() as handle:
        for candidate in csv.DictReader(handle, delimiter="\t"):
            if int(candidate['merged_query_bp']) >= args.min_aligned_bp:
                aligned_groups[candidate['contig']].add(tuple(candidate[k] for k in
                    ('output_group', 'chromosome', 'subgenome', 'copy_label')))
    rows = []
    for item in placements:
        reasons = []
        if item['partition'] != 'placed':
            reasons.append(item['status'])
        if item['scaffold_conflict'] != '.':
            reasons.append(item['scaffold_conflict'])
        if item['reference_disagreement'] != '.':
            reasons.append('orientation_disagreement_between_reference_frames')
        if len(aligned_groups[item['contig']]) > 1:
            reasons.append('multiple_reference_groups_with_alignment')
        if item['contig'] in (args.contigs or []):
            reasons.append('user_requested_investigation')
        if not reasons:
            continue
        rows.append({"schema": "chromosort-decision-v1",
            "event_id": stable_id("decision", bundle.assembly_digest, item['contig'], "assembly_inspection"),
            "target": item['contig'], "action": "inspect", "proposed_position": 0, "position": 0,
            "decision": "pending", "reason": '; '.join(reasons), "reviewer": "", "notes": "",
            "assembly_sha256": bundle.assembly_digest})
    write_tsv(out / "decisions.tsv", rows, DECISION_COLUMNS)
    write_dashboard(out / "index.html", rows, bundle.assembly_digest)
    for entry in inputs:
        check_digest(entry['path'], entry['sha256'])
    record = {"schema": "chromosort-scan-v1", "chromosort_version": __version__,
        "manifest": next(p for p in inputs if p["path"] == str(bundle.path)),
        "assembly": next(p for p in inputs if p["path"] == str(bundle.assembly)), "inputs": inputs,
        "parameters": vars(args), "proposals": rows, "decision_columns": DECISION_COLUMNS,
        "state": "awaiting_human_decisions", "figures": [], "evaluation_kind": "assembly_placement_inspection"}
    # Publish the replayable scan marker only after all outputs and identities pass.
    write_json(out / "scan.json", record)
    summary = {"schema": "chromosort-assembly-evaluation-v1", "scan": file_record(out / "scan.json"),
        "assembly_sha256": bundle.assembly_digest, "input_contigs": len(bundle.query_records),
        "input_bases": sum(r.length for r in bundle.query_records), "findings": len(rows),
        "sequence_changed": False, "all_input_records_retained": all(p['kept'] == 'yes' for p in placements),
        "limits": ["Placement thresholds nominate review; they do not establish correctness or remove sequence.",
                   "This entry point reports placement, ambiguity and overlapping copies. Use eval fix for detailed breakpoint/inversion planning.",
                   "Existing alignment identities are user declarations; alignment generation is not independently proven."]}
    write_json(out / "eval.json", summary)
    return summary


def main(argv=None, prog=None):
    parser = argparse.ArgumentParser(prog=prog, description='Evaluate original assembly placement without filtering or editing FASTA.')
    parser.add_argument('--manifest')
    parser.add_argument('--assembly-fasta')
    parser.add_argument('--ref-fasta')
    parser.add_argument('--paf')
    parser.add_argument('--sample')
    parser.add_argument('--alignment-command', nargs='+', help='Original aligner argv for provenance; not executed')
    parser.add_argument('--output-dir', required=True)
    parser.add_argument('--contigs', nargs='+', help='Also nominate these native contigs for investigation')
    parser.add_argument('--min-aligned-bp', type=int, default=100000)
    parser.add_argument('--min-query-cov', type=float, default=.5)
    parser.add_argument('--min-mapq', type=int, default=0)
    parser.add_argument('--include-secondary-paf', action='store_true')
    result = run(parser.parse_args(argv))
    print(json.dumps(result, indent=2))
    return result
