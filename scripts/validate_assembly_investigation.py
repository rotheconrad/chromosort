#!/usr/bin/env python3
"""Opt-in PI227687 acceptance, using ChromoSort's own investigation engine.

Authentic inputs are read-only. All sequences, indexes, receipts and alignments
are written to the explicitly selected local project, never to this repository.
This is an integration acceptance program, not a portable synthetic unit test.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

DATA = Path.home() / "Library/Application Support/PanSpy/data/LeeV3-all"
REFERENCE = Path.home() / "Library/CloudStorage/OneDrive-UniversityofGeorgia/Soybean/61_PanSeer_Tests/Lee/provenance/assembly_qc/PI227687"
HASHES = {
    "assembly/PI227687.bp.p_ctg.gfa": "b53c3d0ca98d0f05d3c90a94c95c3920dd1365f79d7bc59249eca1bfdd40ad30",
    "assembly/PI227687.bp.p_utg.gfa": "9520f13c55d2c5ad25e674d3e1cd90ee740bb428a90773429e3023d62fb809b0",
    "hifi-read-support-v016/reads.fastq": "e0fdaab9f34ce23b2dfcd673e89f22d15215d7e347ca6ad646d2a03d6899136b",
}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def dump(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    temporary.replace(path)


def rc(sequence):
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def fastq(path):
    reads = {}
    with path.open() as stream:
        while header := stream.readline():
            seq = stream.readline().strip()
            assert stream.readline().startswith("+")
            quality = stream.readline().strip()
            assert len(seq) == len(quality)
            name = header[1:].split()[0]
            assert name not in reads
            reads[name] = (seq, quality)
    return reads


def marked_base(row):
    indices = [i for i, flag in enumerate(row["marker_mask"]) if flag]
    assert len(indices) == 1
    i = indices[0]
    return row["aligned_sequence"][i], row["native_positions"][i], row["aligned_qualities"][i]


def verify_alignment(result):
    alignment = result.get("alignment", result)
    assert alignment["status"] == "aligned", alignment
    rows = result.get("rows", alignment.get("rows", []))
    assert rows
    for row in rows:
        assert row["aligned_sequence"].replace("-", "") == row["sequence"]
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--reference", type=Path, default=REFERENCE)
    parser.add_argument("--project", type=Path, default=Path("/private/tmp/chromosort-investigation-acceptance"))
    parser.add_argument("--skip-whole-source-mapping", action="store_true", help="Development only: omit the independent whole-source mapping acceptance")
    options = parser.parse_args()
    root, output = options.data.resolve(), options.project.resolve()
    repository = Path(__file__).resolve().parents[1]
    assert not output.is_relative_to(repository), "Acceptance output must remain outside the repository"
    assert not output.is_relative_to(root), "Acceptance must not write into the authentic input bundle"
    for executable in ("minimap2", "mafft"):
        if not shutil.which(executable):
            parser.error(f"{executable} must be on PATH")
    try:
        import ahocorasick  # noqa: F401 -- validate optional runtime dependency
    except ImportError:
        parser.error("Install pyahocorasick in the selected Python environment")
    from chromosort.investigation import Investigation
    from chromosort._assembly.gfa import DomainError

    started = time.monotonic()
    output.mkdir(parents=True, exist_ok=True)
    receipts = output / "acceptance"
    receipts.mkdir(exist_ok=True)
    report = {"status": "running", "engine": "chromosort._assembly.core.Project", "project": str(output), "input_sha256": {}, "checks": [], "queries": []}

    def check(name, condition, detail=None):
        assert condition, f"Acceptance failed: {name}: {detail}"
        report["checks"].append({"name": name, "passed": True, "detail": detail})
        print("PASS", name, flush=True)
        dump(receipts / "summary.json", report)

    for relative, expected in HASHES.items():
        actual = digest(root / relative)
        check("input hash " + relative, actual == expected)
        report["input_sha256"][relative] = actual
    reads = fastq(root / "hifi-read-support-v016/reads.fastq")
    check("retained original reads", len(reads) == 213 and sum(len(s) for s, _ in reads.values()) == 3548562)
    investigation = Investigation(output)
    project = investigation.engine
    report["public_api"] = "chromosort.investigation.Investigation.call"

    def call(operation, arguments, name=None):
        before = time.monotonic()
        result = investigation.call(operation, arguments)
        filename = (name or operation) + ".json"
        dump(receipts / filename, result)
        report["queries"].append({"operation": operation, "arguments": arguments, "result": filename, "seconds": round(time.monotonic() - before, 3)})
        dump(receipts / "summary.json", report)
        return result

    try:
        cards = []
        existing = {s["revision"]: s for s in project.call("inspect_project", {})["sources"]}
        for product, count, bases in (("p_ctg", 2572, 1096050566), ("p_utg", 6888, 1198658451)):
            source_path = root / f"assembly/PI227687.bp.{product}.gfa"
            source_hash = HASHES[f"assembly/PI227687.bp.{product}.gfa"]
            source = existing.get(source_hash)
            if source is None:
                print("INDEX", source_path, flush=True)
                source = project.index_gfa(source_path, f"PI227687 {product}", "assembly")
            source = call("set_source_context", {"source_id": source["id"], "expected_revision": source["context_revision"], "context": {"sample_id": "PI227687", "assembly_run_id": "LeeV3-all:PI227687.bp", "producer": "hifiasm", "product": product}}, "context-" + product)
            check(product + " sequence universe", source["segment_count"] == count and int(source["sequence_bases"]) == bases)
            state = call("prepare_graph_evidence", {"source_id": source["id"]}, "prepare-" + product)
            deadline = time.monotonic() + 600
            while state["state"] != "ready":
                assert state["state"] in ("queued", "running", "cancelling"), state
                assert time.monotonic() < deadline, "Graph evidence preparation exceeded ten minutes"
                time.sleep(1)
                state = investigation.call("inspect_graph_evidence", {"source_id": source["id"]})
            dump(receipts / ("evidence-" + product + ".json"), state)
            cards.append(source)
        contig, unitig = cards
        report["sources"] = cards
        binding = {"source_id": contig["id"], "unitig_source_id": unitig["id"], "expected_source_revision": contig["revision"], "expected_unitig_source_revision": unitig["revision"], "expected_context_revision": contig["context_revision"], "expected_unitig_context_revision": unitig["context_revision"]}
        selections = [{"source_id": contig["id"], "segment": "ptg000117l", "start": 74599, "end": 74699, "orientation": "+"}, {"source_id": unitig["id"], "segment": "utg005335l", "start": 31551, "end": 31652, "orientation": "-"}]
        base_args = dict(binding, selections=selections)
        # Rebind the import manifest to this fresh catalog; FASTQ bytes stay exact.
        bundle = output / "read-bundle"
        bundle.mkdir(exist_ok=True)
        shutil.copyfile(root / "hifi-read-support-v016/reads.fastq", bundle / "reads.fastq")
        manifest = json.loads((root / "hifi-read-support-v016/manifest.json").read_text())
        old_ids = (manifest["source_id"], manifest["unitig_source_id"])
        manifest.update({k.removeprefix("expected_"): v for k, v in binding.items()})
        translations = dict(zip(old_ids, (contig["id"], unitig["id"])))
        for window in manifest["provenance"]["recruitment_windows"]:
            window["source_id"] = translations[window["source_id"]]
        manifest["provenance"]["chromosort_acceptance_rebinding"] = {"original_manifest": str(root / "hifi-read-support-v016/manifest.json"), "original_manifest_sha256": digest(root / "hifi-read-support-v016/manifest.json"), "note": "Only local catalog/context binding changed. Original reads, recruitment scope and provenance retained."}
        dump(bundle / "manifest.json", manifest)
        call("import_read_evidence", dict(binding, directory=str(bundle)))
        call("import_reference_evidence", {"source_id": contig["id"], "directory": str(options.reference.resolve())})
        neighborhood = call("query_neighborhood", {"source_id": contig["id"], "seed": "ptg000031l", "max_nodes": 20})
        check("primary four-node component", {n["id"] for n in neighborhood["nodes"]} == {"ptg000031l", "ptg000034l", "ptg000117l", "ptg000243l"})
        overlaps = call("query_overlaps", {"source_id": contig["id"], "node_ids": ["ptg000031l", "ptg000034l", "ptg000117l", "ptg000243l"], "verify": True})
        check("four physical connections", len(overlaps["connections"]) == 4 and sum(c["record_count"] for c in overlaps["connections"]) == 8)
        check("source overlap sequence verification", all(c["verification"]["literal_equal"] for c in overlaps["connections"]))
        reference = call("query_reference_evidence", {"source_id": contig["id"], "node_ids": ["ptg000031l", "ptg000117l", "ptg000243l", "ptg000225l"]})
        assignments = {n["segment"]: n["assignment"] for n in reference["nodes"]}
        check("reference processing decisions", assignments["ptg000117l"]["status"] == "duplicate_overlap" and assignments["ptg000243l"]["status"] == "below_min_aligned_bp" and assignments["ptg000225l"]["kept"] == "yes" and all(a["assigned_ref"] == "Gm06" for a in assignments.values()))
        check("reference blocks explicitly lack base alignment", all(not b["has_base_alignment"] for b in reference["blocks"]))
        call("query_utg_intervals", {"source_id": contig["id"], "unitig_source_id": unitig["id"], "node_ids": ["ptg000117l", "ptg000243l", "ptg000225l"]})
        insertion = call("query_unitig_alignment", dict(base_args, align=True))
        rows = verify_alignment(insertion)
        differences = [(a, b) for a, b in zip(rows[0]["aligned_sequence"], rows[1]["aligned_sequence"]) if a != b]
        check("reverse unitig insertion", differences == [("-", "T")])
        support = call("query_read_support", dict(base_args, align=False))
        check("exact-window classification", support["counts"]["contig_exact"] == 45 and support["counts"]["unitig_exact"] == 0 and support["counts"]["other"] == 114 and support["counts"]["not_spanning"] == 54, support["counts"])
        conflicts = call("query_read_support", dict(base_args, align=False, comparison_contig="ptg000225l", flank_bases=20000, flank_filter="conflicting", display_limit=40), "conflicting-reads")
        cohort = {r["name"] for r in conflicts["read_rows"]}
        check("15 conflicting reads without truncation", len(cohort) == 15 and conflicts["remaining_reads"] == 0)
        markers = sum(len(e["markers"]) for row in conflicts["read_rows"] for e in row["flank_support"]["evidence"].values())
        check("36 marker words retained", markers == 36)
        check("third exact local sequence", conflicts["counts"]["comparison_exact"] == 26)
        copy_args = dict(base_args, comparison_contig="ptg000225l", expected_reads_sha256=HASHES["hifi-read-support-v016/reads.fastq"], sites=[{"position": 66421, "base": "C"}, {"position": 75512, "base": "T"}], flank_bases=20000)
        copies = call("query_read_copies", copy_args)
        check("whole-source signature scan", copies["scan"]["complete"] and copies["scan"]["segments_scanned"] == 9460 and copies["scan"]["bases_scanned"] == 2294709017)
        candidate = next(c for c in copies["candidates"] if c["segment"] == "utg001076l")
        check("1076 signature", candidate["site_positions"] == [20242, 29335] and candidate["site_bases"] == ["C", "T"])
        check("1076 best returned candidate fit", copies["long_read_alignment"]["status"] == "ready" and all(candidate["id"] in r["best_alignment_candidate_ids"] for r in copies["reads"]))
        allele_calls = []
        for name in sorted(cohort):
            for site, expected in enumerate("CT"):
                result = call("query_read_copy_alignment", dict(copy_args, candidate_id=candidate["id"], read_name=name, site_index=site, padding=50), f"candidate-{name.split('/')[-2]}-site-{site}")
                row = next(r for r in verify_alignment(result) if r["role"] == "read")
                base, pos, quality = marked_base(row)
                native = reads[name][0][pos]
                check("C/T original base " + name + ":" + str(site), base == expected and native == (base if row["orientation"] == "+" else rc(base)) and ord(reads[name][1][pos]) - 33 == quality)
                allele_calls.append({"name": name, "site": site, "base": base, "native_position": pos, "quality": quality, "localization": result.get("read_localization")})
        dump(receipts / "ct-allele-calls.json", allele_calls)
        neighbor_args = dict(copy_args, seed_unitig="utg001076l")
        neighbors = call("query_unitig_neighbors", neighbor_args)
        call("query_neighborhood", {"source_id": unitig["id"], "seed": "utg001776l", "max_nodes": 20}, "alternative-1776-neighborhood")
        check("neighbor complete uniqueness scan", neighbors["scan"]["complete"] and neighbors["scan"]["segments_scanned"] == 9460)
        check("15 reads do not bridge neighbors", all(not r["in_conflicting_group"] for c in neighbors["connections"] for r in c["neighbor_boundary_reads"]))
        anchor = next(a for a in neighbors["anchors"] if a["segment"] == "utg001101l" and a["start"] == 29500 and a["end"] == 30000)
        check("500-bp exact unique context", anchor["counts_complete"] and anchor["source_occurrences"] == {"contig": 1, "unitig": 1} and len(anchor["reads"]) == 3)
        expected_qualities = {"33490082": 40, "34998168": 17, "39324813": 10}
        for r in anchor["reads"]:
            name = r["name"]
            result = call("query_unitig_neighbor_alignment", dict(neighbor_args, segment="utg001101l", position=29748, read_name=name, padding=50), "neighbor-base-" + name.split("/")[-2])
            row = next(r for r in verify_alignment(result) if r["role"] == "read")
            base, pos, quality = marked_base(row)
            check("neighbor original base " + name, base == "A" and quality == expected_qualities[name.split("/")[-2]] and ord(reads[name][1][pos]) - 33 == quality)
        left = next(s for s in neighbors["segments"] if s["segment"] == "utg001101l")
        example = max((r for r in left["read_alignments"] if "/33490082/" in r["name"]), key=lambda r: r["alignment_score"])
        shared_end = example["target_end"] - 43271
        check("unresolved 8674-bp phase gap", shared_end == 11568 and 20242 - shared_end == 8674)
        verify_source_correspondence(root, check)
        for changes in ({"expected_reads_sha256": "0" * 64}, {"expected_source_revision": "stale"}, {"expected_unitig_context_revision": 999}):
            try:
                investigation.call("query_read_copies", dict(copy_args, **changes))
            except DomainError:
                check("stale binding rejected " + next(iter(changes)), True)
            else:
                raise AssertionError("Stale scientific evidence accepted")
        dump(receipts / "query-examples.json", {"project": str(output), "sources": cards, "read_support": dict(base_args, comparison_contig="ptg000225l", flank_bases=20000, flank_filter="conflicting", display_limit=40, align=False), "read_copies": copy_args, "neighbors": neighbor_args, "copy_alignment": dict(copy_args, candidate_id=candidate["id"], read_name=sorted(cohort)[0], site_index=0, padding=50)})
        if not options.skip_whole_source_mapping:
            whole_source_acceptance(root, receipts, cohort, reads, check)
        report["whole_source_mapping_executed"] = not options.skip_whole_source_mapping
        report["status"] = "passed" if not options.skip_whole_source_mapping else "api_passed_whole_source_mapping_skipped"
        report["elapsed_seconds"] = round(time.monotonic() - started, 3)
        dump(receipts / "summary.json", report)
        print(json.dumps({k: report[k] for k in ("status", "project", "elapsed_seconds")}), flush=True)
    finally:
        investigation.close()


def verify_source_correspondence(root, check):
    sequences = {}
    names = {"ptg000117l", "ptg000225l", "utg001076l", "utg001101l", "utg001673l", "utg001776l"}
    for product in ("p_ctg", "p_utg"):
        with (root / f"assembly/PI227687.bp.{product}.gfa").open() as stream:
            for line in stream:
                if line.startswith("S\t"):
                    fields = line.rstrip().split("\t")
                    if fields[1] in names:
                        sequences[fields[1]] = fields[2]
    check("1673 is an identical representation of 225", sequences["utg001673l"] == sequences["ptg000225l"])
    check("1776 reverse sequence correspondence", sequences["utg001776l"] == rc(sequences["ptg000117l"][43288:89478]))
    check("1101 exact correspondence and overlap", sequences["utg001101l"] == sequences["ptg000117l"][2908:63044] and sequences["utg001101l"][43271:60136] == sequences["utg001076l"][:16865])
    edited = sequences["ptg000117l"][46179:92288]
    edited = edited[:20242] + "C" + edited[20243:]
    edited = edited[:22245] + "T" + edited[22246:]
    edited = edited[:28419] + "AT" + edited[28419:]
    check("1076 two substitutions and AT insertion", edited == sequences["utg001076l"])


def whole_source_acceptance(root, receipts, cohort, reads, check):
    """Independent minimap2 competition uses every sequence, unlike UI queries."""
    version = subprocess.check_output(["minimap2", "--version"], text=True).strip()
    summary_path = receipts / "whole-source-mapping.json"
    identity = {"inputs": HASHES, "version": version, "cohort": sorted(cohort), "options": ["-c", "--cs=long", "--secondary=yes", "-N", "100", "-p", "0.5", "-I", "4G", "-t", "4"]}
    previous = json.loads(summary_path.read_text()) if summary_path.exists() else {}
    if previous.get("identity") == identity:
        rows = previous["rows"]
    else:
        rows = {}
        with tempfile.TemporaryDirectory(prefix="whole-source-", dir=receipts) as temporary:
            folder = Path(temporary)
            selected = folder / "conflicting.fastq"
            selected.write_text("".join("@" + n + "\n" + reads[n][0] + "\n+\n" + reads[n][1] + "\n" for n in sorted(cohort)))
            for product, role in (("p_ctg", "contig"), ("p_utg", "unitig")):
                fasta = folder / (role + ".fa")
                with (root / f"assembly/PI227687.bp.{product}.gfa").open() as src, fasta.open("w") as dest:
                    for line in src:
                        if line.startswith("S\t"):
                            fields = line.rstrip().split("\t")
                            if fields[2] != "*":
                                dest.write(">" + fields[1] + "\n" + fields[2] + "\n")
                cohorts = [("conflicting", selected)]
                if role == "unitig":
                    cohorts.append(("all", root / "hifi-read-support-v016/reads.fastq"))
                for label, query in cohorts:
                    key = role + "-" + label
                    paf = receipts / ("whole-" + key + ".paf")
                    cmd = ["minimap2", "-x", "map-hifi", *identity["options"], str(fasta), str(query)]
                    print("MAP", key, "against complete source", flush=True)
                    with paf.open("w") as out, paf.with_suffix(".log").open("w") as err:
                        subprocess.run(cmd, stdout=out, stderr=err, check=True)
                    rows[key] = []
                    for line in paf.read_text().splitlines():
                        f = line.split("\t")
                        tags = {t.split(":", 2)[0]: t.split(":", 2)[2] for t in f[12:]}
                        rows[key].append({"name": f[0], "read_length": int(f[1]), "read_start": int(f[2]), "read_end": int(f[3]), "strand": f[4], "target": f[5], "target_start": int(f[7]), "target_end": int(f[8]), "mapq": int(f[11]), "score": int(tags["AS"]), "cigar": tags["cg"]})
                fasta.unlink()
        dump(summary_path, {"identity": identity, "rows": rows})
    for name in sorted(cohort):
        matches = [r for r in rows["unitig-conflicting"] if r["name"] == name]
        target = max((r for r in matches if r["target"] == "utg001076l"), key=lambda r: r["score"])
        check("whole-source 1076 full best fit " + name, target["read_start"] == 0 and target["read_end"] == target["read_length"] and target["score"] == max(r["score"] for r in matches) and 2 <= target["mapq"] <= 10)
        calls = []
        for position, expected in ((20242, "C"), (22245, "T"), (28419, "A"), (28420, "T"), (29335, "T")):
            step = 1 if target["strand"] == "+" else -1
            query_pos = target["read_start"] if step == 1 else target["read_end"] - 1
            target_pos = target["target_start"]
            observed = None
            for size, op in re.findall(r"(\d+)([MID=X])", target["cigar"]):
                size = int(size)
                if op in "M=X":
                    if target_pos <= position < target_pos + size:
                        native = query_pos + step * (position - target_pos)
                        base = reads[name][0][native]
                        observed = {"position": position, "native_read_position": native, "base": base if step == 1 else rc(base), "quality": ord(reads[name][1][native]) - 33}
                        break
                    query_pos += step * size
                    target_pos += size
                elif op == "I":
                    query_pos += step * size
                else:
                    target_pos += size
            assert observed and observed["base"] == expected, (name, position, observed)
            calls.append(observed)
        target["original_read_calls"] = calls
    dump(receipts / "whole-source-original-base-calls.json", [{"name": r["name"], "calls": r["original_read_calls"]} for r in rows["unitig-conflicting"] if "original_read_calls" in r])
    check("all 15 reads support additional 1076 edits", sum("original_read_calls" in r for r in rows["unitig-conflicting"]) == 15)
    targets = {r["target"] for r in rows["unitig-conflicting"]}
    check("whole-source competing unitigs", targets == {"utg001076l", "utg001673l", "utg001776l", "utg005335l"})
    for target, boundary, mapped, reaches, crosses in (("utg001101l", 43271, 17, 15, 9), ("utg005335l", 13961, 168, 20, 20)):
        selected = [r for r in rows["unitig-all"] if r["target"] == target]
        names = {r["name"] for r in selected}
        only = {r["name"] for r in selected if r["target_start"] < boundary}
        crossing = {r["name"] for r in selected if r["target_start"] < boundary < r["target_end"]}
        check("whole-source neighbor reach " + target, (len(names), len(only), len(crossing)) == (mapped, reaches, crosses) and not crossing & cohort, {"mapped": len(names), "neighbor_only": len(only), "crossing": len(crossing)})


if __name__ == "__main__":
    main()
