---
title: Assembly investigation
description: Follow oriented graph evidence through reference placements, unitigs and original HiFi reads.
---

# chromo investigate

Use the assembly investigation workbench to follow one selected contig from its
physical graph ends into reference placements, local sequence alignments,
contributing unitigs and original HiFi read evidence. Findings, landmarks and
proposals are saved separately from source data. Nothing in this command applies
a scaffold join, edits sequence, or assigns a biological origin to a read.

## Install and launch

The optional engine runs on macOS/Linux and uses minimap2 and MAFFT for bounded
alignments. Install the Python dependency in the same environment as ChromoSort:

```bash
python -m pip install -e '.[assembly]'
# Install minimap2 and mafft using your existing conda/Pixi/Homebrew environment.
chromo investigate --project "$HOME/Library/Application Support/ChromoSort/PI227687" \
  init --evaluation /analysis/evaluation --sample PI227687 --run LeeV3 \
  --producer hifiasm
chromo serve --project "$HOME/Library/Application Support/ChromoSort/PI227687"
```

Start with `chromo eval assembly` as described in the [FASTA-first workflow](../fasta-first-workflow.md). A graph is optional during initialization; `attach-graph` adds exact matching topology later, and `import` adds unitig products.

Open the printed loopback URL. Its token authorizes this local session; keep it
local. File/folder discovery is bounded, imports run in the background, and source
snapshots and indexes live in the project directory. Keep that directory outside
Git and cloud sync. Original inputs are only read. Sample and assembly-run labels
are declarations; filenames alone do not establish relatedness. Recognized
HiFiASM product suffixes are proposed automatically; verify source organization
before linking contigs and unitigs. Query results carry exact source and context
revisions. Original HiFi read bundles also carry recruitment and checksum bindings.

## One selection, progressively deeper evidence

Select a source and contig, or select a contig from the whole-assembly overview.
The oriented neighborhood shows native left/right ends and preserves distinct
physical end connections, even when two connections share the same contig pair.
Open overlap evidence to see original reciprocal records, CIGARs, differing
claims and literal suffix/prefix verification. Reciprocal records are not
independent read support; a graph edge is not a validated scaffold join.

Reference placements show reported blocks and filtering outcomes, including
unplaced components and reference neighbors outside the graph component.
A PAF without base-level alignment does not support exact base projection.
Follow unitig contributions into alignment-derived correspondences, select a
bounded native window, inspect its dotplot, then request a local alignment.
Native sequence coordinates are **0-based half-open**, before strand orientation.
ChromoSort's existing review tables retain their **1-based closed** coordinates.

Original read evidence preserves bases, native read coordinates and qualities.
The recruited subset is not whole-run coverage. Marker filters, competing-copy
searches and neighboring-unitig evidence reveal alternatives without assigning
origin. Exact uniqueness in searched assembly products is not biological locus
uniqueness. Chains of overlapping reads do not establish single-molecule phase.

The evidence area is resizable, with a popout for detailed inspection. Changing
the active selection invalidates old asynchronous results. Import/preparation
jobs have cancellation; bounded alignment/search calls run on one worker and
finish or time out. Changing selection discards their display, not their work.

## Reference and read evidence

The migrated source-bound reference importer accepts a ChromoSort output bundle
containing `sha256.txt` (with exactly one `source.fa` checksum),
`sorted.contig_assignments.tsv`, `before.paf`, and `sorted.run_summary.txt`.
It reconstructs the original graph FASTA and verifies the checksum, lengths,
assignments and PAF coordinates before publishing the cache. The UI provides
imports; the equivalent reproducible API uses an argument JSON file:

```bash
chromo investigate --project /local/cache query import_reference_evidence \
  --arguments reference-import.json
```

`reference-import.json` contains `source_id` and the absolute bundle `directory`.
Read imports accept the compatible `panspy-hifi-read-evidence-v1` bundle format;
this historical schema name does not require the PanSpy application. Do not
rewrite an original bundle to change context revisions. Make a new explicitly
rebound manifest when necessary, preserve the original FASTQ checksum and record
the derivation. Source snapshots and read content remain immutable.

## Link existing ChromoSort decisions

```bash
chromo investigate --project /local/cache bind-curation \
  --source SOURCE_ID --manifest /analysis/manifest.json --scan-dir /analysis/scan
```

The manifest uses `chromosort-input-v1`. Binding checks every graph segment
against the manifest assembly by sequence digest, then checks the existing input
and decision fingerprints. Same segment names or lengths are insufficient.
Standalone `--assignments` and `--decisions` can replace the scan-directory
convenience; every attached row must contain the matching `assembly_sha256`.
Changed inputs invalidate the displayed decision binding. Binding also indexes
all checked manifest alignments into the reference view, retaining labeled
reference identities and alternative blocks. The shared ChromoSort `Segment`
model provides 1-based closed extents; this adapter explicitly converts them to
0-based half-open intervals. It does not invent CIGARs or base-level projections.
Raw PAF/coords inputs and their checksums remain in the provenance record.

Pass the launched URL with its `source` selection to `chromo manual
--investigation-url URL` to open the selected native contig/interval and associated
event. The workbench verifies the linked assembly checksum against its binding.
A renamed or reversed manual piece still links to its original native source.

Save a finding or landmark with source revisions, selection and evidence.
Proposals start pending; withdraw/restore them without changing sources. Export
all records with:

```bash
chromo investigate --project /local/cache export --output findings.json
```

Exports preserve evidence snapshots and their limitations. User-saved claims are
not automatically revalidated scientific conclusions. Applying a sequence change
still requires an explicit existing reviewed ChromoSort command and fresh
alignment afterward. There is no implicit proposal-to-scaffold executor.

## Validation and limits

See the [migration roadmap](../../DEVELOPMENT_ROADMAP.md),
[engine provenance](../assembly-engine-provenance.md),
[real-data acceptance](../assembly-investigation-acceptance.md), and
[migration checklist](../assembly-migration-checklist.md).

The first real-data case follows PI227687 against Wm82.a6 from `ptg000031l`
through the 117l/243l/225l comparison, `utg005335l`, the 15 C/T reads, candidate
`utg001076l` and its neighbors. The 500-base context in `utg001101l` supports a
117l-like left flank in three recruited reads with mixed qualities. The strongest
illustrated read stops 8,674 bases before the first C/T marker. No original C/T
read reaches neighbor-only sequence. Genomic origin remains unresolved.

## FASTA-first entry, recruitment and reviewed handoff

Use `init --evaluation DIR` (or `--manifest` / `--assembly-fasta`) before `serve`. Add exact contig topology with `attach-graph`; recruit original FASTQ with `recruit`; attach the cohort to a unitig comparison with `attach-reads`; export explicit decisions with `review`. The browser Saved panel provides the same review handoff. See the complete [FASTA-first workflow](../fasta-first-workflow.md) for executable recipes, provenance and limits.
