# Assembly investigation migration roadmap

Started 2026-10-24. Target: ChromoSort; read-only migration source: PanSpy
`843096913d6078abdb98a5ff2324baaf005c0dc5`. PanSpy, PanSeer, authentic inputs and
existing analysis results must remain unchanged. No PanSpy cleanup is authorized.

## Architecture and product decision

ChromoSort currently exposes file-based CLI stages, digest-bound input manifests,
review-event TSVs, explicit workflow plans, and a standalone manual dashboard.
The investigation is an optional `chromo investigate` local browser workbench,
with an internal indexed evidence engine and a ChromoSort-owned adapter. Its
cache/catalog is separate from curation inputs; exported findings are explicit
files. It must not become an alternate automatic sequence-edit executor.
Existing manual review selections and workflow decisions provide entry points.
Reference assignments remain processing outcomes, never biological validation.

One active source/contig/interval drives the graph, reference and sequence views.
A shallow evidence selector reveals overlap, unitig, read and candidate evidence
on demand. Resizable views and a popout support detailed examination. Coordinate
labels state native 0-based half-open intervals and orientation; original read
bases/qualities and recruited-subset scope remain visible. No nested explorers.

## Migration inventory

- Scientific modules: overlaps, reference_view, dotplot, sequence_view,
  unitig_intervals, unitig_sequences, read_support, read_flanks,
  read_marker_alignment, read_copies, unitig_neighbors.
- Supporting closure: GFA parsing, indexed topology, source/context revisions,
  background imports/evidence preparation, overview and bounded Project dispatch.
- Extract into a private ChromoSort package with baseline attribution and a narrow
  public adapter. No runtime import of PanSpy, no transplanted React application.
- Adapt regression tests, schema/response semantics, source binding and limits.
- Reuse authentic GFAs and reproducibility bundles read-only; build all active
  databases outside Git and cloud sync. Explicit sample and assembly-run context
  is mandatory for linked contig/unitig evidence.
- Preserve source records, reciprocal physical-end consolidation, conflicting
  CIGARs, uncertain correspondence and missing evidence.

## Milestones and validation gates

1. **Discovery and plan — complete.** Inspect ChromoSort architecture/workflows,
   source closure and real acceptance bundles; record integration boundaries.
2. **Independent scientific engine and adapter — complete.** Extract baseline source/tests;
   add CLI import/query/serve, source provenance and ChromoSort decision linkage.
   Run transferred regressions and integration checks. Two independent reviews.
3. **Coherent investigation workbench — complete.** Oriented graph/whole assembly/reference,
   explicit physical ends, intervals/dotplots/local alignment, original reads,
   marker/copy/neighbor drill-down, evidence export and reversible proposals.
   Test stale-selection protection, missing evidence, bounded computation and
   browser navigation. Two independent reviews; repair actionable findings.
4. **Authentic acceptance and handoff — complete.** PI227687/Wm82.a6: ptg000031l component,
   ptg000117l/243l/225l; utg005335l one-base difference; 15 C/T reads;
   utg001076l candidate and neighboring unitigs. Record commands, inputs, actual
   assertions, limitations and reviews. Run existing ChromoSort regression suite,
   packaging checks and migration checklist; commit significant milestones.

## Scientific acceptance constraints

A connection is not a validated scaffold join. Segment IDs are representation
identities. Exact correspondence, alignment-derived correspondence and approximate
reference projection must stay distinct. Count every exact anchor occurrence
before quality filtering; uniqueness in searched products is not biological
locus uniqueness. Overlapping reads do not establish single-molecule phase.
All edits are explicit reversible proposals; no graph/FASTA is mutated.

Preserve the authoritative conclusion: the 500-base context in utg001101l supports
a 117l-like left flank. Three recruited reads match it with mixed qualities.
The strongest illustrated read ends 8,674 bases before the first C/T marker.
None of the original 15 reads reaches neighbor-only sequence; unique genomic
origin remains unresolved. Never turn this into automatic assignment/scaffolding.

## Unresolved limits / completion record

Resolved through the milestone records below. Remaining deliberate scope limits
are recorded in `docs/assembly-migration-checklist.md`.
PanSpy's 241 backend tests and 11 focused browser checks are historical reference
only; they do not validate this integration. Baseline has no selected project
license: preserve owner-authorized migration attribution without inventing one.

### Milestone 1 completion — 2026-10-24

Extracted the private scientific closure and 204 transferred regressions. Added
assembly-only CLI/async loopback adapter, revision-bound findings and exact
manifest-sequence curation binding. Two independent code reviews are recorded in
`docs/reviews/assembly-migration/milestone1-review-{a,b}.md`; repaired parsed-file
identity races, fractional-coordinate acceptance, incomplete export, failed-import
exit status and a foreign pangenome finding/binding loophole. Regression suite
passed 393 tests at the first integrated checkpoint; subsequent targeted additions
also pass. Ruff and wheel/sdist packaging pass.

Authentic API acceptance also passes, including fresh complete-source minimap2
competitions. Details and reproducible commands are in
`docs/assembly-investigation-acceptance.md`. The interactive C/T signature search
and independent whole-source alternative mapping have explicitly different scopes.
UI acceptance and two independent UI reviews remain in progress.

### Milestones 2–4 completion — 2026-10-24

The workbench and real-data workflow are complete. Two independent UI reviews
verified repairs for fresh-import preparation, stale parameter/restore responses,
source-qualified candidate graphs, reference projection semantics, pagination,
comparison-bound landmarks, and readable original-base/quality evidence. Native
manifest reference imports now retain distinct reference frames and refuse stale
bindings; their extents are never labeled exact base correspondence.

Final validation: 406 current-working-tree Python tests, 14 synthetic browser
checks, 8 authentic browser steps, full authentic API plus complete-source
minimap2 acceptance, Ruff, smoke checks and package builds. Concurrent planner
changes in this shared checkout were not included in migration commits.

The durable project is outside Git/cloud sync at
`~/Library/Application Support/ChromoSort/PI227687-investigation`, with four saved
checkpoints and independent caches/receipts. `docs/assembly-migration-checklist.md`
records transferred, deliberately deferred and historical-format/data dependencies.
No PanSpy or PanSeer edits, data mutations, automatic assignments, scaffold joins,
CI changes, remote pushes or releases were performed. The 15-read origin remains
unresolved; the 8,674-base missing link is explicitly retained.

## FASTA-first workflow refinement (24 October 2026)

The flagship workflow starts with `eval assembly`, follows suspicious findings
through `investigate`, and uses explicit reviewed `sort`, `fix`, `gapfill` and
`scaffold` stages as appropriate. `plot` and the investigation server communicate
each stage. This is an iterative review cycle, not a mandatory linear pipeline.

Implementation milestones:

1. Sequence-preserving assembly evaluation, checked manifest generation and a
   stable native-contig review queue; FASTA-first investigation initialization
   with optional sequence-verified graph attachment.
2. Original FASTQ/gzip recruitment with exact bases/qualities, bounded output,
   explicit search scope, whole-input identity and reusable provenance. Distinguish
   local-window mappings from whole-assembly competition.
3. Source-bound findings exported into existing reviewed workflow decisions;
   explicit defer/no-edit outcomes; one existing apply executor and fresh-stage
   alignment requirements.
4. Synthetic and PI227687 validation, browser handoffs, two independent reviews,
   operator documentation and agent instructions. Validate original FASTQ on
   Sapelo2; never relabel the historical 213-read subset as a complete input run.

Large inputs/caches remain outside the repository and cloud sync. Preserve
existing landmark receipts and the unresolved C/T phase conclusion. No changes
to CI triggers, runners, storage or release publishing are needed.

Refinement status: milestones 1–3 implemented. Milestone 4 local validation and
both review passes completed: 447 Python tests, 15 synthetic browser checks,
four authentic browser handoffs and the real FASTA→graph→C/T→defer replay pass.
Original FASTQ validation is pending explicit Sapelo2 staging authorization after
automatic approval review rejected the source/recipe transfer; no Slurm job was
submitted and no fresh full-input success is claimed. Human/agent docs and the
opt-in full-input validation script are ready. The earlier durable PI227687
project is preserved; new validation artifacts live under `/private/tmp`.
