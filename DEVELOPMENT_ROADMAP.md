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
3. **Coherent investigation workbench.** Oriented graph/whole assembly/reference,
   explicit physical ends, intervals/dotplots/local alignment, original reads,
   marker/copy/neighbor drill-down, evidence export and reversible proposals.
   Test stale-selection protection, missing evidence, bounded computation and
   browser navigation. Two independent reviews; repair actionable findings.
4. **Authentic acceptance and handoff.** PI227687/Wm82.a6: ptg000031l component,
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

Pending discovery: exact authentic bundle paths, portable runtime dependencies,
reference/manifest adapters, UI acceptance coverage and transfer checklist.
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
