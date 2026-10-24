---
title: Assembly migration checklist
---

# Assembly migration checklist

Migration source: PanSpy `843096913d6078abdb98a5ff2324baaf005c0dc5`.
Target: ChromoSort's optional assembly investigation workbench.
Validated 2026-10-24. PanSpy and PanSeer were not modified.

| Capability | Disposition | ChromoSort surface / evidence |
| --- | --- | --- |
| File/folder discovery and background HiFiASM imports | Transferred | Explicit sample/run/product context, bounded discovery, indexed immutable snapshots, progress/cancel/retry |
| Whole assembly and chromosome/reference overview | Transferred | Reference group filtering, component paging, explicit unplaced context |
| Oriented segment bars and native physical ends | Adapted | One primary selection, orientation markings, reciprocal physical-end grouping |
| Original links, overlap CIGARs and conflicting claims | Transferred | Original record IDs, literal overlap verification, different end pairs preserved |
| Linked reference placements and existing filtering outcomes | Adapted | Legacy exact-source bundles and checked modern InputBundle bridge, reference labels/alternatives, stale-binding rejection |
| Sequence dotplots and bounded local multiple alignment | Transferred/adapted | minimap2 blocks, CIGAR-aware click navigation, labeled approximate fallback, MAFFT bounded windows |
| Unitig contributions and interval correspondence | Transferred | Source/run gates, A-record evidence preparation, distinct alignment-derived intervals |
| Original HiFi bases, qualities and longer flanks | Transferred | Immutable recruited readset, original coordinates and quality order, marker filters |
| Competing copies and original-read candidate alignment | Transferred | Whole-product exact signature scan; explicit restricted candidate mapping scope |
| Neighboring unitig graph and reference/base evidence | Adapted | Source-qualified candidate graph in the same evidence area, original cohort membership, full-source anchor counting before quality thresholds |
| Landmarks and exportable evidence | Adapted | Checked comparison revisions, restored parameters/snapshots, complete paginated JSON export |
| Reversible proposals | Adapted | Pending/withdrawn records and history; no implicit sequence editing or scaffold execution |
| Existing manual/decision entry points | Adapted | Checked manifest/scan binding and original native contig link with assembly fingerprint |
| Resizing and popout | Adapted | Resizable evidence area; frozen evidence popout with provenance |
| PanSpy React shell and competing nested panels | Intentionally not transferred | New vanilla browser workbench with one active selection |
| PanSpy pangenome features, public transports and automatic proposal materialization | Intentionally not exposed | Private closure retains some helpers; assembly-only public allowlist |
| Native Windows engine support | Deferred | Inherited file-lock and process-group semantics require macOS/Linux |
| Arbitrary in-flight scientific-query cancellation/resumption | Deferred | Import/evidence jobs cancel; scientific queries are bounded/time-limited, queued on one worker; stale results are discarded |
| Direct proposal-to-existing-executor conversion | Deferred intentionally | Review records must pass existing explicit ChromoSort application contracts; no new automatic curation policy |
| Full all-allele six-candidate oracle as default interactive scan | Not substituted for current API | Interactive signature search returns C/T candidate + selected controls; full-source independent acceptance retains alternatives and partial matches |

## Runtime and data boundary

There is **no runtime dependency on the PanSpy application or checkout**. The
private scientific package is independently included in the ChromoSort wheel.
Historical `panspy-*` read evidence/wire identifiers remain for compatibility;
the extraction baseline and reviewed deltas are in
[engine provenance](assembly-engine-provenance.md).

Authentic original inputs remain read-only under the pre-existing PanSpy data
folder and ChromoSort reference-provenance folder. The validated new project is
`~/Library/Application Support/ChromoSort/PI227687-investigation`, outside Git and
cloud sync. It contains independent graph/read indexes, acceptance receipts and
four saved checkpoints. Acceptance receipts preserve their original temporary
execution path; their bytes were copied without rewriting historical provenance.
No external original FASTA/GFA/FASTQ, existing PanSpy database, or prior result
bundle was changed. PanSpy assembly cleanup requires a separate instruction.

Reopen the prepared project from the ChromoSort checkout:

```bash
.venv/bin/chromo investigate \
  --project "$HOME/Library/Application Support/ChromoSort/PI227687-investigation" \
  serve --source src_a5045c1f8d464cc8bb90af03 --contig ptg000031l
```

Open the printed URL and use **Saved** for the four acceptance checkpoints.
The snapshots are explicitly labeled; rerun their operations for fresh computed
results. Source/context revisions prevent silent reinterpretation.

## Validation and reviews

- 204 transferred engine regression tests.
- Final full working-tree Python run: **406 passed** in 21.94 seconds. This also
  included concurrent planner work in the shared checkout, which is outside
  this migration's commits.
- UI author: **14 synthetic browser checks and 8 authentic browser steps**.
  Independent reviewers additionally exercised actual receipt schemas,
  source-qualified graphs, pagination, saved restoration and asynchronous races.
- Full authentic API acceptance and newly computed complete-source minimap2
  competitions passed. See [the reproducible acceptance record](assembly-investigation-acceptance.md).
- Ruff, diff whitespace checks, CLI smoke checks, wheel and sdist build passed.
  Browser assets are packaged; runtime extraction does not import PanSpy.
- Two independent reviews at each milestone, including verified repair records:
  [backend A](reviews/assembly-migration/milestone1-review-a.md),
  [backend B](reviews/assembly-migration/milestone1-review-b.md),
  [UI A](reviews/assembly-migration/milestone2-review-a.md),
  [UI B](reviews/assembly-migration/milestone2-review-b.md).

No unresolved actionable finding remains in the reviewed scope. The original
500-base neighbor context, mixed qualities, 8,674-base gap and lack of a molecule
connecting that context to the C/T pair remain unresolved biological evidence,
not an implementation defect to be replaced with an automatic assignment.

No CI workflows, release tags, artifact retention, paid runners or remote
publishing were changed. The new full-data/browser acceptance tools are opt-in.

## FASTA-first follow-up

Transferred follow-up capabilities now include `eval assembly`, FASTA-first
`investigate init`, later exact graph attachment, `recruit` from original FASTQ,
late checked cohort attachment, `serve` convenience, and explicit saved-finding
handoffs into the existing reviewed executor. Human and agent instructions are
in [the workflow](fasta-first-workflow.md) and repository `AGENTS.md`.

The prior deferred setup/recruitment/handoff gaps are implemented. The remaining
full-original PI227687 recruitment acceptance is explicitly pending authorization
to stage source and recipe to Sapelo2; local subset replay is not substituted for
that result. Historical findings remain source-bound after graph attachment and
require explicit re-examination before a current-source review. Topology-only
GFAs and automatic biological assignments remain outside the exact attachment
contract. See [acceptance](assembly-investigation-acceptance.md).
