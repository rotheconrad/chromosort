# Milestone 2 independent review A

Reviewed 24 October 2026. Scope: `investigation_web` and the new `manual.py`
link. Reviewer did not implement these files. Review included the actual
PI227687 responses under
`/private/tmp/chromosort-investigation-acceptance/acceptance`, rather than
assuming synthetic browser fixture shapes match the engine.

## Authentic response rendering

An independent temporary Playwright harness replayed the authentic API response
JSON into the current workbench assets. This is an integration rendering check,
not another biological computation or proof of live-server responsiveness.
The harness was `/private/tmp/chromosort-ui-receipt-review.cjs`.

- The 15 conflicting reads rendered with the three original hypothesis rows:
  18 aligned rows, retaining recruited-read scope and the bound FASTQ SHA.
- The actual candidate-copy response rendered three candidates.
- The actual neighbor response rendered three source-qualified segment entries.
- The authentic 1101l/117l/225l/read context rendered all four rows. At the focal
  column the original read tooltip reported native position 582 and Phred 40.
- No uncaught browser errors occurred. The neighbor response's narrower
  `readset={count,scope}` no longer erases the stronger imported-read binding.

The review confirmed that original quality strings/arrays are already oriented
by the backend; frontend offset indexing must not reverse them a second time.
Current rendering preserves that behavior and skips qualities/native positions
for alignment gaps. Reference block extents remain explicitly approximate
placement evidence rather than inferred joins.

## Actionable workflow gaps

### [P2] Provide source-qualified candidate/neighbor graph navigation

The copy result's `Inspect neighboring unitigs` control requests
`query_unitig_neighbors` but does not request the candidate's graph neighborhood.
The evidence view lists unitigs, while the graph above remains the original
primary-contig component. Neither candidate cards nor neighbor rows offer
source-qualified graph navigation. In the real 1076l → 1101l investigation this
leaves the displayed graph disconnected from the evidence being inspected.
Expose bounded graph navigation using the candidate's `source_id` and segment,
retaining the focal contig/read binding for follow-up base queries; verify equal
segment names in different sources are not conflated.

### [P2] Restore saved evidence and its analysis context

`restoreFinding` restores only the primary source, node and interval list, then
calls `selectNode` under the currently selected view. It does not display the
saved evidence snapshots or restore the unitig source, comparison contig,
marker sites or cohort/flank parameters. Returning to a saved 1076l/neighbor
investigation therefore cannot inspect its saved result in the workbench and
may recompute with a different currently selected unitig source. Restore the
source-qualified analysis arguments from saved receipts and provide an explicit
saved-snapshot view, with all source/context revisions checked before replay.

### [P2] Expose overview pagination and reference-group drill-down

The sidebar requests `query_overview(limit=100)` and renders the first page,
but ignores `next_offset` and supplies no group-selection controls. The actual
primary source has 2,541 components; processed unitigs have 2,494. Full totals
are displayed, but researchers cannot browse most components through the
claimed whole-assembly overview. Add next/previous component pages and group
drill-down, preserving the distinction between complete aggregate counts and a
bounded component page.

## Issues found and repaired during review

The reviewer sent these findings directly to the UI author while work continued:

1. Folder discovery only printed raw JSON and Index graphs submitted the original
   folder. Backend import requires selected discovered files. The current
   implementation now offers file checkboxes and submits selected file paths.
2. A neighbor response replaced the SHA-bearing readset with `{count,scope}`.
   Updating readset only when a verified `reads_sha256` is present fixes the
   subsequent-query failure; authentic replay independently confirmed this.
3. Browser export used the capped first findings page. It now iterates the
   bounded API pages and exports a complete collection.
4. Marker sites, flank lengths, filter and offset controls failed to invalidate
   pending responses. The author added parameter input invalidation, preserving
   only the unchanged readset identity where appropriate.

The latter three UI changes still require their focused interaction regressions
in addition to this schema/rendering check. No whole-genome read coverage,
unique genomic origin, phase or automatic scaffolding conclusion is inferred.
Manual links carry the original assembly SHA and convert 1-based inclusive
piece intervals to native 0-based half-open intervals. Startup rejects an
unbound/mismatched assembly link before selecting its contig.

Disposition at this review snapshot: changes requested for the three workflow
gaps above; re-review after their resolution or explicit narrower acceptance.

## Manifest-to-reference bridge addendum

The additional `investigation_reference.py` adapter correctly converts existing
closed Segment coordinates to native half-open extents, preserves namespaced
reference identities, keeps strand/MAPQ, and stores missing match counts and
alignment length as null rather than inventing them. Its `has_base_alignment=0`
correctly distinguishes these extents from original CIGAR evidence.
A synthetic checked manifest produced `copyA [0,100)` on `A::chr1 [100,200)`
with MAPQ 60 and no fabricated base alignment.

### [P2] Surface stale modern binding in linked reference results

Reproduction: bind that manifest, replace its `A.paf`, then call both public
operations. `inspect_curation` returns `stale`, but
`query_reference_evidence` still returns `ready` with the three prior blocks
and cached processing assignments. The cache validates only immutable graph
source revision; it does not validate modern curation input/context identity.
A preserved historical cache can remain inspectable, but the public reference
view must label it as a historical snapshot or stale rather than current checked
evidence. Apply the same distinction to reference-group overview assignments.
Add a regression for both changed input bytes and changed source context.

The modern query also inherits the legacy reference limitation claiming exact
reconstructed `source.fa` byte checksum binding. The new adapter actually uses
per-record sequence equality with the checked manifest, allowing reordered or
rewrapped FASTA. Override that provenance wording for modern imports so the
visible binding claim matches the performed validation.

## Final repair re-review and acceptance

All findings above are resolved in the reviewed implementation. This section
supersedes the initial changes-requested disposition while retaining the audit
trail.

Independent verification after repair:

- **Authentic overview navigation:** the rendered sidebar displayed components
  26–50 of 2,541 after Next, then components 1–25 of 309 in the Gm01 reference
  group. These response pages were queried from the actual acceptance project.
- **Authentic candidate topology:** the 1076l neighborhood was requested from
  unitig source `src_93423e5454b9ece6544995bf`, yielding 12 nodes and 28 original
  link records. Its source-qualified evidence graph includes 1101l and 5335l,
  retains native end identities and labels the bounded view as partial. The
  focal primary-contig investigation remains available.
- **Saved investigation:** a saved authentic neighbor-base receipt restored
  117l, the bound unitig source, comparison 225l and the original four-row
  sequence result. The explicit historical snapshot label was shown, and the
  focal original-read tooltip remained native 582 / Q40.
- **Additional restore race:** re-review identified an asynchronous restore
  race that could display an old saved snapshot after a new node selection.
  The author added completion/epoch/source/node checks. A delayed 117l restore
  followed by a 243l selection retained 243l and displayed zero stale snapshot
  badges after the old request completed.
- The independent actual-response browser harness completed with zero uncaught
  browser errors. The repository synthetic browser harness independently passed
  all eleven logged groups, including reciprocal ends, old-response suppression,
  reverse native quality/gap coordinates, CIGAR insertion/deletion/reverse
  projection, fresh contribution preparation, reversible proposals, selected
  discovered-file import and narrow viewport behavior.
- **Modern reference staleness:** changed bound PAF bytes are rejected by public
  reference/overview operations. An independent source-context-change probe
  returned `stale_curation` for reference, overview and neighboring-unitig
  operations. Modern reference responses now describe exact per-record sequence
  binding rather than falsely claiming legacy reconstructed-FASTA byte identity.
- The focused Python run passed **18 tests** (seven migrated reference tests and
  eleven non-server adapter tests); one loopback test was deliberately excluded
  from this focused rerun after its prior successful independent execution.
  `git diff --check` passed.

Remaining actionable review findings: **none** within this review scope.
The documented limits remain: bounded candidate/source searches, recruited-read
subsets rather than whole-run coverage, approximate reference extents, historical
snapshot popouts, and unresolved unique genomic origin/long-range phase. These
are not silently promoted to biological assignment or scaffold recommendations.
