# Milestone 2 independent review B

Reviewed 24 October 2026. Scope: the linked workbench's real response schemas,
source/interval state, delayed-result invalidation, saved comparisons, native
coordinate projection and contribution-preparation workflow. The reviewer did
not author the browser implementation or its committed browser tests. Authentic
acceptance receipts came from the reviewer-authored scientific acceptance run;
the independent browser probes test their presentation and navigation, not the
acceptance program itself.

Disposition after repair verification: no unresolved blocking findings in this
scope. This is implementation review, not user approval of the interface.

## Findings and verified repairs

1. **Fresh imports could not enter contributing-unitig inspection.**
   `query_utg_intervals` requires the A-record evidence indexes for both sources,
   but the UI initially had no preparation step. This was independently observed
   during authentic-data API acceptance. The repaired action inspects/prepares
   both sources, displays progress and cancellation, polls readiness and checks
   that the original selection still owns the request. A fresh-state browser
   fixture verified two preparations before rendering the authentic interval
   response.

2. **Whole-source overview stopped at the first component page.**
   Reference groups were static counts and only the first 100 components were
   reachable. Group selection and previous/next paging now send `group_id` and
   `offset` to the actual overview API. Independent browser probes verified a
   Gm06 group request and a subsequent offset-25 request.

3. **Saved comparisons could silently acquire a new unitig context.**
   Restore checked the primary source but ignored the separately saved unitig
   source/context revisions. It now validates every saved interval, restores the
   paired source/settings and labels historical evidence snapshots. A browser
   probe changed only the comparison source's context revision and verified
   rejection before restoration.

4. **Typing bounds did not immediately invalidate pending results.**
   Text and number inputs initially used only `change`, allowing an old response
   to render while a visibly edited input still had focus. Input events now
   invalidate immediately. A delayed original-read response was held while a
   bound changed; it was discarded before blur and did not replace the new
   selection's empty evidence state.

5. **Dotplot navigation interpolated through indels.**
   The original block-click handler used endpoint fractions for both sequences,
   selecting nonhomologous windows around sufficiently large insertions. It now
   interprets `M/I/D/=/X` operations with native reverse orientation, rejects
   deleted target bases, and labels missing-CIGAR fallback as approximate. A
   controlled `100M1000I900M` block projected target base 150 to query base 1150
   forward and 849 reverse. A target base in `100D` remained unresolved.

6. **Delayed landmark restore could replace a newer selection.**
   Even after the graph loader rejected its own stale result, its caller
   continued installing the saved evidence. Restore now checks the successful
   selection return value, epoch, source and contig after the awaited graph
   request. An independent probe delayed restoration, selected 225l meanwhile,
   and verified that neither the old read result nor the historical snapshot
   banner appeared over the new selection.

The earlier authentic screenshot also exposed compressed anchor-coordinate and
occurrence columns. The author added minimum table/cell widths and wrapped read
buttons so those scientific labels remain legible rather than breaking into
single characters.

## Independent validation and limits

- Independently ran the original committed headless browser suite: all eight
  reported groups passed, including token removal, reciprocal edges, delayed
  selection, reverse qualities, bounded dotplot requests, reversible proposals
  and narrow viewport behavior.
- A separate headless fixture used authentic source cards and graph, unitig and
  read response JSON from the new ChromoSort acceptance project. All repaired
  interactions listed above passed with no uncaught browser errors. The probe
  was stored outside Git at `/private/tmp/chromosort-review-b-ui.cjs`.
- Reviewed native coordinate/quality rendering against the recorded response
  schema. Reverse base qualities follow the original oriented sequence; gaps
  carry no source quality. Candidate/neighbor mapping scope statements remain
  distinct from the independently recomputed whole-source mappings.
- The biological API chain was independently exercised against real local
  sources, including all 15 C/T reads, the three exact 500-bp-context reads and
  the unresolved 8,674-bp phase gap. Browser fixture tests replay those computed
  responses; they do not claim to rerun whole-source analyses in Chromium.
- General long-running scientific query cancellation remains a limitation;
  contribution-index preparation has its own explicit cancellation control.
  Scientific outcomes remain bounded evidence, not an automatic join, origin,
  genotype or polishing decision.
