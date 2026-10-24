# Milestone 1 independent review B

Reviewed 24 October 2026. Scope: the extracted engine's immutable graph/read and
reference import boundaries, the ChromoSort public adapter and local HTTP server,
and their integration tests. The reviewer authored the authentic acceptance
script and acceptance report; those files are not independently reviewed here.
The reviewer did not author the engine, adapter or server. Browser UX is reserved
for the next milestone.

Disposition after repair verification: no unresolved blocking findings in this
review scope.

## Finding reproduced and repaired

**[P2] Saved selections bypassed the assembly-only source gate.**

The public graph-query route rejects a foreign pangenome-mode source, but
`save_finding` originally reached `_validate_selection`, which called private
engine queries without checking source mode. A synthetic foreign catalog source
was successfully saved as a public investigation finding. `bind_curation` had the
same missing mode check when its sequence comparison otherwise succeeded.

The author added explicit assembly-mode checks to both entry points and a
regression. Independent follow-up probes used a pangenome-mode graph whose
sequences exactly matched a valid ChromoSort manifest. Both saving a finding and
binding curation now reject it with `invalid_argument`, so rejection does not
depend on a coincidental sequence mismatch.

## Provenance and server checks

- Reviewed streamed GFA indexing: source revisions identify the exact retained
  snapshot bytes, and sequence/topology indexes are published with the catalog.
  The public workbench keeps scientific source identity separate from editable
  sample/run context and context revision.
- Reviewed original-read import: strict source/context/sample/run binding,
  declared recruitment scope, bounded FASTQ parsing, checksum of consumed bytes,
  duplicate-name handling, native qualities and atomic SQLite publication.
- Reviewed reference import: reconstructed graph FASTA checksum binding,
  separately hashed imported files and explicit absence of base-level reference
  alignment. An interpolated reference block cannot become a base-exact mapping.
- Independently probed manifest mutation immediately after `InputBundle`
  validation. The repaired pinned-input implementation rejects the replacement
  instead of blessing the new manifest hash for previously parsed information.
- Confirmed the public operation allowlist does not expose materialization or
  arbitrary investigation-capsule import. Saved proposals remain pending or
  reversibly withdrawn and do not change input sequences.
- Reviewed authenticated loopback HTTP: exact Host/Origin restrictions, bearer
  authentication for API calls/results, fixed static asset routing, bounded JSON
  request and job counts, one scientific worker, and structured errors. The
  worker allows the HTTP request loop to remain responsive during alignment.

## Independent execution

- Adapter regression suite: 11 tests passed with the loopback-capable run at
  that revision, including authenticated asynchronous HTTP, stale input checks,
  complete export beyond 100 findings and CLI import failure status. An initial
  sandboxed run could not bind the loopback port; it was rerun with the required
  execution permission rather than interpreted as an application defect.
- Extracted reference-evidence suite: 7 tests passed. Original-read import suite:
  22 tests passed.
- Independent foreign-mode save and curation-binding probes passed after repair.
- Full authentic PI227687 acceptance passed through ChromoSort's public query
  boundary: primary graph, reference context, unitig intervals, local insertion,
  original-read classifications, all 15 C/T reads, candidate and neighboring
  unitig evidence. Independent complete-source minimap2 runs reproduce the
  reported competing unitigs and neighbor-boundary counts. This is scientific
  execution evidence; the reviewer-authored acceptance implementation itself
  remains subject to another reviewer.

The restricted candidate/neighbor mapper scopes are explicit and differ from
the independent complete-source mapping searches. The accepted conclusion
retains the unresolved 8,674-bp phase gap and does not infer unique origin,
genotype, copy number, correction or an assembly join. General scientific-query
cancellation and browser interaction quality are not established by this review.

## Addendum: checked manifest reference adapter

Independently reviewed the subsequently added `investigation_reference.py` and
its call from `bind_curation`. It consumes the checked InputBundle, validates
assignment contig membership and lengths, bounds reference/block counts,
rechecks pinned identities and replaces the reference database only after a
successful build. Its placement rows explicitly preserve unavailable identity
and CIGAR evidence instead of inventing it.

A separate temporary-fixture probe changed an original PAF record to reverse
orientation, updated its manifest digest and bound a matching assembly graph.
The resulting query kept `A::chr1`, `B::chr1` and `Aalt::chr1` distinct, recovered
native query `[0,100)` and reference `[100,200)` with reverse strand, and retained
null match/alignment counts and `has_base_alignment=0`. A subsequent attempted
binding with an unknown assignment contig failed and left the previous reference
SQLite bytes unchanged. No blocking finding remains in this addendum's scope.
