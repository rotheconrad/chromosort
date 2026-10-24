# Milestone 1 independent review A

Reviewed 24 October 2026. Scope: ChromoSort-owned `investigation.py`,
`investigation_server.py`, CLI registration, dependency/package-data changes,
and `tests/test_investigation.py`. The reviewer authored the extracted private
engine and its ported tests, but did not implement any of the adapter/server/CLI
changes reviewed here. The in-progress frontend is excluded from this review.

Disposition: changes requested for four reproduced integration defects.

## Findings

### [P1] Capture file identities before parsing curation evidence

Location: `src/chromosort/investigation.py`, `bind_curation`, lines 138–146.

The code reads the assignment/decision tables and only afterward calls
`file_record` and `bundle.input_records`. A file replaced after parsing but
before that first hash is silently accepted: the saved rows describe the old
file while `inputs` binds the new bytes, and `inspect_curation` reports `ready`.
This defeats the claimed exact-input provenance and stale-input protection.

Reproduced with a wrapper around `read_table` that changes an assignment row's
status from `old` to `new` after the original parser returns. Binding succeeds;
`inspect_curation` returns `status=ready`, saved status `old`, while the current
table has status `new`. The same late identity capture leaves manifest input
mutation windows. Capture identities before consumption, parse a stable snapshot
or hash the exact consumed stream, and verify unchanged identities before
publication. Add the replacement-during-binding regression.

### [P2] Reject fractional and boolean saved native coordinates

Location: `src/chromosort/investigation.py`, `_validate_selection`, lines 195–204.

`int(interval['start'])` / `int(interval['end'])` silently truncates floats and
accepts booleans, but `_save_finding` persists the original selection rather
than those converted values. A native interval `{start: 0.9, end: 3.9}` against
a four-base segment is accepted and exported unchanged as a validated native
half-open interval. Require exact integer types (excluding bool), and validate
all interval objects before the bounded sequence check. Tests should reject
fractional, boolean and malformed coordinates without persisting a finding.

### [P2] Export every saved finding, not the display page

Location: `src/chromosort/investigation.py`, `_list_findings` and the `export`
branch in `main`.

The export command calls the display operation, which selects only the newest
100 records. With 101 saved findings, the exported JSON contains only 100 and
`truncated=true`; the oldest evidence is omitted from the supposed handoff.
A truncation flag is useful for UI pagination but does not make an incomplete
export a complete saved-evidence artifact. Implement paginated/streamed export
of all rows, keeping interactive listing bounded, and test at least 101 rows.

### [P2] Return failure status when CLI graph import fails

Location: `src/chromosort/investigation.py`, `main` import polling branch.

When a background import finishes `failed`, the CLI prints the job object and
returns normally. A malformed GFA was reproduced with exit code 0 and JSON
`state=failed`. Shell workflows therefore advance as if the source was ready.
After printing diagnostics, return a nonzero exit status for failed, cancelled,
or incomplete imports, retaining the per-file state for partial batches. Test
both successful and malformed imports through the public CLI subprocess.

## Validation and accepted boundaries

- Independently ran all six adapter tests successfully. The initial sandboxed
  run passed five and could not bind its loopback server; the authorized
  loopback-enabled rerun passed all six.
- Reproduced all four findings using temporary projects and synthetic inputs;
  no PanSpy data, active project or repository source was changed for probes.
- The public operation allowlist excludes materializing proposals and importing
  arbitrary capsules; saved proposals remain pending or reversibly withdrawn.
- Source/context-qualified selections and the exact graph/assembly sequence
  comparison are appropriate foundations once the parsing identity race is fixed.
- Server authentication, exact Host/Origin checks, static asset allowlisting,
  4 MiB request limit, eight-job queue bound and single scientific worker are
  reasonable local boundaries. Expensive scientific work runs outside the
  request handler; arbitrary scientific query cancellation remains a documented
  limitation. Further browser stale-selection tests belong to the next review.
- CLI integration is lazy, optional assembly dependencies are separated from
  the existing base install, and package-data includes the intended static
  workbench assets. No CI resources or release automation are changed here.

Re-review is required after repairs; these passing tests did not cover the four
reproduced defects at the time of this review.

## Repair re-review

All four findings are resolved in the reviewed adapter revision. The reviewer
added five targeted product regressions to `tests/test_investigation.py`:

- Fractional, boolean, string and integral-float coordinate inputs are rejected
  without saving a finding; valid native integer intervals are preserved.
- Replacement of an assignment table after parsing raises a checksum mismatch
  and preserves the prior published curation record, which correctly becomes
  stale against the changed input.
- Replacement of the manifest after `InputBundle` validation is also rejected
  before a new curation record can be published. The follow-up implementation
  pins manifest/metadata-table bytes before construction and retains expected
  assembly/reference/evidence digests from the validated bundle.
- The public CLI exports all 101 saved findings while interactive listing stays
  capped at 100; a repeated export cannot overwrite the existing artifact.
- Public CLI import returns nonzero for malformed GFA and zero for successful
  import, retains diagnostic job state and preserves both source files.

Independent verification: **11 adapter tests passed**, including authenticated
loopback transport, with no skipped tests. `git diff --check` passed. This closes
the initial four review findings; the frontend remains outside this milestone's
review scope and still requires its own interaction/stale-selection validation.
