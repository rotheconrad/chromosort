# FASTA-first integration review B

Review date: 2026-10-24. Scope: independent review of the new assembly evaluator,
FASTA setup/graph attachment, original-read recruitment, CLI integration, and
their scientific/provenance boundaries. The reviewer implemented the review
export module and review dialog, so checks of those components are integration
validation rather than a claim of independent review of their implementation.
The existing authenticated server was inspected for effects of the new review
operation. No GitHub Actions workflow was changed.

## Findings and resolutions

1. **Reads recruited before graph attachment could not enter the later graph
   comparison.** The original FASTA source declares `producer=fasta`; adding a
   graph creates a new source without mutating that historical identity. The
   original attachment code continued selecting the old source and failed the
   HiFiASM comparison eligibility check. Attachment now selects the active source
   (or an explicitly requested source), checks matching sample/run/product and
   the complete same-name contig sequence before rebinding, and retains the
   original recruitment windows and a correspondence digest. A regression runs
   FASTA initialization → original FASTQ recruitment → graph attachment →
   unitig comparison and verifies both old and current identities.
2. **Attached read evidence lacked a durable locator for its recruitment audit.**
   Auxiliary names files and mapping artifacts were named relative to the
   original bundle, but the imported SQLite snapshot did not identify that
   bundle. Attachment now records the original bundle directory and manifest
   SHA-256. Recruitment records hashes and sizes for targets, PAF, mapper stderr
   and name lists; attachment checks the auxiliary hashes. A regression changes
   a names artifact and requires attachment to fail.
3. **Long CLI operations discarded available progress callbacks.** Setup and
   recruitment already expose progress events, but the public CLI did not pass
   a callback. `init`, `attach-graph` and `recruit` now emit JSON progress to stderr
   while keeping stdout available for the final machine-readable result. The
   scanner reports every 100,000 input reads and reports mapping/scanning phase
   transitions; this does not claim percent completion or resume support.

## Correctness and scientific scope

- Evaluation calls the existing placement implementation with retain-all and
  reports-only, then checks every original record appears exactly once and is
  retained. Proposed events are `inspect`; there are no inferred cuts or joins.
- Raw PAF input remains explicitly user-declared provenance. Checksums establish
  the exact files, not proof of an earlier alignment command. Multiple reference
  records in the same declared biological frame are not independent votes.
- FASTA-only sources explicitly report missing topology. Adding an exact graph
  does not rewrite historical findings or their source IDs. Historical event
  findings must be re-examined and saved on the current source before review.
- Original four-line FASTQ records are preserved, including quality strings.
  Compressed original input bytes are hashed, malformed input is rejected,
  recruitment budgets fail rather than silently truncate, and low-MAPQ mapping
  hits are retained by default. Window mapping and exact-anchor recruitment are
  described as conditional searches, not whole-assembly competition or allele
  frequency. A subsequently attached unitig does not become a fabricated
  recruitment target.
- A deferred standalone handoff has no executable action. Bound review exports
  decide an existing scan event; accepting `inspect` acknowledges review and
  preserves sequence. Pending events block the existing workflow executor.
  New edits still require the separate explicit reviewed-edit path.

## Browser and security checks

The evaluation dashboard escapes embedded row data and rendered labels. Handoff
URLs must be local HTTP URLs on `127.0.0.1`, have no username/password, and contain
the source and token. Links preserve native contig/event identity, pin the
assembly digest, clear unrelated old interval parameters, and open with
`noopener`. The workbench removes the fragment after startup. The server retains
its loopback Host/Origin checks, bearer authentication, bounded body/job queue,
same-origin CSP, fixed asset allowlist and serial scientific worker.

The review dialog requires a reviewer, rationale and new output directory,
defaults to defer, disables withdrawn findings, and exposes commands without
executing sequence changes. The synthetic browser suite passes all 15 checks,
including pending-review visibility and the absence of an apply request. The
test fixture was adjusted to return 404 for incidental Chrome favicon requests;
the browser executable can be selected through an environment variable.

## Executed validation

```bash
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -m pytest -q \
  tests/test_investigation_recruit.py tests/test_investigation_setup.py \
  tests/test_assembly_eval.py tests/test_investigation_review.py tests/test_workflow.py
```

Result after the recruitment fixes: **38 passed**. Ruff checks of the new
modules, public investigation boundary and recruitment tests passed. JavaScript
syntax and `git diff --check` passed. The dashboard's Node-executed regression
also verifies literal template-like identifiers remain unchanged and off-host
handoff URLs are rejected.

The reusable optional `tests/test_evaluation_handoff_browser.cjs` checks a real
evaluation dashboard against a running workbench: exact native contig, event and
assembly identity; token-fragment removal; linked reference evidence; and the
Decisions queue. It requires explicit environment paths and a fresh local launch
URL, never a committed token.

The real PI227687 evaluation was exercised through that browser test. Opening
the `ptg000117l` row selected the original native contig and event
`decision:9a1c215262407007ec4f7bce`, verified the evaluation's assembly SHA,
loaded its linked reference evidence, and showed the evaluation queue. The
actual Saved → Review finding dialog then exported a defer handoff with
`sequence_changed=false` and **2,538 other events still pending**. No plan or
sequence apply was executed. All four real-browser assertions passed without
uncaught page errors. Screenshots were visually checked and are retained in the
local validation folder as `evaluation-handoff.png` and `review-handoff.png`;
the actual review is `browser-review/handoff.json`. These are local acceptance
artifacts, not repository fixtures or biological approval.

## Remaining documented limits

The migrated investigation backend uses POSIX locking and has not gained Windows
support from this change. Recruitment scans the complete supplied FASTQ, which
may itself be a subset; its scope is recorded accordingly. These synthetic tests
do not constitute a whole-run FASTQ throughput benchmark. Exact sequence
correspondence is a transfer of representation, not evidence of a unique locus.

No unresolved actionable defect remains in this review's independent scope
after the changes described above. Separate review A covers the review exporter
and workflow executor's publication/apply identity checks.
