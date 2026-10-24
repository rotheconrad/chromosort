---
title: FASTA-first assembly curation
---

# FASTA-first assembly curation

ChromoSort's flagship workflow is an iterative sequence of **evaluate →
investigate → review → curate → realign → evaluate**. The public commands are
`chromo eval`, `chromo investigate`, `chromo sort`, `chromo fix`, `chromo gapfill`
and `chromo scaffold`. Use `chromo plot` between stages and `chromo serve` (also `chromo investigate
serve`) to inspect and communicate evidence. These commands are not a mandatory
linear pipeline: investigate suspicious evidence before deciding which curation
operation, if any, is warranted. Gap filling currently consumes scaffold FASTA
and AGP, so the scaffold stage precedes gap filling when using that interface.

`chromo workflow` provides the checked manifest, review and apply infrastructure.
`chromo gafprep`, `chromo graph-map` and `chromo reads` prepare or display deeper
evidence; they do not independently authorize edits. The browser and structured
JSON API operate on the same source-bound investigation state. A person can run
the commands directly; an agent can run them and communicate the resulting
receipts, interpretation and uncertainty.

## 1. Start with the original assembly FASTA

Extract sequences from the sequence-bearing HiFiASM contig graph using the
[HiFiASM documented method](https://hifiasm.readthedocs.io/en/latest/faq.html):

```bash
awk '/^S/{print ">"$2;print $3}' sample.bp.p_ctg.gfa > sample.p_ctg.fa
```

Do not use `.noseq.gfa` for extraction. Retain the original segment names and
original graphs. Keep haplotype products and assembly runs distinct; identical
segment names across files do not establish identity. A graph is optional for
initial evaluation, but exact sequence identity is required when attaching it.

Make a reference alignment against this exact FASTA. For investigation, retain
secondary mappings in the raw evidence, then explicitly choose whether they
contribute to placement scores:

```bash
minimap2 -x asm5 -c --secondary=yes -t 8 reference.fa sample.p_ctg.fa > sample.paf
```

Choose an appropriate preset for the actual divergence. MAPQ, secondary status
and reference disagreement are evidence to inspect, not automatic evidence of
an assembly error. Keep the alignment command, version and exact file identities.

## 2. Evaluate without removing sequence

```bash
chromo eval assembly \
  --assembly-fasta sample.p_ctg.fa --ref-fasta reference.fa \
  --paf sample.paf --sample SAMPLE --output-dir results/eval-input
```

Alternatively pass `--manifest inputs.json` for an existing checked, labeled
multi-reference input bundle. Evaluation generates `manifest.json` when using
simple inputs, placement/candidate/accounting tables, `decisions.tsv`, a browser
`index.html`, `eval.json`, and a replay-compatible `scan.json`. With a supplied
manifest, its original path remains bound in the receipt.

Every input contig is accounted for and retained; evaluation writes no changed
FASTA. Placement thresholds nominate review rather than deleting sequence.
Copies are preserved. Ambiguous/unplaced contigs, overlapping copies/repeats,
reference-frame orientation disagreements and substantial multi-group matches
become `inspect` events. Add `--contigs native_id ...` to nominate a suspicious
contig from a dotplot even if automatic placement checks did not flag it.

This initial evaluator is not an exhaustive misassembly detector. Use
`chromo eval fix` or `chromo workflow scan` for detailed breakpoint/inversion
planning. `--include-secondary-paf` changes placement scoring explicitly; raw
alternative alignments remain available in the investigation reference cache.

## 3. Open a finding in an investigation

Keep active caches outside Git and cloud sync:

```bash
chromo investigate --project /local/sample-investigation init \
  --evaluation results/eval-input --sample SAMPLE --run ASSEMBLY_RUN \
  --producer hifiasm
chromo serve --project /local/sample-investigation
```

`init --assembly-fasta sample.p_ctg.fa` works before reference evidence is ready;
`init --manifest inputs.json` starts from a checked input bundle. Without a
contig graph, the project explicitly reports **sequence only; topology not yet
attached**. No connections are invented. Open **Decisions** in the server, or
paste its printed launch URL into the evaluation `index.html` and click
**Investigate**. The latter carries the original contig, event and assembly
checksum. A mismatch is rejected. Keep the local session token private.

`chromo manual --investigation-url URL` also links selected native intervals to
the same workbench, even when the displayed manual piece is reversed or renamed.
Static PNG/PDF dotplots remain shareable figures; they do not contain live links.

Attach topology when a finding needs graph evidence:

```bash
chromo investigate --project /local/sample-investigation attach-graph \
  --graph sample.bp.p_ctg.gfa
chromo investigate --project /local/sample-investigation import \
  --sample SAMPLE --run ASSEMBLY_RUN sample.bp.p_utg.gfa
```

Alternatively provide `--graph sample.bp.p_ctg.gfa` during `init`. Contig graph
attachment checks every segment against the original FASTA by sequence digest,
including missing/extra records. It preserves the old source, saved findings and
initial receipt. Historical findings remain historical; explicitly select and
recompute the native interval on the new active source before saving a new finding
for review. Recruited reads can be rebound only through checked sequence
correspondence, preserving the original recruitment windows. The new active source is recorded separately. A sequence-less
or nonidentical graph is not a substitute for this binding.

## 4. Recruit original reads on demand

Supply the original HiFi FASTQ/FASTQ.gz, including reads the assembler did not
incorporate. Do not substitute assembler-corrected sequences when inspecting
original bases and qualities. Create `windows.json` with a focal interval using
the source ID returned by `init`/`attach-graph`/`inspect`:

```json
[
  {"source_id":"SOURCE_ID", "segment":"native_contig",
   "start":70000, "end":90000, "orientation":"+"}
]
```

All window coordinates are native **0-based half-open**. Optionally include a
second, source-qualified unitig window. Use meaningful flanks for mapping;
a very short marker window can fail to recruit otherwise relevant reads.

```bash
chromo investigate --project /local/sample-investigation recruit \
  --fastq original.fastq.gz --windows windows.json \
  --output /local/sample-read-bundle --threads 4
chromo investigate --project /local/sample-investigation attach-reads \
  --bundle /local/sample-read-bundle --unitig-source UNITIG_SOURCE_ID
```

The default `map-hifi` method maps against the requested windows with minimap2.
It retains low-MAPQ and alternative hits by default. These scores are conditional
on those windows, not a whole-assembly competition. The bundle preserves complete
selected original FASTQ records, bases and qualities, original-input checksum,
scanned counts, target windows, commands and limits. Compressed inputs are hashed
as compressed bytes. Output bounds fail explicitly; they never silently truncate
the cohort. Four-line FASTQ with sequences up to one million bases is supported.

`--method exact-anchors --anchors anchors.json` streams for either strand of
explicit 25-base words drawn from the requested windows. `--names names.json`
also recruits named construction contributors; both files are JSON lists.
Anchor errors can cause missed reads, and construction membership is not mapping
support. This mode reproduces the original PI227687 recruitment design.

Recruitment can precede unitig attachment. Attaching later does not imply that
reads were recruited from that unitig: it is a new comparison hypothesis within
the recorded subset. `--unitig-source` on `recruit` attaches immediately when
available. Reuse a mapping PAF only with `--paf-manifest`, a prior recruitment
manifest pinning the exact FASTQ, target and mapping identities.

Run a whole-original-input scan near the data, using a scheduler for large HPC
inputs. Counts within the selected bundle are not whole-run depth, dosage or
allele frequencies. Original-input accessibility is required for new recruitment;
a saved bundle remains independently usable for historical inspection.

## 5. Turn evidence into an explicit review decision

Save a finding with its source-qualified selection, evidence and rationale. In
**Saved**, choose **Review finding**. The dialog defaults to `defer` and requires
a reviewer, rationale and new output directory. The equivalent command is:

```bash
chromo investigate --project /local/sample-investigation review \
  --findings FINDING_ID --scan-dir results/eval-input \
  --event-id EVENT_ID --decision defer --reviewer REVIEWER \
  --notes 'Evidence does not connect the distinguishing markers to unique flanks.' \
  --output-dir results/review-event
```

The export contains immutable finding snapshots, input identities, decisions and
`handoff.json`. It never applies an edit. It updates only an existing matching
scan event; unrelated events remain pending. Use `--decisions` to accumulate
previous explicit reviews. Pending events block apply. A standalone unresolved
finding can be exported with `defer` without a scan; it has no executor command.

Review the emitted plan command before applying. For a fully reviewed table:

```bash
chromo workflow apply --scan-dir results/eval-input \
  --decisions results/review-event/decisions.tsv \
  --investigation-review results/review-event/handoff.json \
  --plan-only --output-dir results/reviewed-plan
```

Accepting an `inspect` event only acknowledges inspection. It does not turn a
graph edge into a join or an alignment discrepancy into a cut. For an actual
sequence change, use the existing explicit reviewed edit/planner interface;
[reviewed workflow](commands/workflow.md) and [review refinement](review-refinement.md)
describe native-coordinate cuts and reversals. `sort`, `fix`, `scaffold` and
`gapfill` retain their own stage-specific interfaces. The investigation does not
invent executable filter, join or gap-fill instructions from saved prose.

## 6. Curate, realign and evaluate the new stage

Use `chromo sort --manifest inputs.json --retain-all` for an initial ordered
FASTA with unresolved records preserved. Do not confuse sort's retention report
with evidence that a sequence is biologically redundant. Apply a targeted fix,
scaffold or gap fill only with a documented decision and suitable evidence.

Any filtering, renaming, reversal, cut, join or fill produces a new FASTA stage.
Realign it before the next alignment-dependent command. Retain AGP/component
provenance and account for every original interval. Use `chromo plot` to compare
stages and `chromo eval` to assess the result. Do not pass an old PAF as though it
aligned a new FASTA.

## PI227687 acceptance story

Begin with `ptg000031l`, follow connected 117l/243l and reference-neighbor 225l,
then compare 117l with reverse 5335l around the one-base difference. Inspect the
15 C/T reads, candidate 1076l and neighboring-unitig boundaries. The three reads
matching a 500-base 1101l context support a 117l-like left flank. None of the
15 C/T reads reaches neighbor-only sequence; the strongest illustrated flank
read stops 8,674 bases before the first C/T marker. Export **defer**, preserving
the unresolved genomic origin. See [acceptance](assembly-investigation-acceptance.md)
for exact mapping scopes and validation receipts.
