# ChromoSort

*This repo is under active development, is not yet finished or peer reviewed, and may still contain bugs or errors. It does some cool things but pay attention and check its work.*

**ChromoSort makes expert assembly decisions inspectable, editable, and reproducible, with the figures and provenance needed to explain them.**

ChromoSort combines reference-guided assembly evaluation with graph, unitig and original-read investigation. Start from the original FASTA, preserve competing sequence representations, and inspect suspicious placements before choosing reviewed cuts, reversals, sorting, scaffolding or graph-supported gap fills. FASTA-changing outputs carry AGP provenance sidecars.

ChromoSort provides one command, `chromo`, with fifteen subcommands:

| Command | Purpose |
| --- | --- |
| `chromo sort` | Assign contigs to the best-supported reference sequence from MUMmer coords or minimap2 PAF, merge alignment evidence, filter contained or low-value duplicate overlaps, protect likely split candidates, and write a reference-ordered FASTA with TSV decision reports ([sort docs](https://rotheconrad.github.io/chromosort/commands/sort/)). |
| `chromo clean` | Apply sort-style filtering to raw contigs, conservatively fix retained contigs, orient/order the emitted records, and write a cleaned FASTA plus audit reports for mostly-correct assemblies ([clean docs](https://rotheconrad.github.io/chromosort/commands/clean/)). |
| `chromo eval` | Evaluate the original assembly without removing sequence with `eval assembly`, or prepare editable TSV review tables for algorithm-assisted, human-reviewed `fix`, `scaffold`, and `gapfill` decisions, or run `chromo eval all` to emit all three tables for one downstream review bundle ([eval docs](https://rotheconrad.github.io/chromosort/commands/eval/)). |
| `chromo fix` | Split chimeric or structurally inconsistent contigs into reference-labeled pieces by scanning query-ordered alignment blocks, smoothing ordinary gaps, selecting eligible reference/orientation transitions, and writing a fixed full-assembly FASTA plus an audit report ([fix docs](https://rotheconrad.github.io/chromosort/commands/fix/)). |
| `chromo cut` | Apply exact reviewed breakpoint edits when you already know the cut positions, replacing each requested contig with numbered pieces while copying uncut contigs unchanged and recording every emitted slice ([cut docs](https://rotheconrad.github.io/chromosort/commands/cut/)). |
| `chromo manual` | Build a self-contained browser dashboard for dot-plot curation, task-specific `fix`/`scaffold`/`gapfill` review-event queues, contig editing, optional GFA and long-read evidence panels, FASTA export, and reproducible recipe application ([manual docs](https://rotheconrad.github.io/chromosort/commands/manual/), [dot-plot guide](https://rotheconrad.github.io/chromosort/dot-plots/)). |
| `chromo gafprep` | Prepare targeted GraphAligner inputs from read-to-assembly PAF and ChromoSort review tables, preferably the three tables from `chromo eval all`, writing selected reads, a sanitized GFA, a runnable script, and TSV audit trails ([gafprep docs](https://rotheconrad.github.io/chromosort/commands/gafprep/)). |
| `chromo plot` | Draw whole-genome, per-reference, or selected-reference dot plots from existing MUMmer coords or minimap2 PAF alignments, optionally ordered by a `chromo sort` assignment report, without re-running an aligner ([plot docs](https://rotheconrad.github.io/chromosort/commands/plot/), [dot-plot guide](https://rotheconrad.github.io/chromosort/dot-plots/)). |
| `chromo graph-map` | Project GFA unitig path/walk coordinates onto matching contig FASTA coordinates, especially for hifiasm unitig GFA evidence on contig FASTA dot plots ([graph-map docs](https://rotheconrad.github.io/chromosort/commands/graph-map/)). |
| `chromo scaffold` | Join the final sorted contigs into one scaffold FASTA record per assigned reference, infer or fix N-gap lengths, report overlaps and gap decisions, and optionally add report-only GFA junction evidence ([scaffold docs](https://rotheconrad.github.io/chromosort/commands/scaffold/)). |
| `chromo gapfill` | Plan graph-supported fills between adjacent sorted contigs using GFA paths plus optional GAF, Hi-C-like, or reference-placement PAF evidence, then apply only fillable and reviewed paths while unresolved junctions fall back to N gaps ([gapfill docs](https://rotheconrad.github.io/chromosort/commands/gapfill/)). |
| `chromo reads` | Render event-linked native/reversed read evidence as SVG/PDF/PNG and replay saved settings ([reads](docs/commands/reads.md)). |
| `chromo investigate` | Follow assembly graph ends through reference placements, unitigs, local alignments and original HiFi reads; save evidence and reversible proposals ([investigation](docs/commands/investigate.md)). |
| `chromo serve` | Open the local linked investigation workbench; equivalent to `investigate serve` ([serve](docs/commands/serve.md)). |
| `chromo workflow` | Scan, review individual decisions, apply without silent sequence loss, realign and validate provenance ([workflow](docs/commands/workflow.md)). |

The [public assembly-error benchmark](https://github.com/rotheconrad/chromosort/tree/main/benchmarks/assembly-errors) supplies compact development fixtures, reproducible generation scripts, and results with explicit limitations.

The [explicit interval-repair workflow](docs/commands/workflow.md#explicit-interval-repairs) binds reviewed reverse/cut edits to native coordinates, read panels and replayable recipes.

The publication candidate adds [labeled references, subgenomes and copy-preserving curation](docs/labeled-references.md). See [read-continuity review and gap inspection](docs/review-refinement.md), [aligned orientation and competing-plan review](docs/review-proposals.md), and [release preparation](docs/release-preparation.md) for packaging and publication gates.

## Graph-based assembly investigation

The recommended cycle is **evaluate → investigate → review → curate → realign →
evaluate**. Start with the [FASTA-first workflow](docs/fasta-first-workflow.md).
`chromo eval assembly` retains all input contigs and nominates placement, copy and
orientation questions. `chromo investigate` and `chromo serve` connect those
questions to oriented graph ends, verified overlaps, reference placements,
unitig correspondences, local alignments and original HiFi bases and qualities.

A graph can be attached after evaluation, but every contig sequence must match
the original FASTA. Saved findings retain their source identity and evidence
scope. Graph edges, shared overlaps and reference agreement inform review;
explicit reviewed commands control sequence changes. Re-align every edited FASTA.
See the [graph evidence guide](docs/guides/assembly-graph-evidence.md) for input
requirements and the distinction between investigation and graph gap filling.

The PI227687 investigation follows
a Gm06 discrepancy through contigs, unitigs, original reads and saved corrected
reads. Whole-original-input recruitment reproduced the historical 213-read
cohort, and a broader search retained 53,888 reads. The repeat shortening is
already present in saved corrected reads; the C/T reads' genomic origin remains
unresolved. These are scoped observations from one investigation, not a general
assembly-accuracy benchmark or authorization to edit the assembly.

## Documentation

Full documentation is available at <https://rotheconrad.github.io/chromosort/>.

New users should start with [Installation](https://rotheconrad.github.io/chromosort/installation/), then use [Input Files](https://rotheconrad.github.io/chromosort/input-files/) to prepare MUMmer, minimap2, GFA, GAF, or Hi-C-like evidence. The [Workflows](https://rotheconrad.github.io/chromosort/workflows/) page shows the recommended order for fixing, sorting, plotting, scaffolding, and graph-aware review. The [Agent and Review Playbook](https://rotheconrad.github.io/chromosort/review-playbook/) gives reproducible patterns for choosing one primary coords or PAF alignment, same-reference inversion review, long-read/GFA/GAF evidence, and handoffs between datasets or assistant chats. The [Agent Readiness Roadmap](https://rotheconrad.github.io/chromosort/agent-readiness-roadmap/) tracks coding-agent setup, shared checks, and implementation guardrails, while [Agent Task Recipes](https://rotheconrad.github.io/chromosort/agent-task-recipes/) map common implementation tasks to files, tests, and docs. The [dot-plot guide](https://rotheconrad.github.io/chromosort/dot-plots/) is a mini tutorial for reading whole-genome and per-reference dot plots. The [Architecture](https://rotheconrad.github.io/chromosort/architecture/) page maps algorithms and data models to the subcommands, modes, and parameters that activate them, while the [Production Upgrade Roadmap](https://rotheconrad.github.io/chromosort/roadmap/) tracks completed and follow-up review-layer work. Command-specific pages are linked in the table above.

For interpreting results, see [Output Files](https://rotheconrad.github.io/chromosort/outputs/) and [Troubleshooting](https://rotheconrad.github.io/chromosort/troubleshooting/).

## FASTA Provenance Sidecars

Every ChromoSort command that writes a modified FASTA also writes a fresh AGP
2.1 map, component-provenance TSV, and submission-oriented checklist for that
FASTA. Downstream steps create new AGP sidecars for their own outputs rather
than appending to upstream AGP files, because each FASTA-changing step creates a
new output coordinate system. Keep the final FASTA, AGP, component TSV, command
reports, and submission checklist together for NCBI submission preparation and
external validation.

## Alignment Evidence Matches One FASTA

MUMmer coords and minimap2 PAF files describe one exact reference FASTA and one
exact assembly FASTA. If a ChromoSort step writes a changed FASTA by removing
records, splitting contigs, cutting contigs, reverse-complementing records,
renaming records, or scaffolding records, re-run MUMmer or minimap2 before using
that changed FASTA as the assembly input to another alignment-dependent command.

You can reuse the original coords or PAF to make decisions about the original
assembly. For example, run `chromo sort` on `raw.fa`, inspect
`split_candidate=yes` rows, then run `chromo fix` on that same `raw.fa` with the
same raw alignment file. You should not run `chromo fix` on
`sample.ordered.fa` from `chromo sort` with coords that were generated from
`raw.fa`.

`chromo plot --assignments` is also an important special case: it plots the
original alignment rows while ordering the query axis by a `chromo sort`
assignment report. This is useful for reviewing sort decisions without
re-aligning, but it is not a new alignment of the edited FASTA. To validate
`ordered.fa`, `fixed.fa`, or a manual-export FASTA, generate fresh coords or PAF
for that exact FASTA. For help reading the resulting visual patterns, use the
[dot-plot guide](https://rotheconrad.github.io/chromosort/dot-plots/).

## Choose PAF Or Coords

For most new ChromoSort runs, minimap2 PAF is the recommended primary alignment
input because it is fast and carries MAPQ. Keep `-c` for base-level alignment.
For investigation, retain alternatives with `--secondary=yes` and choose scoring
inclusion separately with `eval assembly --include-secondary-paf`. A primary-only
placement product can use `--secondary=no`, but cannot establish the absence of
competing copies. Tune presets and filters for the species and assembly quality.
MUMmer coords remains a good alternative and can provide a useful second
perspective when benchmarking, tuning a new crop group, or debugging a marginal
event.

You usually do not need to run both. ChromoSort normalizes coords and PAF rows
into the same internal alignment model before sorting, plotting, and fixing; the
remaining differences usually come from minimap2-vs-MUMmer alignment algorithms,
row fragmentation, primary/secondary handling, MAPQ, and identity fields rather
than separate ChromoSort decision logic. Use controlled aligner-sensitivity tests and independent read/graph evidence
to interpret differences. Agreement between alignment representations is not
biological ground truth.

## Fix Mode Summary

`chromo fix` has four planner modes:

| Mode | What it considers | Smoothing |
| --- | --- | --- |
| `chromosome` | Reference/chromosome changes only. | Yes |
| `conservative` | Reference/chromosome changes, plus only complex same-reference orientation events. | Yes |
| `comprehensive` | All reference/chromosome changes and all same-reference orientation changes. | Yes |
| `sensitive` | Every passing reference/orientation transition after adjacent same-target collapse. | No |

`comprehensive` is not guaranteed to be `conservative` plus extra calls. Because
it treats orientation as part of the smoothed target signature, it can choose
different candidate pieces or reject a plan that `conservative` would split.
Use it for broader review, especially same-reference inversion candidates.

## Quick Start

```bash
git clone https://github.com/rotheconrad/chromosort.git
cd chromosort

mamba env create -f environment.yml
mamba activate chromosort

chromo --help
chromo eval assembly --help
chromo investigate --help
chromo serve --help
```

For a new assembly, follow the [FASTA-first quick start](docs/fasta-first-workflow.md):
install the [optional investigation dependencies](docs/commands/investigate.md#install-and-launch),
run `chromo eval assembly`, initialize with `investigate init --evaluation`, and
open `chromo serve`. Attach matching graph topology and recruit original reads
as needed before choosing edits.

For a mostly-correct assembly where conservative cleanup is appropriate:

```bash
chromo clean \
  --ref-fasta reference.fa \
  --assembly-fasta assembly.fa \
  --coords mummer/raw.coords \
  --output-prefix results/sample \
  --orient-to-reference \
  --discarded-fasta results/sample.discarded.fa

# Re-align results/sample.clean.fa before final validation plots.
```

Typical reviewed workflow, with re-alignment after FASTA edits:

```bash
# 1. Fix reviewed/suspect raw contigs.
chromo fix \
  --assembly-fasta assembly.fa \
  --coords mummer/raw.coords \
  --contigs suspect_contig_1 suspect_contig_2 \
  --output-fasta results/sample.fixed.fa \
  --report results/sample.fixed_contigs.tsv

# 2. Re-align results/sample.fixed.fa with MUMmer or minimap2.

# 3. Sort the fixed FASTA with the fixed-FASTA alignment.
chromo sort \
  --ref-fasta reference.fa \
  --assembly-fasta results/sample.fixed.fa \
  --coords mummer/fixed.coords \
  --output-prefix results/sample.fixed \
  --orient-to-reference

# 4. Plot from the same fixed-FASTA alignment for visual review.
chromo plot \
  --ref-fasta reference.fa \
  --assembly-fasta results/sample.fixed.fa \
  --coords mummer/fixed.coords \
  --assignments results/sample.fixed.contig_assignments.tsv \
  --output-prefix plots/sample.fixed \
  --per-ref

# Add --sel-ref Gm6 Gm12 Gm15 to redraw only selected references.
```

Typical broad review bundle for one targeted GraphAligner run:

```bash
chromo eval all \
  --assembly-fasta results/sample.ordered.fa \
  --coords mummer/ordered.coords \
  --all \
  --ordered-fasta results/sample.ordered.fa \
  --assignments results/sample.contig_assignments.tsv \
  --gfa assembly_graph.gfa \
  --read-paf reads_to_ordered.paf \
  --output-prefix review/sample.eval

chromo gafprep \
  --assembly-fasta results/sample.ordered.fa \
  --assembly-gfa assembly_graph.gfa \
  --read-paf reads_to_ordered.paf \
  --reads reads.fastq.gz \
  --eval-review-table review/sample.eval.fix_review.tsv \
  --eval-review-table review/sample.eval.scaffold_review.tsv \
  --eval-review-table review/sample.eval.gapfill_review.tsv \
  --output-prefix graph_reads/sample.gafprep
```

## Install With Pixi

```bash
git clone https://github.com/rotheconrad/chromosort.git
cd chromosort

pixi install
pixi run help
pixi run test
pixi run agent-check
```

## Development Checks

```bash
make agent-check
# or, from a Pixi environment
pixi run agent-check
```

## Current Status

Current version: `0.4.0rc4`. Operational commands are `sort`, `clean`, `eval`, `fix`, `cut`, `manual`, `gafprep`, `plot`, `graph-map`, `scaffold`, `gapfill`, `reads`, and `workflow`. See [`docs/status.md`](docs/status.md) or [`CHANGELOG.md`](CHANGELOG.md) for version history. See [`docs/roadmap.md`](docs/roadmap.md) for the production review-upgrade roadmap.

## Citation

If you use ChromoSort, cite this repository and cite MUMmer or minimap2 for the alignment files used by the workflow. See [`CITATION.cff`](CITATION.cff).

## Contact

Please use the GitHub issue tracker for bug reports, feature requests, and questions: <https://github.com/rotheconrad/chromosort/issues>.

## License

ChromoSort is released under the MIT License. See [`LICENSE`](LICENSE).

## Funding Support

This project is supported by the U.S. Department of Agriculture - Agricultural
Research Service (USDA-ARS) - Genomics and Bioinformatics Research Unit (GBRU)
through CRIS Project No. 6066-21310-006-000-D.

## Acknowledgements

ChromoSort can consume MUMmer and minimap2 whole-genome alignments. Thanks to
the genome assembly and comparative genomics communities whose workflows
motivated transparent reference-guided contig sorting, splitting, plotting, and
scaffolding tools.

## Version History

| Version | Notes |
| --- | --- |
| `0.4.0rc4` (review proposals) | Adds opt-in aligned orientation inspection before correction filtering/smoothing and bounded alternative segmentation plans with objective terms, frame/overlap context and coordinate-specific read/graph evidence. Events remain pending inspections; explicit edits and automatic correction policy retain their existing contracts. |
| `0.4.0rc3` (explicit interval review) | Adds pending native-interval reverse/cut edit records, both-edge panels, plan-only previews, explicit deferral and exact complete-coverage recipe composition. Rejects overlapping reversals and cuts inside them. Automatic correction and whole-contig continuity deferral remain unchanged. |
| Git after frozen `0.4.0rc2` | Rejects read target name/length mismatches against manifest assemblies before filtering. Adds portable public benchmark documentation and separate package-check output directories. Valid-input correction policy and frozen candidate archives remain unchanged. |
| `0.4.0rc2` (review refinement) | Defers manifest automatic cut plans when CIGAR-contiguous read molecules span a proposed boundary; preserves explicit review overrides and report-only comparison. Separates gap inspection from correction smoothing and shows both interval edges. Development-informed policies, not biological truth classifiers. |
| `0.4.0rc1` (publication candidate) | Added labeled multi-reference/copy-preserving manifests, explicit ambiguity/backbones, retain-all accounting, supervised scan/apply/align/validate, event-linked native/reversed read SVG/PDF/PNG with replay, digest checks, complete reviewed-piece coverage and selective scaffold joins. Preserves single-reference commands. Publishing and biological performance claims remain gated on the frozen benchmark. |
| `0.3.0` | Added fresh AGP 2.1, component-provenance, and submission-checklist sidecars for every FASTA-changing command, including `sort`, `clean`, `fix`, `cut`, and `manual apply`; documented stage-local AGP provenance rules; and synchronized command docs, tests, and release metadata. |
| `0.2.31` | Added `chromo eval all` to emit fix, scaffold, and gapfill review tables plus a `gafprep` manifest from one input bundle, updated `chromo gafprep` help to recommend the three-table workflow, and synchronized docs, tests, and version metadata. |
| `0.2.30` | Added `chromo gafprep` for targeted GraphAligner input preparation from read-to-assembly PAF and ChromoSort review tables, with selected-read/link audit TSVs, FASTQ extraction, conservative GFA sanitization, generated GraphAligner scripts, and synchronized command/input/output/read-evidence documentation. |
| `0.2.29` | Completed the NCBI-ready scaffold/gapfill buildout: scaffold and gapfill AGP/component provenance, post-scaffold AGP input mode, long-read PAF bridge evidence, projected unitig-GFA planning and apply support, external patch concordance fields, explicit apply controls, submission checklist TSVs, and synchronized command/workflow/output docs. |
| `0.2.28` | Added hifiasm GFA path/walk support: noseq-aware P/W parsing, unitig-to-contig projection reports via `chromo graph-map`, query-axis GFA overlays in `chromo plot`, projected unitig/boundary context in `chromo eval fix` and manual review panels, and synchronized command, workflow, troubleshooting, architecture, and review-playbook documentation. |
| `0.2.27` | Refreshed publication-style architecture and user documentation: added algorithm/data-model activation maps, evidence authority mapping, updated eval/manual/GAF command guidance, synchronized input/output/workflow/status/troubleshooting docs, and verified docs/test consistency. |
| `0.2.26` | Completed the GAF evidence and modular manual-panel upgrade: shared GAF parsing/traversal summaries, `--gaf` evidence in `chromo eval fix/scaffold/gapfill`, GAF status and selected-read fields in gapfill plans, optional `--read-paf`/`--gaf` panels in task-specific manual dashboards, and mixed GFA/PAF/GAF review fixtures/docs. |
| `0.2.25` | Synchronized package, citation, Pixi, conda recipe, README, and docs version metadata; added the production-upgrade roadmap for paired `eval` table workflows and task-specific `manual` dashboards feeding reviewed `fix`, `scaffold`, and `gapfill` execution paths. |
| `0.2.24` | Added `chromo clean`, a conservative cleanup command for mostly-correct assemblies that combines sort-style filtering with fix-style conservative splitting on retained raw contigs, then writes `<prefix>.clean.fa` plus initial-sort, fix, clean, and run-summary reports. Clarified README, command docs, and workflows around when FASTA-changing steps require fresh MUMmer or minimap2 alignments before downstream steps or final plots. |
| `0.2.23` | Renamed the graph gap-filling command from `chromo fill` to `chromo gapfill`, moved the package entry point to `chromosort.gapfill`, replaced the package script with `chromosort-gapfill`, and updated gapfill output names to `<prefix>.gapfill_plan.tsv` and `<prefix>.gapfilled.fa`. |
| `0.2.22` | Added Pixi installation support with `pixi.toml`, plus README figure assets and captions for `chromo manual` graph review and `chromo plot` whole-genome/per-reference examples. |
| `0.2.21` | Added graph-aware safety policies. `chromo sort` and `chromo fix` now have warning-only `--graph-guard` checks, while `chromo scaffold --graph-overlap-policy report|warn|confirm` keeps graph evidence report-only by default and only lets direct oriented GFA links confirm narrow terminal-overlap trimming when explicitly requested. |
| `0.2.20` | Added an end-to-end synthetic graph workflow to the README and shipped focused gapfill walkthrough inputs. The tutorial runs sort/manual/scaffold/gapfill with the graph-gotcha GFA, PAF, GAF, Hi-C-like contacts, review HTML, reviewed-plan TSV, and reviewed gapfill application. |
| `0.2.19` | Improved `chromo gapfill --review-html` candidate comparison. Review dashboards now embed per-candidate path rows with path nodes, support scores, validation status, fill length, trim length, risk flags, and optional fill sequence so reviewers can compare ambiguous branches directly before exporting a reviewed plan. |
| `0.2.18` | Added richer path-risk annotations to `chromo gapfill`. Gapfill plans and review HTML now report risk flags, branch-complexity score, high-degree graph nodes, self-loop nodes, unsequenced nodes, and cycle-guard counts so ambiguous or risky candidate paths are easier to triage. |
| `0.2.17` | Added reference-placement PAF evidence to `chromo gapfill`. The new `--ref-paf` path scorer reports selected and best-alternate reference support, can conservatively resolve ambiguous branches when one candidate has unique expected-gap placement support, and conflicts with GAF or Hi-C support leave the gap unresolved. |
| `0.2.16` | Expanded `chromo manual --gfa` review. Manual dashboards now include graph-neighborhood filtering, a selected-contig upstream/downstream neighbor panel, overlap/orientation details, and same-reference neighbor flags so branching graph context is easier to compare during manual curation. |
| `0.2.15` | Added `chromo manual --gfa` graph context. Manual dashboards now embed per-contig GFA node evidence, graph complexity labels, degree/neighbor counts, coverage tags such as `RC:i`, and oriented neighbor summaries so manual breakpoint and ordering review can consider local assembly-graph structure. |
| `0.2.14` | Added `chromo gapfill --review-html`, a self-contained HTML review table for gapfill plans. It embeds the same TSV columns, supports filtering and accepted-fill toggles, and exports a reviewed-plan TSV for `--reviewed-plan`; the TSV and HTML writers now share one row-generation path. |
| `0.2.13` | Added reviewed gapfill-plan application for `chromo gapfill`. Planning output now includes an editable `accept_fill` column, and `--reviewed-plan` makes `--apply` fill only accepted rows after rechecking the current scaffold, contig pair, path nodes, and fillability; rejected or unaccepted rows fall back to N gaps. |
| `0.2.12` | Added optional Hi-C pair support to `chromo gapfill`. Gapfill plans now report Hi-C path support and best alternate support, and otherwise ambiguous graph branches can be resolved when one candidate has unique summed contact support at or above `--min-hic-path-support`; conflicting GAF and Hi-C support leaves the junction unresolved. |
| `0.2.11` | Expanded the input-file documentation with a dedicated graph-input section describing where to find matching GFA files, which reference-to-assembly PAF files to keep for raw and fixed FASTAs, and how optional GAF read-to-graph alignments are used by `chromo gapfill`. |
| `0.2.10` | Added optional GAF read-path evidence to `chromo gapfill`. Gapfill plans now report GAF support counts, and otherwise ambiguous graph branches can be resolved when one candidate path has unique support after `--min-gaf-mapq` filtering and meets `--min-gaf-path-support`; weak, tied, or missing support still leaves the junction unresolved. |
| `0.2.9` | Added `chromo gapfill`, a conservative graph-gap planning and optional application command. It writes `<prefix>.gapfill_plan.tsv`, refuses ambiguous or unverifiable GFA paths, applies sequence only with `--apply`, trims the right flank by the final graph overlap when filling, and falls back to inferred or fixed N gaps for unresolved junctions. |
| `0.2.8` | Added report-only `--gfa` graph context to `chromo sort` and `chromo fix`. Sorting now writes `<prefix>.graph_assignments.tsv` with resolved graph nodes, node degree/self-loop evidence, and direct links to overlap-best contigs; fixing now writes a graph context table beside the split report so reviewed contigs can be checked against the assembly graph before gapfill workflows. |
| `0.2.7` | Added `chromo scaffold --gfa` report-only graph evidence. When a GFA is provided, scaffolding now writes `<prefix>.graph_gaps.tsv` with resolved graph nodes, orientation-aware direct links, link overlap bp, short explicit GFA paths up to `--graph-max-path-edges`, intermediate candidate nodes, and missing/no-path statuses without changing FASTA output. |
| `0.2.6` | Added the first graph-evidence foundation: a tested GFA parser for segment/link records, orientation-aware edge lookup helpers, overlap-CIGAR handling that preserves complex overlaps as non-trim lengths, and synthetic graph-gotcha fixtures with GFA, PAF, GAF, Hi-C-like, and expected-path files for future roadmap development. |
| `0.2.5` | Added `chromo manual`, a self-contained HTML dashboard for manual dot-plot review, contig removal/restoration, order changes, breakpoints, inversions, scaffold labeling/export, FASTA downloads, recipe JSON export, and reproducible `chromo manual apply` recipe execution. |
| `0.2.4` | Added `chromo cut` for exact reviewed breakpoint cuts, with repeatable `--cut CONTIG:POS[,POS...]`, single-contig `--contig/--pos`, batch `--cuts-file`, cut-piece FASTA output, and an audit TSV report. |
| `0.2.3` | Added explicit terminal-overlap classification/rescue in `chromo sort`, richer scaffold overlap reporting, and `chromo scaffold --overlap-policy` modes for warn-only, reference-coordinate trimming, and sequence-confirmed trimming. |
| `0.2.2` | Reworked `chromo fix` so `--contigs`/`--contigs-file` only select the inspection subset, `--all` scans every candidate contig, `--mode` controls planner behavior for both scopes, and breakpoint limits apply per contig. |
| `0.2.1` | Tightened `chromo sort` duplicate filtering for contaminated/alternate-fragment assemblies by using span-based overlap by default, requiring both novel coverage thresholds, rescuing very large near-threshold alignments, and letting split candidates protect their secondary reference spans. |
| `0.2.0` | Added minimap2 PAF input for `chromo sort` and `chromo fix`, plus `chromo plot` PDF/SVG/PNG dot plots for coords/PAF with optional assignment-report query ordering. |
| `0.1.2` | Raised the default auto-split query-span support threshold to 5% so small terminal off-target blocks are reported for review instead of being cut automatically. |
| `0.1.1` | Tightened `chromo fix` breakpoint placement by collapsing adjacent same-reference/orientation runs, added complex same-reference orientation detection, added a run-level auto breakpoint budget, protected strong multi-reference split candidates during `chromo sort`, and documented the fix-before-sort workflow for suspected misjoins. |
| `0.1.0` | Initial public package with `chromo sort`, `chromo fix`, `chromo scaffold`, duplicate-overlap filtering, user-nominated contig splitting, conservative auto smoothing, inferred/fixed-gap scaffolding, and synthetic tests. |
