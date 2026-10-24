---
title: Assembly Graph Evidence
description: Investigate source-bound graph, unitig and original-read evidence, and distinguish topology review from reviewed sequence changes.
---

# Assembly Graph Evidence

Use this guide to investigate an assembly graph with `chromo investigate`, or to
understand what graph evidence can decide in commands accepting `--gfa`. Start
with the [FASTA-first workflow]({{ "/fasta-first-workflow/" | relative_url }}) when
reviewing a new assembly.

The main question is:

> Is the graph describing context, confirming a reviewed junction, or supplying
> sequence that can actually be applied?

## The Core Idea

Assembly graphs are powerful because they keep adjacency, orientation, paths,
walks, coverage tags, and sometimes sequence. They are also easy to overread.
ChromoSort treats graph evidence conservatively: most graph-aware modes report
context, while only explicit graph-fill application can insert graph sequence.

The safe mental model is:

```text
GFA topology -> review context
GFA sequence + validated path + reviewed apply -> possible FASTA change
```

## Investigate graph structure before choosing an edit

`chromo eval assembly` evaluates the original FASTA without removing records.
Initialize an investigation from its output, then open `chromo serve` to follow
a selected native contig through linked evidence:

```text
Original FASTA + reference alignment
  → evaluation and inspection events
  → exact matching contig graph and oriented physical ends
  → overlap checks, reference placements and unitig correspondences
  → bounded sequence comparisons and original-read evidence
  → saved source-bound finding and explicit review decision
  → reviewed curation, fresh alignment and evaluation (when justified)
```

The workbench preserves distinct physical end connections even when they share
a contig pair. Overlap evidence exposes the original reciprocal records, CIGARs
and literal suffix/prefix checks. Reciprocal links are two representations of
an adjacency, not independent molecular support. Reference-neighbor contigs can
appear outside the selected graph component; overlapping reference placements
alone do not prove that one sequence is redundant.

Follow unitig contributions into alignment-derived correspondences, select a
native interval, inspect its dotplot and request a bounded local alignment.
Recruit original FASTQ reads for the focal question, then compare marker calls,
qualities, competing copies and distinguishing flanks. The browser and
`investigate query` JSON operations access the same evidence and source revisions.
See [investigate]({{ '/commands/investigate/' | relative_url }}) for setup and the
[FASTA-first recipe]({{ '/fasta-first-workflow/' | relative_url }}) for recruitment
and review commands.

### Source and coordinate requirements

- Keep native names, sample/run labels and exact input identities. A matching
  filename, segment name or length does not establish sequence identity.
- A FASTA-only project has unknown topology. `attach-graph` requires a
  sequence-bearing contig graph whose complete segment set and sequence digests
  match the original FASTA. Import unitig products separately; they are not a
  replacement contig graph.
- Graph attachment preserves historical sources and findings. Recompute the
  selection on the active graph source before saving a new finding for review.
- Investigation windows use native **0-based half-open** coordinates before
  strand orientation. Existing curation review tables use **1-based closed**
  coordinates. Preserve the coordinate convention and projection method when
  moving evidence between them.
- Keep investigation caches outside Git and cloud sync. Saved findings carry
  source/context revisions and query scope; source data remain immutable.

### What original reads can establish

Original FASTQ bases and qualities are measurements distinct from
assembler-corrected sequences. A selected cohort is not whole-run depth, dosage or allele
frequency. Mapping against focal windows is conditional on those targets, and
exact-anchor recruitment can miss reads. Retain alternative reference mappings
for investigation and state the searched products and filters.

A read that lies entirely within a shared overlap cannot distinguish its two
neighbors. Require a molecule connecting the relevant markers to distinguishing
sequence before claiming that connection; chains through shared alleles can
switch between similar copies. Neither the highest returned alignment score nor
uniqueness within a searched subset establishes biological locus uniqueness.

### Review and curation boundary

Save the evidence, alternatives and rationale, then use **Saved → Review finding**
or `investigate review`. The handoff preserves findings and input identities and
updates a matching existing review event. Unresolved findings can be deferred.
Accepting an `inspect` event acknowledges review; it does not create a join, cut
or fill. Pending events block workflow application. Preview executable edits
with `workflow apply --plan-only --investigation-review ...`, then use the
existing reviewed curation interfaces and realign the changed FASTA.

## GFA Records ChromoSort Reads

| GFA record | What it represents | How ChromoSort uses it |
| --- | --- | --- |
| `S` | Segment or node. May contain sequence or `*` plus `LN:i:length`. | Node names, lengths, optional sequence, coverage tags, and node-level context. |
| `L` | Oriented link between two segments, with an overlap. | Direct adjacency, graph-neighborhood reports, path search, and overlap context. |
| `P` | Named path through oriented segments. | Unitig-to-contig projection when path names match contig FASTA names. |
| `W` | Named walk through oriented segments. | Unitig-to-contig projection for assemblies that encode contigs as walks. |

Segments with sequence are required when `chromo gapfill --apply` may insert
graph sequence. Report-only commands can use no-sequence graphs when segment
lengths are available through `LN:i`.

## Full GFA Versus `.noseq.gfa`

| Graph type | Good for | Limitation |
| --- | --- | --- |
| Full sequence GFA | Gapfill application, flank validation, graph sequence insertion. | Larger files; more expensive to move around. |
| `.noseq.gfa` with `LN:i` lengths | Topology review, graph-map projection, boundary overlays, graph neighborhood context. | Cannot supply inserted sequence for gapfill. |
| `.noseq.gfa` without lengths | Link topology only. | Coordinates cannot be projected reliably. |
| GFA without `P` or `W` records | Local node/link context. | Cannot project unitig coordinates onto contig FASTA coordinates. |

For investigation attachment, the no-sequence options above do not satisfy the
exact sequence-binding requirement. Use a full matching contig graph; the
no-sequence options remain useful for the report/projection commands.

Use the graph closest to the FASTA stage being reviewed. If the FASTA has been
renamed, split, manually exported, or scaffolded, an old graph may no longer
match its record names or flank sequence.

## Where Graph Evidence Appears

| Command | Graph input | What graph evidence can do |
| --- | --- | --- |
| `chromo investigate` / `chromo serve` | Exact matching contig graph plus separately imported unitig products. | Links oriented ends, overlap checks, placements, unitigs, local alignments and original reads; saves source-bound findings without editing FASTA. |
| `chromo sort --gfa` | Optional GFA. | Adds report-only graph assignment context. |
| `chromo manual --gfa` | Optional GFA. | Shows node badges, graph complexity, neighbors, links, overlaps, and same-reference context. |
| `chromo eval fix --gfa` | Optional GFA. | Adds graph node, unitig boundary, and local topology fields to review rows. |
| `chromo fix --gfa` | Optional GFA. | Writes graph context for fix review; split decisions remain alignment/review driven. |
| `chromo scaffold --gfa` | Optional GFA. | Writes report-only junction context by default. |
| `chromo eval scaffold --gfa` | Optional GFA. | Adds direct-link and short-path context to scaffold review rows. |
| `chromo graph-map` | Required GFA. | Projects unitig/path coordinates to contig coordinates when possible. |
| `chromo plot --gfa-overlay` | Optional GFA. | Draws projected graph intervals on the query axis. |
| `chromo gafprep --assembly-gfa` | Required GFA. | Writes a GraphAligner-oriented GFA for targeted read-to-graph alignment, preserving sequence while dropping audited hifiasm `A` records and pathological full-consuming links. |
| `chromo gapfill --gfa` | Required GFA. | Plans and, with reviewed `--apply`, can insert validated graph path sequence. |

## Report-Only Versus Sequence-Changing

Graph evidence is report-only unless a command explicitly says it changes
sequence.

| Evidence use | Sequence-changing? |
| --- | --- |
| Investigation queries, saved findings and review handoff | No |
| Manual dashboard graph neighborhood panel | No |
| Eval `graph_*` columns | No |
| Sort graph assignment context | No |
| Scaffold `graph_gaps.tsv` with default graph policy | No |
| `gafprep` sanitized GraphAligner GFA and audit tables | No |
| Scaffold graph-confirmed terminal overlap trim | Yes, only with explicit `--graph-overlap-policy confirm` and compatible overlap policy |
| Gapfill plan TSV | No |
| `chromo gapfill --apply` with fillable accepted paths | Yes |

This separation is intentional. Graph context can make a row suspicious or more
believable, but the sequence-changing step stays visible.

## Graph Complexity Labels

Graph reports and dashboards highlight complexity that should slow review:

| Signal | Meaning |
| --- | --- |
| Missing graph node | FASTA or assignment names do not resolve to GFA `S` records. |
| Direct edge | Adjacent records have an orientation-aware GFA link. |
| Short path | A small explicit GFA path connects the records within the configured search depth. |
| Branching | Multiple candidate graph paths exist. |
| High-degree node | A node participates in many graph links and may be repeat-like. |
| Self-loop node | The graph has a node connected to itself. |
| Unsequenced node | A path uses a segment without sequence, preventing sequence insertion. |
| Cycle guard | Path enumeration avoided cycles while searching. |

These labels do not mean "bad." They mean the graph is asking for review
instead of blind application.

## Practical Review Workflow

1. Confirm GFA `S` names match the FASTA stage or assignment rows being used.
2. Check whether sequence is needed. Use full sequence GFA for gapfill
   application; `.noseq.gfa` is often fine for topology review.
3. If contig dot plots use `p_ctg.fa` but graph evidence is unitig-level, run
   `chromo graph-map` or use `chromo plot --gfa-overlay`.
4. Read graph report fields beside alignment, read, and audit-table evidence.
5. Treat graph conflicts as review prompts.
6. Use `chromo gapfill` only when graph sequence should actually replace Ns.

Preflight the graph:

```bash
awk 'BEGIN{FS="\t"} $1=="S" {print $2; count++} count==10 {exit}' assembly_graph.gfa
awk 'BEGIN{FS="\t"} $1=="L" {print $2, $3, $4, $5, $6; count++} count==5 {exit}' assembly_graph.gfa
awk 'BEGIN{FS="\t"} $1=="P" || $1=="W" {print; count++} count==5 {exit}' assembly_graph.gfa
```

## Cheat Sheet

| If you need... | Use... |
| --- | --- |
| Local graph neighborhood context | `chromo manual --gfa` or `chromo scaffold --gfa`. |
| Unitig boundaries on contig dot plots | `chromo plot --gfa-overlay` or `chromo graph-map`. |
| Graph context in spreadsheet review | `chromo eval fix/scaffold/gapfill --gfa`. |
| Sequence through an N gap | `chromo gapfill --gfa --apply` after reviewed planning. |
| Topology only from hifiasm | `.noseq.gfa` with `LN:i` lengths and path/walk records. |

## Common Traps

Do not expect graph node names to survive arbitrary renaming. Compare GFA `S`
names with FASTA IDs and ChromoSort `new_name` values.

Do not use a no-sequence graph for gapfill application. It can report topology
but cannot supply inserted bases.

Do not treat direct graph links as automatic permission to trim, reorder, or
fill. Those are separate sequence-changing choices.

Do not project unitig coordinates onto contig plots unless the GFA has matching
`P` or `W` records or direct segment-to-contig names.

Do not resolve conflicting evidence silently. Graph, GAF, Hi-C, and reference
placement can disagree; ChromoSort keeps those cases reviewable.

## PI227687: graph evidence with unresolved origin

The PI227687 investigation follows a Gm06 discrepancy from contigs through unitigs, original HiFi molecules
and saved hifiasm corrected reads. A whole-original-input scan reproduced the
historical 213-read cohort byte for byte; a broader search retained 53,888 reads.
Comparisons place the repeat shortening at or before the saved corrected-read
stage. They do not identify the responsible correction round or establish the
true biological repeat length. Reference mappings place the C/T evidence broadly
on Gm06; its exact genomic copy and flanking placement remain unresolved.

A separate result supports the local adjacency represented by contig 243: 55
original molecules cross its ambiguous joining interval with at least 2,000 exact
matching bases in each flanking window. An exact graph cycle through 117 and
reverse 243 adds 129,323 bases per traversal, motivating a tandem-repeat
hypothesis. Local adjacency support does not establish copy number, complete
cycle placement or phase to the C/T marker class.

The detailed case-study report and evidence audit remain separate from this
documentation update. The [software acceptance record]({{ '/assembly-investigation-acceptance/' | relative_url }})
checks the workbench and handoff behavior separately from those biological
interpretations. This case does not authorize an automatic graph join or edit.

## What To Look At Next In ChromoSort

- Use [hifiasm Unitig-To-Contig Projection]({{ '/guides/hifiasm-graph-projection/' | relative_url }})
  when unitig GFA coordinates need to line up with contig FASTA plots.
- Use [Long-Read PAF And GAF Support]({{ '/guides/long-read-paf-gaf/' | relative_url }})
  to understand read evidence around graph paths and breakpoints.
- Use [Graph-Supported Gap Filling]({{ '/guides/graph-gap-filling/' | relative_url }})
  before applying graph path sequence.
- Use [Input Files]({{ '/input-files/' | relative_url }}#graph-input-files)
  for graph input contracts.
