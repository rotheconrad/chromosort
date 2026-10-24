---
title: Documentation
description: User guide for ChromoSort.
---

# ChromoSort Documentation

ChromoSort is a reference-guided assembly curation toolkit for sorting contigs, conservatively cleaning mostly-correct assemblies, splitting reviewed chimeric contigs, making manual cuts, reviewing dot plots, scaffolding ordered contigs, applying reviewed graph-supported gap fills, and plotting existing whole-genome alignments.

This documentation is organized as a user guide for installing ChromoSort, preparing inputs, running common workflows, and reading command outputs.

The most important workflow rule is that alignment evidence matches one exact
FASTA pair. MUMmer coords or minimap2 PAF generated from `raw.fa` can support
multiple decisions about `raw.fa`, but edited outputs such as `ordered.fa`,
`fixed.fa`, manual FASTA exports, and scaffold FASTAs need fresh alignments
before they are used as inputs to another alignment-dependent command.

## Publication candidate

- [Aligned orientation and competing-plan review]({{ '/review-proposals/' | relative_url }})
- [Read continuity and gap inspection]({{ '/review-refinement/' | relative_url }})

- [Labeled references and subgenomes]({{ '/labeled-references/' | relative_url }})
- [Assembly graph investigation]({{ '/commands/investigate/' | relative_url }})
- [Supervised analysis workflow]({{ '/commands/workflow/' | relative_url }})
- [Read evidence figures and replay]({{ '/commands/reads/' | relative_url }})
- [Read figure design provenance]({{ '/read-figure-port/' | relative_url }})
- [Public benchmark inputs and validation]({{ "/benchmarks/" | relative_url }})
- [Release preparation]({{ '/release-preparation/' | relative_url }})

## Start Here

- [Installation](https://rotheconrad.github.io/chromosort/installation/)
- [Input files](https://rotheconrad.github.io/chromosort/input-files/)
- [Workflows](https://rotheconrad.github.io/chromosort/workflows/)
- [Agent and review playbook]({{ '/review-playbook/' | relative_url }})
- [Agent readiness roadmap]({{ '/agent-readiness-roadmap/' | relative_url }})
- [Agent task recipes]({{ '/agent-task-recipes/' | relative_url }})
- [Concepts]({{ '/concepts/' | relative_url }}) for dot plots, contig fixing,
  scaffolding, and gap filling.
- [Guides]({{ '/guides/' | relative_url }}) for ChromoSort-specific evidence,
  command, review, and worked-example guides.
- [Command reference](https://rotheconrad.github.io/chromosort/commands/)
- [Production upgrade roadmap]({{ '/roadmap/' | relative_url }})

## Commands

- [chromo sort](https://rotheconrad.github.io/chromosort/commands/sort/)
- [chromo clean](https://rotheconrad.github.io/chromosort/commands/clean/)
- [chromo eval](https://rotheconrad.github.io/chromosort/commands/eval/)
- [chromo fix](https://rotheconrad.github.io/chromosort/commands/fix/)
- [chromo cut](https://rotheconrad.github.io/chromosort/commands/cut/)
- [chromo manual](https://rotheconrad.github.io/chromosort/commands/manual/)
- [chromo gafprep](https://rotheconrad.github.io/chromosort/commands/gafprep/)
- [chromo plot](https://rotheconrad.github.io/chromosort/commands/plot/) and
  [dot-plot interpretation]({{ '/dot-plots/' | relative_url }})
- [chromo graph-map](https://rotheconrad.github.io/chromosort/commands/graph-map/)
- [chromo scaffold](https://rotheconrad.github.io/chromosort/commands/scaffold/)
- [chromo gapfill](https://rotheconrad.github.io/chromosort/commands/gapfill/)

## Running Analyses

- [Output files](https://rotheconrad.github.io/chromosort/outputs/)
- [Concepts]({{ '/concepts/' | relative_url }}) for the educational framework
  behind plotting, fixing, scaffolding, and gap filling.
- [Guides]({{ '/guides/' | relative_url }}) for ChromoSort command decisions,
  reports, reviewed plans, sequence-changing outputs, worked review paths, and
  handoff checklists.
- [Agent and review playbook]({{ '/review-playbook/' | relative_url }}) for
  choosing one primary coords or PAF alignment, inversion review,
  long-read/GFA/GAF evidence, and handoffs between chats or projects.
- [Agent readiness roadmap]({{ '/agent-readiness-roadmap/' | relative_url }})
  for coding-agent setup, shared checks, and implementation guardrails.
- [Agent task recipes]({{ '/agent-task-recipes/' | relative_url }}) for
  change-type checklists that map files, docs, and tests.
- [Architecture](https://rotheconrad.github.io/chromosort/architecture/) for
  algorithm, data-model, evidence, and command-activation details.
- [Production upgrade roadmap]({{ '/roadmap/' | relative_url }})
- [Troubleshooting](https://rotheconrad.github.io/chromosort/troubleshooting/)

## Project Information

- [Current status and version history](https://rotheconrad.github.io/chromosort/status/)
- [Contributing](https://rotheconrad.github.io/chromosort/contributing/)

## Main Workflow

1. Generate MUMmer `show-coords` or minimap2 PAF alignments between the reference and assembly.
2. For mostly-correct assemblies, use `chromo clean` for conservative
   sort-filter-fix cleanup, then re-align the cleaned FASTA.
3. For more complex cases, use `chromo plot` and the
   [dot-plot guide]({{ '/dot-plots/' | relative_url }}), then use
   `chromo manual` when helpful to inspect suspicious contigs.
4. Use `chromo eval` and task-specific `chromo manual` dashboards when outlier
   `fix`, `scaffold`, or `gapfill` decisions need table or GUI review.
5. Use `chromo eval all` plus `chromo gafprep` when targeted GAF evidence is
   needed across fix, scaffold, and gapfill review without a full-depth
   read-to-graph alignment.
6. Use `chromo fix` or `chromo cut` for reviewed sequence edits.
7. Re-align the fixed assembly.
8. Use `chromo sort` to assign, filter, orient, and order contigs.
9. Re-align again if a later command should operate on `ordered.fa` rather than
   on the original assembly and its assignment report.
10. Use `chromo graph-map` or `chromo plot --gfa-overlay` when unitig-level GFA
   features need to be projected onto contig FASTA coordinates.
11. Use `chromo scaffold` to build one scaffold per reference sequence.
12. Use `chromo gapfill` only when reviewed GFA paths should replace N gaps.

- [Assembly investigation acceptance]({{ '/assembly-investigation-acceptance/' | relative_url }})
- [Assembly migration checklist]({{ '/assembly-migration-checklist/' | relative_url }})

Start with the [FASTA-first assembly workflow](fasta-first-workflow.md): evaluate, investigate, review, curate and realign. Human commands and agent JSON operations share the same evidence.
