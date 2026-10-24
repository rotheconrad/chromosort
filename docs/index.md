---
title: Documentation
description: User guide for ChromoSort.
---

# ChromoSort Documentation

ChromoSort combines reference-guided assembly evaluation, graph and original-read investigation, and explicit reviewed curation. Begin with the original FASTA, investigate suspicious evidence, then select the sequence-changing operation the evidence supports.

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

- [FASTA-first assembly workflow]({{ '/fasta-first-workflow/' | relative_url }})
- [Graph evidence and investigation]({{ '/guides/assembly-graph-evidence/' | relative_url }})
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

- [chromo investigate]({{ '/commands/investigate/' | relative_url }})
- [chromo serve]({{ '/commands/serve/' | relative_url }})
- [chromo reads]({{ '/commands/reads/' | relative_url }})
- [chromo workflow]({{ '/commands/workflow/' | relative_url }})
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

1. Preserve the original FASTA and graph products, native identifiers, input
   hashes and alignment parameters. Retain alternative mappings when investigating
   competing placements.
2. Run `chromo eval assembly` on that exact FASTA and its reference evidence.
   Evaluation retains all contigs and creates inspection events without editing.
3. Initialize `chromo investigate` from the evaluation and open `chromo serve`.
   Attach exact matching contig topology and import unitig products when needed.
4. Follow oriented graph ends, overlaps, reference placements and local unitig
   alignments. Recruit original FASTQ reads for the focal question and inspect
   original bases, qualities, competing copies and distinguishing flanks.
5. Save source-bound findings and export an explicit review decision. Defer
   unresolved evidence; accepting an inspection does not authorize a sequence edit.
6. Choose reviewed cuts, reversals, sorting, scaffolding or gap fills only when
   justified. Preview workflow edits with `--plan-only`; scaffold FASTA/AGP gap
   filling follows scaffolding.
7. Realign the changed FASTA, evaluate it again and communicate the comparison
   with `chromo plot` and the saved provenance.

Use the [FASTA-first workflow]({{ '/fasta-first-workflow/' | relative_url }}) for
commands, recruitment and review handoffs. Software checks and the initial
PI227687 evidence path are documented in [assembly investigation acceptance]({{ '/assembly-investigation-acceptance/' | relative_url }})
and the [migration checklist]({{ '/assembly-migration-checklist/' | relative_url }}).
