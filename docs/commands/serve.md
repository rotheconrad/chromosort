---
title: chromo serve
description: Open the local shared investigation workbench for humans and agents.
---

# chromo serve

```bash
chromo serve --project /local/sample-investigation --contig native_contig
```

This is an alias for `chromo investigate --project /local/sample-investigation
serve`. It uses the same initialized project, source-bound evidence, local
loopback server, token and Saved/Decisions workflow. It does not create a second
project or execute edits. Optional `--source`, `--event` and `--port` mirror the
investigation server. Without `--source`, the initialized active source is used.

Start with [FASTA-first evaluation](../fasta-first-workflow.md), initialize an
investigation, then open the printed URL. Keep its token local. A UI snapshot is
not a fresh alignment or a biological validation. Use `chromo plot` for portable
intermediate-stage figures and exported findings for provenance.
