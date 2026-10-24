# Assembly investigation engine provenance

The owner requested reuse of the PanSpy assembly capabilities in ChromoSort.
The extraction baseline is commit `843096913d6078abdb98a5ff2324baaf005c0dc5` from the local PanSpy repository.
PanSpy and all authentic source data remain unchanged. This record does not
assign a new license to upstream material: PanSpy has no selected project
license at this baseline. Owner-authorized migration is recorded here; no
third-party redistribution or licensing claim is inferred.

## Extraction boundary

`src/chromosort/_assembly` is an internal scientific engine. The listed modules
were extracted byte-for-byte from the baseline. ChromoSort owns the public
integration and user interface; there is no runtime dependency on the PanSpy
checkout, server, CLI, MCP application, demo assets or frontend. Historical
wire-format identifiers containing `panspy` deliberately remain compatible.
The internal core retains some unused pangenome/capsule operations; the public
integration must expose only its supported assembly operation allowlist.

The package uses standard-library SQLite plus optional external minimap2 and
MAFFT executables. Neighbor whole-source exact-anchor counting requires
`pyahocorasick>=2.1,<3`. Schema regression tests require `jsonschema`.
File locking uses `fcntl`: native Windows portability is not claimed.
Source IDs, content revisions, context revisions, readset hashes and exact
source binding are preserved; names alone never establish identity.

Scientific queries are bounded but synchronous. The hosting workflow must keep
long computation outside its interactive request thread and reject stale
selection responses. Existing engine jobs cover indexing and contribution
evidence preparation with cancellation and atomic publication; they do not
provide arbitrary query cancellation or resumable jobs.

## Regression transfer

Twenty baseline test modules live under `tests/assembly`. Their imports and
mock targets now resolve to the ChromoSort private engine. Historical dispatch
and synthetic demo helpers are test-only under `tests/assembly/_support`;
they are not installed as product transports. No synthetic fixture is presented
as authentic data. Core, context, indexing, physical ends, full-source overview,
contribution evidence/jobs, local imports, overlaps, exact-source reference
binding, dotplots, sequences, unitig correspondence, reads/qualities, flanks,
markers, candidate copies, neighbor anchors and walk navigation are covered.
PanSpy CLI/HTTP/MCP, scripts and its frontend tests are intentionally excluded;
ChromoSort integration and browser checks must exercise the new product surface.

Run the transferred suite with `PYTHONPATH=src .venv/bin/python -m unittest
discover -s tests -p 'test_*.py'` (which also discovers the existing product
suite), or `.venv/bin/python -m pytest tests/assembly`.

## Baseline SHA-256 inventory

These hashes describe upstream baseline bytes; subsequent reviewed changes
should be documented separately rather than replacing the original hashes.

| Upstream module | Baseline SHA-256 |
| --- | --- |
| `panspy/core.py` | `19e3f680a31b6799c297b870bd095954425d32d0b5f2e612a1c7089dfb6b0e92` |
| `panspy/context.py` | `c2d77ad2d1a07498d852b71300fb86799d00052cd403046a10398cc8181ecf39` |
| `panspy/dotplot.py` | `4df8dfaa7d1efd5f878318ef7c1cbd68c31b9820cc12c879c1dc6a7a07a4747b` |
| `panspy/evidence.py` | `a1a0016cbbbd1557517532e8a7aaeb2a1571e08b8f780eed821eb2f762cc7d89` |
| `panspy/evidence_jobs.py` | `8045ce3ae523204abc6a7d157d30d78ff39fc5faf7429b8cb321ec1698dd5963` |
| `panspy/gfa.py` | `30aa6660b1618f11a2f81bfb82d38360555fc096bf26d93a671717513f1fd556` |
| `panspy/indexed.py` | `a5626d9daf156cf9828f38ffa72589a675003c4422a6925f56eba2815d658ef0` |
| `panspy/local_import.py` | `988f794209f8c72e07dfa404d05d884cfcc45bd20031ee5a6bef72ef8c83ad44` |
| `panspy/overlaps.py` | `f1cfe10c413e946af4369c79f08a80e6e4795a04b3183839a95659da3ec8e14b` |
| `panspy/overview.py` | `9e8f81cda8908782189e1a98ef9e88334b563812c24cde0cb6b99d11014babf1` |
| `panspy/read_copies.py` | `d9c57cf96415249babc96628e96147103228c5ea57178fa8cb6a7a8e93a1f467` |
| `panspy/read_flanks.py` | `7ffed18c370d6d5788764f18d2d82fc626b97dee25a608c7fa66ad9cc6f5b3f0` |
| `panspy/read_marker_alignment.py` | `76b9f5aced4eb076b952a24415d46611d5d7cc57d413c5a39cab56a1a69a15b0` |
| `panspy/read_support.py` | `97f6fc46c4d766355414c8d605067027f3e1d6c34193c25ed416d9a7db2a6b42` |
| `panspy/reference_view.py` | `cb02f40fb5cb33fe771945c9a61e5c59d0343093b6a063c34e3ed300473edaa1` |
| `panspy/schemas.py` | `f354f58ae002568d511e13db71061820e60fd8898689ec8362765bdd67e9b8e5` |
| `panspy/sequence_view.py` | `733a00840e564a8c3b791e6b1af26e55e8571c902947ec0d3f6207a587f6198e` |
| `panspy/topology.py` | `70455d7925c940c227b0a3da67030fab4c4e0f7aecd69332819d0c0476956320` |
| `panspy/unitig_intervals.py` | `1082801ad6f338e497f7a48ee343eb9688e3c0d705ec5fe65de62b9609b72d38` |
| `panspy/unitig_neighbors.py` | `049f9bf3819fd51d1c7d7994373f5724ab22d8f36e798d01fed01ff649cf1513` |
| `panspy/unitig_sequences.py` | `3c36d9ec0ab7aee030d76d41abc518f1fc47f04a36a93a34f3f074181dd152fb` |

## ChromoSort extraction validation

On 24 October 2026 the transferred suite passed **204 tests** with
`.venv/bin/python -m pytest tests/assembly -q`. This includes actual installed
minimap2 and MAFFT checks, not only mocked subprocess tests. A separate
`unittest discover -s tests -p test_unitig_neighbors.py` run discovered and
passed all nine neighbor tests, confirming nested package discovery works.
The two initial failures were test-import migration mistakes affecting legacy
schema literals; restoring the original wire identifiers resolved both.
All 21 scientific source modules remained byte-identical to the baseline.
`git diff --check` passed. Ruff was unavailable in the local environment at
this check; this is not a lint-pass claim. These transferred regression results
do not replace ChromoSort integration, real-data navigation or browser checks.

## Reviewed extraction adjustments

`indexed.py` binds the union-find parent array as a helper default argument and
deletes the helper along with the arrays after component construction. This
preserves the algorithm and early memory release while avoiding a Ruff F821
closure-after-delete diagnostic. The table above retains the original baseline
hash. Integration regression checks cover indexed topology/components.

`reference_view.py` selects the correct source-binding explanation for the new
`chromosort-input-v1` adapter: exact per-record sequence comparison with a checked
manifest assembly, not the legacy reconstructed-FASTA-byte checksum procedure.
Legacy bundle imports and scientific calculations retain their original semantics.
