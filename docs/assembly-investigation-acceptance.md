---
layout: default
title: Assembly investigation acceptance
---

# Assembly investigation acceptance

The PI227687 acceptance program exercises ChromoSort's assembly investigation
API against authentic local HiFiASM graphs, original retained HiFi reads and
existing ChromoSort reference evidence. It does not import the PanSpy runtime,
change assemblies, or apply curation decisions. The scientific case was developed
in PanSpy through v0.21; the acceptance program recomputes its key results through
`chromosort.investigation.Investigation.call` and the extracted ChromoSort engine.

Run from a checkout with the investigation dependencies, minimap2 and MAFFT:

```bash
python scripts/validate_assembly_investigation.py \
  --project /private/tmp/chromosort-investigation-acceptance
```

Use `--data` and `--reference` to override local input locations. This is an
opt-in authentic-data integration check, not part of ordinary CI or the portable
synthetic test suite. It indexes about 2.3 billion sequence bases and temporarily
regenerates complete-source FASTAs for independent mapping. Allow several GB of
local disk space. No authentic sequences or large receipts belong in Git.

On 24 October 2026, the complete program passed against the default authentic
inputs using ChromoSort's extracted engine, minimap2 2.31-r1302 and MAFFT 7.526.
The run recomputed the interactive evidence and independent whole-source
mappings. A subsequent identity-matched mapping reuse also passed, including
75 original-read base/quality checks across the five distinguishing 1076l
positions. This records execution acceptance, not user acceptance of the UI.

`--skip-whole-source-mapping` is a development shortcut. Its report explicitly
says `api_passed_whole_source_mapping_skipped`; it is not full acceptance.
Successful complete-source mappings may be reused only when the stored input
hashes, cohort, tool version and options match. Temporary FASTAs are deleted.

## Inputs and provenance

The default source root is
`~/Library/Application Support/PanSpy/data/LeeV3-all`:

| Input | Expected identity and use |
| --- | --- |
| `assembly/PI227687.bp.p_ctg.gfa` | 2,572 primary segments; 1,096,050,566 bases |
| `assembly/PI227687.bp.p_utg.gfa` | 6,888 processed unitigs; 1,198,658,451 bases |
| `hifi-read-support-v016/reads.fastq` | 213 retained original reads; 3,548,562 bases |
| `hifi-read-support-v016/manifest.json` | Original sample, run, recruitment scope and mapping provenance |

The script checks fixed SHA-256 values for both authentic GFAs and the FASTQ.
It stages an unchanged FASTQ copy and a manifest rebound to the new catalog's
source/context identities. The original manifest path and checksum are retained;
recruitment and scientific provenance are preserved. It never edits the originals.

The default reference evidence directory is
`~/Library/CloudStorage/OneDrive-UniversityofGeorgia/Soybean/61_PanSeer_Tests/Lee/provenance/assembly_qc/PI227687`.
Import checks the source FASTA checksum against the exact graph sequences and
retains checksums for assignments, run summary and PAF evidence. This legacy PAF
has no base-level CIGAR tags: its reference blocks provide approximate context.

Only the new active project is written. It must be outside cloud sync and Git.
The example `/private/tmp` location is disposable; copy or recreate a desired
longer-lived project in a suitable local application-data directory.

## Computed acceptance chain

| Step | Required result |
| --- | --- |
| Primary graph | Component around `ptg000031l`: 031l, 034l, 117l and 243l; four physical connections from eight source records |
| Physical ends | Retain both distinct 117l/243l end pairs; reciprocal records are not independent supporting molecules |
| Reference evidence | Gm06 context includes disconnected 225l; 225l retained, 117l `duplicate_overlap`, 243l `below_min_aligned_bp` |
| Unitig interval | Actual processed-unitig correspondence, source-qualified coordinates and construction evidence |
| Local insertion | Contig `[74599,74699)` versus reverse 5335l `[31551,31652)`; one contig gap opposite T; ungapped alignment rows preserve input sequences |
| Original read windows | 45 exact 117l, 0 exact complete 5335l, 114 other spanning, 54 unresolved; comparison with 225l identifies 26 of the other windows |
| Conflicting cohort | Exactly 15 reads and 36 retained marker words; no truncated cohort |
| Candidate scan | Both complete sources searched: 9,460 segments and 2,294,709,017 bases; 1076l has C/T at native positions 20242 and 29335 |
| Original C/T bases | Each of 15 reads inspected at both sites through local candidate alignment; every original native base and quality checked against FASTQ |
| Neighbor inspection | Both immediate neighbors and source overlaps; no selected C/T read crosses into conservative neighbor-only sequence |
| Long exact context | 1101l `[29500,30000)` occurs once in each complete source and exactly matches three retained reads |
| Individual qualities | Read suffixes 33490082, 34998168 and 39324813 carry oriented A at Q40, Q17 and Q10; each original native coordinate is checked |
| Remaining phase gap | Illustrated read reaches shared 1076l boundary 11568; marker 20242 remains 8,674 bp away |
| Stale evidence | Incorrect source revision, read checksum and context revision rejected |

Every local alignment is checked for exact recovery of the original ungapped
input rows. The 15 candidate alignments retain competing mappings and missing
exact-context localization. One missing exact marker is not treated as an absent
allele. The 36 words are overlapping evidence for four sequence differences,
not 36 independent variants.

Independent byte comparisons also require that 1673l equals the complete 225l
sequence, 1776l equals the reverse complement of 117l `[43288,89478)`, and 1101l
equals 117l `[2908,63044)`. The overlap
`1101l[43271:60136] == 1076l[0:16865]` is exact. Applying two substitutions and
an AT insertion to 117l `[46179,92288)` must reconstruct the complete 1076l.
These correspondences do not prove which unitig an assembler traversed.

## Mapping scopes are deliberately separate

The interactive candidate API scans complete sources for the requested C/T
signature and includes the two primary-contig controls. Its read mapper competes
among those returned windows. The neighbor API maps against the seed and its
immediate neighbors, and aligns those unitigs to the two selected contig controls.
Their mapping qualities and best scores are conditional on those target pools.

The independent acceptance stage maps the complete 15-read cohort against every
primary segment and every processed unitig. It also maps the 213-read collection
against every processed unitig. Its parameters are:

```text
minimap2 -x map-hifi -c --cs=long --secondary=yes -N 100 -p 0.5 -I 4G -t 4
```

The fixed result, originally obtained with minimap2 2.31-r1302, requires:

- All 15 reads align over their full query length to 1076l with the highest
  returned processed-unitig score; MAPQ remains 2–10.
- Competing returned unitigs include 1673l, 1776l and partial 5335l matches.
- Of 213 reads, 17 map to 1101l, 15 reach neighbor-only sequence and nine cross
  its overlap boundary. For 5335l the corresponding counts are 168, 20 and 20.
- Zero selected C/T reads cross either conservative neighbor boundary.

These whole-source results must not be presented as the interactive restricted
mapper's output. Likewise, the independent historical all-allele context scan
found six candidates, including a partial 5335l context; the current interactive
signature query returns the C/T candidate and the two selected controls. Source
graph navigation and the independent mappings retain the alternative context.

The original independent flank study sampled 575 short windows and 115 long
windows. The interactive API uses a different bounded sampling grid. Acceptance
requires the actual unique 500-bp context, its whole-source counts and its three
original-read matches; it does not equate the two sampling grids.

## Receipts and review

The project contains `acceptance/summary.json` with status, source identities,
input hashes, checks, timings and exact API arguments. `acceptance/query-examples.json`
contains reusable insertion, cohort, candidate and neighbor queries for the
browser or CLI. Individual API JSON responses and whole-source PAFs remain beside
that summary. They contain authentic sequence/read information and stay local.

The final biological conclusion remains limited: the reads fit a represented C/T
unitig, and separate molecules support a 117l-like left neighborhood. No observed
molecule connects that distinguishing context to the C/T marker pair. Neither
graph adjacency, a best alignment, exact assembly uniqueness nor chained read
overlap assigns a unique genomic origin, genotype, polishing error or scaffold
join. Original recruitment was bounded and selected; its counts are not an
unbiased depth or allele-frequency estimate.

## Validated local handoff

The completed cache and receipts were preserved at
`~/Library/Application Support/ChromoSort/PI227687-investigation`. Historical
receipt paths still identify the original `/private/tmp` execution, rather than
rewriting provenance after copying. Four saved landmarks expose physical ends,
the one-base alignment, C/T candidate evidence and the unresolved neighbor phase
link. See the [migration checklist](assembly-migration-checklist.md) for launch
instructions, final validation counts, independent reviews and deferred limits.
