# Validation record

The test suite passed on Python 3.11 and 3.14 with 42 tests in each environment. It covers all five definitions, inclusive thresholds, a fixed-clone starter fixture, actual CDR3 lengths, the IGHJ6 length exception, IMGT-corrected nucleotide intervals, reverse-strand AIRR coordinates, read weighting, archives, row conservation, and tree roots. Ruff checks and formatting checks passed.

## Full input runs

The input filter omitted singleton filtering in the rows marked with a minimum of one. The other listed settings use the shipped configuration. MUSCLE 5.3 produced the multiple alignments. Tree skips due to preset or coverage eligibility were recorded.

| Dataset | Preset | Exact-count minimum | Input rows | Rows in clones | Rows with clonotypes | Clones | Clonotypes |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| I1_mobille | L1 | 1 | 33,599 | 33,554 | 33,552 | 155 | 16,638 |
| I1_mobille | L2 | 1 | 33,599 | 33,554 | 2,325 | 155 | 244 |
| I1_mobille | L3 | 1 | 33,599 | 33,554 | 33,554 | 155 | 1,151 |
| I1_mobille | L4 | 1 | 33,599 | 33,554 | 33,554 | 155 | 430 |
| I1_mobille | L5 | 1 | 33,599 | 33,554 | 33,554 | 155 | 430 |
| Starter sc1_BORJ | L3 | 4 | 269,619 | 148,661 | 148,661 | 94 | 319 |
| Starter sc2_VERM | L2 | 1 | 31,842 | 31,726 | 14,752 | 186 | 324 |
| Starter sc2_DUMJ | L5 | 4 | 235,528 | 158,485 | 158,485 | 162 | 181 |
| Starter V100_RAVC | L3 | 4 | 532,948 | 396,165 | 396,165 | 123 | 305 |
| Starter Vmut_KARG | L1 | 4 | 236,316 | 150,130 | 150,121 | 693 | 2,098 |
| Karagiannis M652_2 CSV | L2 | 1 | 2,359 | 2,359 | 368 | 317 | 72 |
| Karagiannis M652_2 CSV | L2 with light chains enabled | 1 | 2,359 | 2,359 | 1,476 | 317 | 232 |

An independent reader compared original cell values against the union of the per-clone and unassigned exports for the first 11 runs. All 1,476,607 row occurrences were present exactly once. It also reconciled the assignments, exclusion stages and group summary counts, and checked the root, node counts and edge alignment distances for all 47 written trees in those runs. A separate check verified that all 33,552 L1 assignments on I1 matched the expected ungapped IMGT nucleotide interval within their clone. The controlled IGHJ6 test verifies that L4 can group two different CDR3 lengths and L5 separates them.

## Starter comparison

The checked-in starter was executed through clone and clonotype assignment on sc1_BORJ. Its preclustering workers were run serially in their original order so their results could be compared locally. The same **148,661 input IDs** passed in both versions. The starter produced 96 clones and the corrected workflow produced 94. **89 clone memberships and all 319 L3 clonotype memberships matched exactly**, ignoring analysis-local IDs. The corrected results use each record's CDR3 length and evaluate refinement across the groups instead of stopping inside the first iteration.

These comparisons establish agreement with the stated rules and quantify the effect of the implementation changes. The starter reference is useful for compatibility checks and the input datasets exercise the workflows at scale.
