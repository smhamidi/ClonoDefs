# Output guide

Open `run_report.md` for a summary of the run, the settings used, the count at each stage, and the reasons rows stopped or trees were skipped. Results are written to the new directory specified by `--output`. A successful run writes the report and assignment tables even when no rows qualify.

## Result files

| File | Contents |
| --- | --- |
| `run_report.md` | Human-readable summary, applied rules, stage counts, stopping reasons, and tree outcomes |
| `assignments.tsv` | One entry per input row with IDs, counts, normalized annotations when eligible, clone and clonotype assignments, and the first stopping reason |
| `stages.tsv` | Counts of rows and known observations entering, continuing, and stopping at each stage, plus counts by reason |
| `excluded.tsv` | First stopping stage, reason code, and readable explanation for each row that stops |
| `clones.tsv` | One entry per final clone with its row count, observation count, and number of clonotypes |
| `clonotypes.tsv` | One entry per clonotype with counts, clone ID, and summary and tree representative IDs |
| `clones/<clone_id>.tsv` | Source records in each final clone, in input order, with assignment columns appended |
| `unassigned.tsv` | Source records without a clone assignment |
| `tree_status.tsv` | A status and explanation for each clonotype's tree selection outcome |
| `trees/<clone_id>.nwk` | Rooted minimum spanning tree in Newick format |
| `trees/<clone_id>.msa.fasta` | Multiple sequence alignment when MUSCLE was used and the tree was written |
| `trees/<clone_id>_edges.tsv` | Parent node, child node, and integer distance for each tree edge |
| `trees/<clone_id>_edge_alignments.tsv` | Aligned sequences and representative IDs for each edge. `edit_distance` holds the edge distance under the selected metric. |
| `manifest.json` | Settings, software versions, input SHA-256, source and export column mappings, stage counts, and tree details |

## Follow an input row

Use `input_row` to join the assignment, exclusion, and source export tables within a run. It starts at one after the header and counts data records. Blank lines are ignored. The source ID appears in `source_sequence_id`. `sequence_id` is the unique analysis ID. For missing or duplicate IDs, `id_status` records why a new analysis ID was generated.

The `status` field in `assignments.tsv` gives the outcome for each row.

| Status | Outcome | Location of source record |
| --- | --- | --- |
| `assigned` | Clone and clonotype assigned | `clones/<clone_id>.tsv` |
| `clone_only` | Clone assigned. A preset evidence check stopped the row before clonotype assignment. | `clones/<clone_id>.tsv` |
| `unassigned` | An input check stopped the row before clone assignment. | `unassigned.tsv` |

`stopped_at`, `reason`, and `explanation` give the first stopping decision. `initial_clone_id` (prefix `I`) and `clone_id` (prefix `C`) identify independently ranked groups before and after refinement in the same run. A true `refinement_moved` value means the row changed groups at least once during refinement. Clonotype IDs such as `C000001_T0001` identify a group within its final clone. These IDs belong to the run that produced them.

Every data record appears exactly once across the per-clone tables and `unassigned.tsv`. The source column order and cell values are preserved for well-formed records. If a source column name collides with an appended name, it is renamed and the mapping is recorded in `manifest.json`. When a record has too many or too few cells, its full source field list is stored in `source_fields_json` in `unassigned.tsv`.

## Interpret the counts

`sequence_rows` counts input records. `read_count` sums the observations those records represent. Each row counts once by default. With a configured count column, the `known_reads_*` totals in `stages.tsv` sum available positive counts, and rows without a valid count still appear in row totals. `exact_nt_count` is populated for rows that reached an enabled abundance check with nucleotide data.

`clones.tsv` reports `fraction_of_eligible_reads` out of all observations assigned to clones, including rows without clonotypes. `clonotypes.tsv` reports `fraction_of_qualified_clone_reads` out of observations assigned to any clonotype in that clone. For L1, `l1_vdj_nt` and `l1_nucleotide_source` in `assignments.tsv` show the nucleotide comparison sequence and source where available.

## Interpret tree results

Use `tree_status.tsv` to check whether a clonotype was included, lacked a sequence with the required coverage, had a different sequence region, fell outside the configured limits, or was skipped for another reason. A tree skip leaves the clone and clonotype assignments available.

`manifest.json` identifies the root node and its source row. With an inferred germline root, the node has its own ID and its nucleotides come from the source row's germline annotations. An observed root uses the selected clonotype's tree representative. The edge and alignment files show the sequences compared and the integer distance on each branch. [Sequence distance trees](SCIENCE.md#sequence-distance-trees)
