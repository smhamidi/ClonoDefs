# Output guide

A run creates its output directory atomically. The report and tables are written even when zero rows qualify for the selected clonotype definition. Output identity and ranking use analysis-local IDs. Use the original ID and `input_row` to join files across processing stages.

| File | Contents |
| --- | --- |
| `run_report.md` | Plain-language summary, stage counts, exclusion reasons, applied rules and tree outcomes |
| `assignments.tsv` | One record per source row, with original ID, analysis ID, row and read counts, initial and final clone IDs, whether refinement moved the row, clonotype ID, input annotations if eligible, and stopping stage and reason |
| `stages.tsv` | Counts entering, continuing through, and stopping at each stage, plus a reason breakdown |
| `excluded.tsv` | Row number, IDs, first stopping stage, reason code and readable explanation |
| `clones.tsv` | Clone counts and abundance among clone-eligible reads, including members that fail the selected preset |
| `clonotypes.tsv` | Clonotype counts, abundance among qualified reads within the clone, and general and tree representative IDs |
| `clones/C….tsv` | Original AIRR records for each final clone in source order, with assignment columns appended |
| `unassigned.tsv` | Original records that have no clone, including input exclusions |
| `tree_status.tsv` | Whether each clonotype entered a tree and why it was omitted, if applicable |
| `trees/C….nwk` | Newick minimum spanning tree rooted at the configured reference |
| `trees/C….msa.fasta` | Verified multiple alignment when MUSCLE was used |
| `trees/C…_edges.tsv` | Parent, child and integer distance per tree edge |
| `trees/C…_edge_alignments.tsv` | Sequences compared for each edge and the corresponding distance |
| `manifest.json` | Settings, input SHA-256, source and export schema mappings, all counts, and tree provenance |

`input_row` starts at one after the header and counts parsed data records. Blank lines are ignored. Each source row appears once across the clone exports and `unassigned.tsv`. For rows with extra or missing fields, `source_fields_json` preserves the full original list of fields. On well-formed rows, the exported cell values and column order match the source. A source column that would collide with an appended name is renamed and the mapping appears in the manifest.

An `assigned` row has both IDs. A `clone_only` row has a clone ID and failed the selected clonotype rule. An `unassigned` row stopped before initial clone assignment. Every stopping reason is recorded once at the first stage where the row stops. Generated and disambiguated analysis IDs are recorded in `id_status`, along with the original ID in `source_sequence_id`.

When a count column is configured, `known_reads_*` sums valid positive read counts. Rows with invalid weights are included in the source row totals. Exact-sequence counts appear in `exact_nt_count` for rows that reached an enabled abundance check with nucleotide data. L1 records the selected comparison sequence and its source in `l1_vdj_nt` and `l1_nucleotide_source`.

The tree manifest differentiates an observed root from one assembled from germline annotations. It records the source row's analysis ID even when the tree contains a separate germline node. An omitted tree or clonotype leaves the clone and clonotype tables available.
