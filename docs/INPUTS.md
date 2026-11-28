# Input formats and fields

ClonoDefs reads one annotated immunoglobulin rearrangement table per run. It accepts general AIRR tables and the AIRR output from IMGT/HighV-QUEST. Use UTF-8 with a header of unique, nonblank column names. Blank records are skipped. Additional fields are carried into the output tables. [AIRR Rearrangement schema](https://docs.airr-community.org/en/stable/datarep/rearrangements.html) · [IMGT/HighV-QUEST](https://www.imgt.org/HighV-QUEST/)

## File formats

| Format | How to supply it |
| --- | --- |
| Tab-separated table | `.tsv` or tab-delimited `.txt` |
| Comma-separated table | `.csv` with AIRR field names, optionally prefixed with `imgt_airr_` |
| Gzip-compressed table | For example, `.tsv.gz` or `.csv.gz` |
| Archive containing a table | `.zip`, `.tar`, `.tar.gz`, `.tgz`, `.tar.xz`, or `.txz` |

An archive can contain accompanying files. ClonoDefs selects a single `.tsv` table when present, then looks for `.csv`, then `.txt`. If there is more than one candidate with the selected extension, extract the table you want to use and point `input.path` to that file. Archive entries with a filename stem ending in `parameters` are skipped.

For tables with prefixed column names, `imgt_airr_v_call`, for example, can supply `v_call`. `Seq_ID` can supply `sequence_id`. If both headers are present, the unprefixed AIRR name takes precedence.

`input.source = "auto"` interprets input as IMGT when both `sequence_analysis_category` and `junction_decryption` are present, or when a column has the `imgt_airr_` prefix. It interprets other tables as general AIRR. Use `source = "imgt"` for IMGT exports whose headers lack those indicators, or `source = "airr"` to force general AIRR coordinate handling. This choice affects the V(D)J nucleotide sequence used by L1 and trees. [Nucleotide source rules](SCIENCE.md#l1-exact-vdj-nucleotides)

## Required columns

| Column | Value used for analysis |
| --- | --- |
| `sequence_id` | Record identifier. ClonoDefs generates one for a blank ID and disambiguates duplicates. The source ID remains in the results. |
| `v_call`, `j_call` | Annotated V and J genes or alleles from a consistent immunoglobulin locus (`IGH`, `IGK`, or `IGL`). |
| `cdr3_aa` | CDR3 amino acid sequence. The comparison uses uppercase text, trims outer whitespace, and reads `#` as `.`. |
| Any configured count column | Positive whole number of observations represented by the row. Set `input.count_column` to its name. When unset, a row counts as one observation. |
| Any configured partition column | Sample, donor, or repertoire identifier. Set `input.partition_column` to its name to keep its groups separate. |

A table with only the first four columns can use L3, L4, or L5. Set `input.minimum_exact_nt_count = 1` when nucleotide data are unavailable. The table header is checked on `validate` and `run`.

## Additional evidence

| Used for | Input fields |
| --- | --- |
| Nucleotide quality and exact-sequence abundance | `sequence_alignment`. If that column is absent, exact-sequence abundance uses `sequence`. |
| J nucleotide alignment check and clone refinement | `j_sequence_alignment`. The default eligibility check applies when this column exists. |
| Optional productivity check | `productive` must be true when enabled. |
| L1 full V(D)J nucleotides | `sequence_alignment` for alignment mode, or `sequence`, `v_sequence_start`, and `j_sequence_end` for coordinate mode. `rev_comp` controls orientation for general AIRR. IMGT's `insertions` annotation affects coordinate availability. `complete_vdj` reports coverage. |
| L2 allele and junction checks | Allele-level `v_call`, `d_call`, `j_call`, and optional `d2_call` and `d3_call`. Default frame and anchor checks use `vj_in_frame` and `junction_aa`. `v_identity` ranks summary representatives. |
| Tree representative sequence | The V(D)J nucleotide interval and `complete_vdj`. When the interval is unavailable, the nucleotide regions `fwr1`, `cdr1`, `fwr2`, `cdr2`, `fwr3`, `cdr3`, and `fwr4` can supply a tree sequence. |
| Tree rooting | `v_identity`, `j_identity`, and `d_identity` rank germline reference candidates. The reference uses segment germline alignments with junction contributions (`np1` through `np4`, as applicable), or `germline_alignment`. |

Boolean fields accept `T` or `F`, `true` or `false`, and `1` or `0`, regardless of case. A blank field has no confirmed value.

## Input checks

1. Check that each record has the same number of cells as the header and that its configured observation count is valid.
2. Check the nucleotide alignment for `N` when `reject_ambiguous_alignment` is enabled.
3. Apply the exact-sequence count minimum when it is above one. The uppercase string in `sequence_alignment` is the counting key when that column exists, including any gap characters. If the column is absent, the key comes from `sequence`. A blank key cannot pass this check. Counts sum the observations from rows that pass steps 1 and 2, within each configured partition. The default minimum is four.
4. Require explicit productive annotation if `require_productive` is enabled.
5. Check for usable V and J calls from the same locus and a CDR3 amino acid sequence. Use the first reported V and J calls by default. `reject_cross_gene` stops a row when V or J has candidates spanning multiple genes. When enabled, `require_unambiguous_cdr3` requires the 20 standard amino acids. If `require_j_alignment` is enabled and the column exists, require a J nucleotide alignment. If a partition column is configured, require a value in it.

Each row that stops appears with its first stopping reason in the results. Rows that pass these checks enter clone grouping and can then be checked against the selected clonotype definition. [Analysis methods](SCIENCE.md) · [Output guide](OUTPUTS.md)
