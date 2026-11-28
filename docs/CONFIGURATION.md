# Configuration guide

Choose one TOML file per run. Use the commented example as a starting configuration. `input.path` is required and is resolved relative to the TOML file unless it is absolute. Omitted settings use the defaults below. Similarity thresholds are fractions in `(0, 1]` and include the boundary, so `0.85` means at least 85%. [Example configuration](../config/analysis.toml)

Pass `validate path/to/analysis.toml` to the project launcher to check the settings, read the input, and count rows eligible for clone assignment and for the chosen preset. Pass `run path/to/analysis.toml --output results/my-run` to create results in a new directory. A relative output path starts at your current working directory. Add `--quiet` to suppress analysis progress messages and keep the final result and errors. The installed `clonodefs` CLI also accepts these commands. [Launch commands](../README.md#run-the-included-example)

## Input

Set these options under `[input]`. Field requirements and checking order are described in the [input guide](INPUTS.md).

| Setting | Default | Effect |
| --- | --- | --- |
| `path` | Required | Path to the input table or archive. |
| `source` | `"auto"` | Auto-detect IMGT exports, use `"imgt"` to select IMGT handling, or use `"airr"` for general AIRR. |
| `count_column` | `""` | Name of a column containing positive whole-number observation counts. An empty string uses one observation per row. |
| `partition_column` | `""` | Name of a sample, donor, or repertoire column. Abundance counting and clone grouping are independent within each value. An empty string treats the table as one group. |
| `minimum_exact_nt_count` | `4` | Minimum total observations of an exact nucleotide string. Use `1` to bypass the abundance check. |
| `reject_ambiguous_alignment` | `true` | Stop rows containing `N` in `sequence_alignment`. |
| `require_j_alignment` | `true` | Require a value in `j_sequence_alignment` if the input has the column. |
| `require_productive` | `false` | When `true`, require a true `productive` annotation. |
| `require_unambiguous_cdr3` | `false` | When `true`, allow only the 20 standard amino acids in `cdr3_aa`. |
| `ambiguous_call_policy` | `"first"` | Use the first reported V and J calls. `"reject_cross_gene"` also stops rows whose alternatives span more than one V or J gene. |

## Clone grouping

Set these options under `[clone]`. They apply with any clonotype preset. [Clone grouping methods and similarity scores](SCIENCE.md#clone-grouping)

| Setting | Default | Effect |
| --- | --- | --- |
| `algorithm` | `"consensus"` | Use consensus clustering with optional refinement, or `"all_pairs"` to require every pair in each group to meet the similarity cutoff. |
| `v_j_level` | `"gene"` | Match the V and J calls at `"family"`, `"gene"`, or `"allele"` level. |
| `cdr3_similarity_threshold` | `0.70` | Minimum CDR3 amino acid similarity for initial clone grouping. |
| `similarity_metric` | `"length_aware"` | Choose `"length_aware"`, `"hamming"`, `"levenshtein"`, or `"alignment"`. |
| `chunk_size` | `250` | Maximum number of distinct CDR3 strings per consensus batch. Use a positive integer. |
| `length_tolerance` | `0` | Maximum CDR3 length difference for merging consensus groups. |
| `ighj6_length_tolerance` | `1` | Length difference allowed when all J calls in the V/J block are `IGHJ6`. |
| `refine` | `true` | Allow annotated variants to move between consensus groups within the same V/J block. |
| `refinement_passes` | `5` | Limit on refinement passes. Use `0` to bypass refinement. |

Batch size, length tolerances, and refinement settings apply to `"consensus"`. The length tolerances and pass limit are nonnegative integers.

## Clonotype presets

Set `definition` under `[clonotype]` to `"L1"`, `"L2"`, `"L3"`, `"L4"`, or `"L5"`. The default is `"L3"`. Use the corresponding table below to adjust the chosen definition. [Clonotype methods](SCIENCE.md#clonotype-definitions)

### L1 · `[clonotype.l1]`

| Setting | Default | Effect |
| --- | --- | --- |
| `nucleotide_source` | `"auto"` | Use the alignment for IMGT rows with an annotated `sequence_alignment` and coordinates otherwise. `"alignment"` uses the ungapped alignment. `"coordinates"` uses the V-to-J interval of the oriented query. |
| `coverage` | `"exclude_incomplete"` | Stop rows explicitly marked incomplete. `"require_confirmed"` also requires a true `complete_vdj` annotation. |

### L2 · `[clonotype.l2]`

| Setting | Default | Effect |
| --- | --- | --- |
| `d_allele` | `"required"` | Require a D allele. `"when_applicable"` permits IGK and IGL rows without a D call. |
| `ambiguous_alleles` | `"exclude"` | Require one candidate per segment. `"first"` uses the first candidate. |
| `check_anchors` | `true` | Require the configured junction anchors and agreement between the intervening sequence and `cdr3_aa`. |
| `v_anchor` | `"C"` | First residue required in `junction_aa` when checking anchors. Use one standard uppercase amino acid. |
| `j_anchors` | `"WF"` | Allowed final residues in `junction_aa` when checking anchors. List one or more standard uppercase amino acids in the same string. |
| `require_in_frame` | `true` | Require a true `vj_in_frame` annotation. |
| `representative` | `"highest_v_identity"` | Rank the summary representative by V identity, or use `"abundance"` to represent the most abundant CDR3 variant. |

### L3 · `[clonotype.l3]`

| Setting | Default | Effect |
| --- | --- | --- |
| `v_j_level` | `"family"` | Match V and J at `"family"`, `"gene"`, or `"allele"` level in addition to exact CDR3. `"cdr3_only"` compares the exact CDR3 alone within each clone. |

### L4 · `[clonotype.l4]`

| Setting | Default | Effect |
| --- | --- | --- |
| `similarity_threshold` | `0.80` | Minimum similarity between every pair of CDR3s in a clonotype. |
| `similarity_metric` | `"levenshtein"` | Use normalized edit similarity, `"hamming"` for equal-length positional identity, or `"alignment"` for global alignment identity. |

### L5 · `[clonotype.l5]`

| Setting | Default | Effect |
| --- | --- | --- |
| `similarity_threshold` | `0.80` | Minimum positional identity between every pair of CDR3s in an equal-length group. |

If supplied directly under `[clonotype]`, `similarity_threshold` takes precedence over the L4 or L5 threshold. `similarity_metric` there takes precedence over the L4 metric and accepts the same values. L5 always uses Hamming similarity.

## Root and tree

Choose one of three values for `method` under `[root]`.

- `"inferred_germline"` (default) uses a separate germline node assembled from the selected representative's annotations.
- `"most_abundant_clonotype"` roots at the representative of the most abundant selected clonotype.
- `"highest_v_identity"` roots at the selected representative with the highest annotated V identity.

The optional `root_method` under `[tree]` takes precedence over `[root].method` when set to one of these values. [Sequence distance trees](SCIENCE.md#sequence-distance-trees)

| Setting under `[tree]` | Default | Effect |
| --- | --- | --- |
| `enabled` | `true` | Generate sequence distance trees where inputs are available. Set to `false` for assignments and summaries only. |
| `top_clones` | `5` | Choose this many of the most abundant clones across the run. `0` skips all trees. |
| `max_clonotypes_per_clone` | `30` | Limit on the number of comparable clonotypes selected per tree. Use a positive integer. |
| `require_complete_vdj` | `true` | Require a true `complete_vdj` annotation for tree representatives. When `false`, records with unconfirmed coverage can qualify. |
| `alignment` | `"muscle"` | Produce a MUSCLE multiple alignment, or use `"pairwise"` for built-in comparisons. |
| `distance_metric` | `"hamming"` | Count differing positions, or use `"levenshtein"` to count substitutions, insertions, and deletions in the ungapped sequences. |
| `muscle_executable` | `"muscle"` | Use the local MUSCLE 5 when installed for the default settings, then look for a command on `PATH`. An absolute path selects a specific executable. |
| `muscle_version` | `5` | Use `5` or `3` to match the installed MUSCLE command-line interface. |
| `muscle_timeout_seconds` | `120` | Maximum seconds for each MUSCLE invocation. |

For trees using the built-in method, select the pairwise alignment and edit distance.

```toml
[tree]
alignment = "pairwise"
distance_metric = "levenshtein"
```

The launcher installs MUSCLE 5.3 when trees are enabled, `top_clones` is positive, and the default MUSCLE alignment settings are selected. For a custom executable, set its path and major version. Direct use of the `clonodefs` CLI looks for an executable already installed. If a tree is skipped, the reason appears in `run_report.md` and the relevant clonotype entries in `tree_status.tsv`. [Local MUSCLE setup](../README.md#include-sequence-distance-trees) · [Output guide](OUTPUTS.md)
