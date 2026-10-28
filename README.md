# ClonoDefs v1

ClonoDefs analyzes annotated B-cell receptor AIRR rearrangements. It assigns clones, applies one of five clonotype definitions **within each clone**, and builds distance trees for selected abundant clones. The outputs are plain TSV, Newick, and JSON. This is a new implementation; historical directories are reference material only.

## Install and run

Python 3.11 or newer is required. The core pipeline has no third-party runtime dependencies.

```bash
cd ClonoDefs_v1
python -m pip install -e '.[test]'
clonodefs validate config/analysis.toml
clonodefs run config/analysis.toml --output results/my_analysis
python -m pytest -q
```

`validate` checks the TOML options, input columns, row parsing, and how many rows qualify for the selected definition. It does not write analysis results. `run` requires a new output directory and writes it atomically. Edit `config/analysis.toml` and change `clonotype.definition` to `L1`, `L2`, `L3`, `L4`, or `L5`, then validate and run to a new output directory. The input path is relative to the TOML file. The output path is relative to the shell's working directory.

Each run writes `clones/C000001.tsv`, `clones/C000002.tsv`, and so on for **every assigned clone**. A clone file contains its full original AIRR rows plus the pipeline's `clone_id` and `clonotype_id`, so another tool can locate all rows for a clone using the ID in `clones.tsv`. The export is available even when tree generation is disabled. [Output reference](docs/OUTPUTS.md) documents row eligibility and the unambiguous handling of input files that already contain assignment-named columns.

The included `data/example_airr.tsv` is the first 1,000 records from the local `data/I1_mobille.tsv` dataset, retaining its AIRR columns. The dataset originates from `ClonoDefs_v0/data/I1_mobille/vquest_airr.tsv`. The original file was not modified. It is a workflow example, not a biological benchmark. The bundled configuration selects L2. Full input datasets and generated `results/` directories are ignored by Git; to analyze a full dataset, place it locally and update `input.path` in your TOML configuration.

## Input

The input must be a tab-separated AIRR table (`.tsv`, `.tsv.gz`, or a `.zip` containing exactly one TSV). Required columns: `sequence_id`, `v_call`, `j_call`, `cdr3_aa`. A configured `count_column` is also required when used. Other columns have these roles:

| Column | Use |
| --- | --- |
| `sequence`, `v_sequence_start`, `j_sequence_end` | Full rearranged nucleotide interval for L1; AIRR positions are 1-based inclusive |
| `d_call`, `junction_aa`, `vj_in_frame` | D allele, anchor check, and frame check for L2 |
| `sequence_alignment` or `sequence` | Exact nucleotide abundance filter when enabled |
| `productive` | Optional input filter |
| `v_identity` | Optional root selection |
| `fwr1`, `cdr1`, `fwr2`, `cdr2`, `fwr3`, `cdr3`, `fwr4` | Fallback source for tree nucleotide sequence if L1 interval is absent |

One input row counts as one observation by default. Set `input.count_column` to a positive integer AIRR column only when that column actually represents independent read abundance. Duplicate IDs are an error. Missing or invalid V/J calls, mixed heavy/light V and J loci, and invalid CDR3 AA cause row exclusion, recorded in `excluded.tsv`. The default `ambiguous_call_policy = "reject_cross_gene"` excludes rows with V or J alternatives from different genes. Same-gene allele alternatives remain visible in the output but cannot qualify for L2. `"first"` opts into the first listed V/J gene call. Amino acid CDR3s containing stop, unknown, or gap symbols are excluded because similarity would otherwise be difficult to interpret. `input.minimum_exact_nt_count` filters by the total count of identical `sequence_alignment` values (falling back to `sequence`); the default 1 disables this filter. `require_productive = true` retains only explicit true values. L2 additionally needs an unambiguous D allele, so ordinary light-chain records without D calls do not qualify for L2.

## Analysis and outputs

The stages are input validation and filtering → V/J and CDR3 clone assignment → selected clonotype definition → abundance summaries → representative selection → distance tree construction. [Scientific definitions and decisions](docs/SCIENCE.md) explain the biological rules and the choices made where the sources leave a question open. [Output reference](docs/OUTPUTS.md) defines every result file. [Architecture notes](docs/DEVELOPMENT.md) explain how to extend the implementation. [Validation record](docs/VALIDATION.md) summarizes the tests and larger AIRR runs.

The default tree root is an **observed** representative of the most abundant clonotype with usable nucleotide sequence. It is not inferred as the actual common ancestor. Tree edges use direct pairwise nucleotide edit distances, counting substitutions and indels; they form a descriptive minimum spanning tree, not a statistical phylogeny. Each edge has its own optimal alignment. The tree files do not contain a multiple sequence alignment.

## Configuration at a glance

| Setting | Default | Meaning |
| --- | --- | --- |
| `input.path` | required | AIRR table |
| `input.count_column` | empty | one read per row, or named positive integer column |
| `input.minimum_exact_nt_count` | 1 | minimum total count for an exact aligned nucleotide string |
| `input.require_productive` | false | require AIRR `productive = true` |
| `input.ambiguous_call_policy` | `reject_cross_gene` | reject V/J alternatives across genes, or use `first` |
| `clone.cdr3_similarity_threshold` | 0.70 | clone CDR3 AA threshold |
| `clone.similarity_metric` | `levenshtein` | `levenshtein` or same-length `hamming` |
| `clone.v_j_level` | `family` | V/J family or gene partition |
| `clonotype.definition` | `L3` | requested biological preset |
| `clonotype.similarity_threshold` | 0.80 | L4/L5 threshold |
| `clonotype.similarity_metric` | `levenshtein` | L4 metric: `levenshtein` or same-length `hamming`; L5 always uses positional identity |
| `tree.enabled` | true | create alignments and Newick trees |
| `tree.top_clones` | 5 | number of abundant clones to analyze; 0 suppresses trees |
| `tree.max_clonotypes_per_clone` | 30 | number of abundant clonotypes per tree |
| `tree.root_method` | `most_abundant_clonotype` | or `highest_v_identity` |

All options appear in `config/analysis.toml`. Unknown options, unsupported values, and incorrect TOML types fail validation. Edit the file rather than modifying Python code. If a different clone definition or algorithm is needed, see [scientific decisions](docs/SCIENCE.md) first: clone assignment and clonotype assignment are separate scientific questions.
