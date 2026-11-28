# ClonoDefs

ClonoDefs groups annotated B-cell receptor rearrangements into clones and clonotypes. It reads AIRR rearrangement tables, including IMGT/HighV-QUEST exports. A **clone** groups rearrangements by their V and J calls and CDR3 amino acid similarity. A **clonotype** is a group within a clone formed by one of five definitions. The results account for every input row, including rows that receive no assignment.

## Run the included example

Use Python 3.11 or newer. From the repository root, create an environment, install ClonoDefs, and run the bundled 1,000-row example.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e .
clonodefs validate config/analysis.toml
clonodefs run config/analysis.toml --output results/example
```

`validate` checks the settings and reports input and preset eligibility without creating results. `run` creates a new results directory. Choose a different `--output` path for each run.

## Analyze your data

Set `input.path` in the TOML file to your AIRR table or archive. Relative input paths start at the TOML file's directory. The table needs `sequence_id`, `v_call`, `j_call`, and `cdr3_aa`. Some presets and trees use additional annotations. See [input formats and fields](docs/INPUTS.md).

By default an exact nucleotide sequence needs at least four observations to enter clone assignment, and each input row counts as one observation. For a table with one row per unique rearrangement, set `input.count_column` to the column that holds its count, or set `input.minimum_exact_nt_count = 1` to turn off the abundance filter. Set `input.partition_column` to a sample or donor column when groups should be analyzed independently. See the [example configuration](config/analysis.toml) and [configuration guide](docs/CONFIGURATION.md).

### Choose a clonotype definition

Set `clonotype.definition` to one of these values. Each definition has its own settings under `[clonotype.l1]` through `[clonotype.l5]`.

| Preset | Default comparison within each clone |
| --- | --- |
| L1 | Exact full V(D)J nucleotide sequence |
| L2 | Same V, D, and J alleles and exact CDR3 amino acids, with annotated frame and junction anchor checks |
| L3 | Same V and J families and exact CDR3 amino acids |
| L4 | Same V gene and at least 80% CDR3 amino acid similarity by normalized Levenshtein distance |
| L5 | Same V gene, same CDR3 length, and at least 80% positional amino acid identity |

The included example selects L3. The `[clone]` settings control clone grouping for all five presets. The [analysis methods](docs/SCIENCE.md) explain how clone membership, clonotypes, and representatives are chosen.

### Include sequence distance trees

Tree generation is enabled in the example configuration. It uses MUSCLE 5 when available. You can configure MUSCLE 3, use the built-in pairwise method, or disable trees. Clone and clonotype tables are available when a tree is skipped, and the report gives the reason. See the [tree settings](docs/CONFIGURATION.md#root-and-tree) and [tree methods](docs/SCIENCE.md#sequence-distance-trees).

## Read your results

Open `results/example/run_report.md` for the analysis settings, row counts at each stage, reasons for exclusions, and tree outcomes. Use `assignments.tsv` to look up any input row. The `clones/` tables and `unassigned.tsv` together contain every input row, with its source fields. See the [output guide](docs/OUTPUTS.md) for the files and fields and [verify your installation](docs/VALIDATION.md) for expected example counts.
