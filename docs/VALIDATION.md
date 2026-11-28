# Verify your installation

To run the automated tests, use Python 3.11 or newer in a virtual environment and run these commands from the repository root.

```bash
python -m pip install -e '.[test]'
python -m pytest -q
```

The included tests cover the five preset rules, clone grouping and refinement, input formats, nucleotide coordinates, weighted counts, row conservation, and sequence distance trees.

## Run the bundled example

Use the launcher for your operating system with `run config/analysis.toml --output results/example-check`. [Launch commands](../README.md#run-the-included-example)

The bundled configuration selects L3 and requires four observations per exact nucleotide sequence. The report should show 1,000 input rows, with 301 assigned to one clone and two clonotypes. The remaining 699 fall below the abundance minimum and are exported in `unassigned.tsv`. Together, the clone export and `unassigned.tsv` contain all 1,000 rows. The launcher installs MUSCLE for this run, which should write one tree and its multiple sequence alignment in `trees/`.

## Check all five presets

Save this TOML as `config/check.toml` for a run that uses all 1,000 example rows and skips trees.

```toml
[input]
path = "../data/example_airr.tsv"
minimum_exact_nt_count = 1

[clonotype]
definition = "L1"

[tree]
enabled = false
```

Use the launcher with `run config/check.toml --output results/check-l1`. Repeat for L2 through L5 by setting `definition` and choosing a new output path each time. The expected counts below use the default settings for each definition.

| Preset | Rows in clones | Rows in clonotypes | Clones | Clonotypes |
| --- | ---: | ---: | ---: | ---: |
| L1 | 1,000 | 1,000 | 9 | 687 |
| L2 | 1,000 | 56 | 9 | 17 |
| L3 | 1,000 | 1,000 | 9 | 90 |
| L4 | 1,000 | 1,000 | 9 | 25 |
| L5 | 1,000 | 1,000 | 9 | 25 |

In the L2 results, the other 944 rows should have `clone_only` status. Open `run_report.md` for the reason counts and `excluded.tsv` for each row's reason. [Output guide](OUTPUTS.md)
