# ClonoDefs

ClonoDefs assigns B-cell receptor rearrangements to clones and then applies one of five clonotype definitions within each clone. Its defaults follow the B-DIVE starter workflow. Every source row is exported, including rows that stop at an input filter or lack the annotations for a selected preset.

## Run an analysis

Python 3.11 or newer is required.

```bash
python -m pip install -e '.[test]'
clonodefs validate config/analysis.toml
clonodefs run config/analysis.toml --output results/example
```

Open [config/analysis.toml](config/analysis.toml) to change the input path or choose a definition. Paths to input files are relative to the TOML file. The output directory is relative to the command's working directory and must be new.

```toml
[input]
path = "../data/example_airr.tsv"
minimum_exact_nt_count = 4

[clonotype]
definition = "L3"
```

The sample configuration runs L3 on the bundled 1,000-row IMGT example. Each row counts as one observation by default. The starter requires four observations of an exact nucleotide sequence. Set `minimum_exact_nt_count = 1` to turn off that filter. Set `partition_column` to a donor or repertoire column when the input contains groups that should be analyzed independently.

The input can be an AIRR TSV, gzip-compressed table, ZIP or tar archive with an AIRR table, or the joined Karagiannis-style CSV with `imgt_airr_` columns. The reader uses the IMGT analysis columns to identify HighV-QUEST exports. Use `input.source = "imgt"` or `"airr"` if the producer is known and the automatic detection is unsuitable.

## Choose a definition

| Definition | Grouping rule | Settings |
| --- | --- | --- |
| L1 Strict | Identical full V(D)J nucleotides | Nucleotide source and coverage evidence |
| L2 IMGT-style | Same V, D and J alleles, valid junction anchors and frame, and identical CDR3 AA | Allele ambiguity, D requirement, anchors, frame and representative |
| L3 B-DIVE | Same V/J families and identical CDR3 AA within the clone | V/J family, gene, allele or CDR3-only comparison |
| L4 Similarity | Same V gene and similar CDR3 AA | Threshold and Levenshtein, Hamming, or global alignment identity |
| L5 Length-controlled | Same V gene and CDR3 length with positional AA identity | Threshold |

The `[clone]` section controls the initial clone grouping and refinement. The `[clonotype.l1]` through `[clonotype.l5]` sections control the five presets independently. For example, an L4 threshold of 85% is set with `similarity_threshold = 0.85` in `[clonotype.l4]`. An empty count column uses rows as observations. A named count column must contain positive integers.

Tree roots have their own `[root]` section. The default selects an annotated germline reference and runs MUSCLE with Hamming distance on the multiple alignment. Set the executable and major version in `[tree]` or choose the built-in pairwise alignment and Levenshtein distance. MUSCLE is optional for clone and clonotype analysis. If tree inputs or the executable are unavailable, the report records what happened and the clone and clonotype tables remain available.

## Read the results

Start with **`run_report.md`**. It shows the row counts at every stage, explains why rows stopped, and gives the outcome of each selected tree. See the [output guide](docs/OUTPUTS.md) for file schemas and the [scientific rules](docs/SCIENCE.md) for the comparison with the starter. `clonodefs validate` reports input and preset eligibility without creating an output directory.

- `assignments.tsv` gives the initial clone, final clone, clonotype, and stopping reason for every input row.
- `clones/C….tsv` contains the original rows for each clone, including rows without a clonotype.
- `unassigned.tsv` contains original rows with no clone assignment.
- `excluded.tsv` gives the first stopping stage and reason for each excluded row.
- `tree_status.tsv` gives the tree outcome for each clonotype.

Run `python -m pytest -q` for the test suite. See the [validation record](docs/VALIDATION.md) and [developer guide](docs/DEVELOPMENT.md) for the scope and methods.
