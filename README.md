# ClonoDefs

ClonoDefs groups annotated B-cell receptor rearrangements into clones and clonotypes. It reads AIRR rearrangement tables, including IMGT/HighV-QUEST exports. A **clone** groups rearrangements by their V and J calls and CDR3 amino acid similarity. A **clonotype** is a group within a clone formed by one of five definitions. The results account for every input row, including rows that receive no assignment.

See the project background and validation summary in the [ClonoDefs portfolio write-up](https://smhamidi.com/projects/clonodefs).

## Run the included example

Open the project folder in your terminal. Use the command for your operating system to run the bundled 1,000-row example.

### macOS and Linux

```bash
sh ./run-clonodefs.sh run config/analysis.toml --output results/example
```

### Windows PowerShell

```powershell
.\run-clonodefs.cmd run config/analysis.toml --output results/example
```

The first run needs an internet connection. The launcher installs Python, the Python packages, and MUSCLE 5.3 for the default tree settings. It keeps them in the project's `.clonodefs/` folder and reuses them for later runs. Setup needs write access to that folder and requires no administrator permissions or system `PATH` changes.

The launchers support macOS 13 or newer on Intel or Apple Silicon, glibc-based Linux distributions such as Ubuntu and Debian on x86-64 or ARM64, and Windows 10 or 11 on 64-bit Intel/AMD. First-time Linux setup uses `curl` or `wget`. Windows setup uses the operating system's `curl.exe`, `tar.exe`, and Windows PowerShell. Use a new `--output` path for each run. [Environment tool requirements](https://docs.astral.sh/uv/reference/policies/platforms/)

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

Tree generation is enabled in the example configuration. MUSCLE aligns the representative nucleotide sequences in a clone before ClonoDefs builds the tree. The launcher installs MUSCLE automatically when you run an analysis with the default tree settings.

You can install the local tools before running an analysis.

| Operating system | Setup command |
| --- | --- |
| macOS | `sh ./run-clonodefs.sh setup` |
| Linux | `sh ./run-clonodefs.sh setup` |
| Windows | `.\run-clonodefs.cmd setup` |

The launcher verifies the download checksums and keeps the required runtime files with MUSCLE. Linux x86-64 and Windows use the MUSCLE release builds. macOS and Linux ARM64 use Bioconda builds. [MUSCLE 5.3 release](https://github.com/rcedgar/muscle/releases/tag/v5.3) · [Bioconda MUSCLE package](https://bioconda.github.io/recipes/muscle/README.html)

For a MUSCLE installation you already use, set `tree.muscle_executable` to its absolute path and `tree.muscle_version` to the matching major version. You can also select the built-in pairwise method or disable trees. The run report explains any tree skipped during analysis. [Tree settings](docs/CONFIGURATION.md#root-and-tree) · [Tree methods](docs/SCIENCE.md#sequence-distance-trees)

### Check input eligibility

Use `validate config/analysis.toml` in place of `run config/analysis.toml --output ...` in the launcher command. It checks the input and settings and reports how many rows are eligible for the selected definition.

## Read your results

Open `results/example/run_report.md` for the analysis settings, row counts at each stage, reasons for exclusions, and tree outcomes. Use `assignments.tsv` to look up any input row. The `clones/` tables and `unassigned.tsv` together contain every input row, with its source fields. See the [output guide](docs/OUTPUTS.md) for the files and fields and [verify your installation](docs/VALIDATION.md) for expected example counts.
