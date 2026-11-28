# Developer guide

The code follows the analysis stages. `io` reads named AIRR fields and handles source exports. `bdive` implements the starter consensus grouping and refinement. `grouping` runs the clone and clonotype policies. `tree` supplies distance and representative utilities and `tree_output` writes the configured trees. `audit` summarizes decisions for readers and `pipeline` publishes the output directory after all files are ready.

Configuration is loaded from one TOML into validated dataclasses. Preset settings belong under `[clonotype.l1]` through `[clonotype.l5]`. Previous TOML files can still use `clonotype.similarity_threshold` and `clonotype.similarity_metric` as overrides. `tree.root_method` is accepted as an override for `root.method`. The default policies and the output schema changed in 1.2.0.

The input pass holds normalized annotations only for rows eligible for clones, plus a compact row record for each source row. When enabled, abundance counting streams a first pass. Source columns are read again for the clone and unassigned exports. The number of simultaneous clone file handles is bounded. Input SHA-256 is checked across the passes. Clone and clonotype summary counts are aggregated before tables are written.

Keep the log and schema in sync when introducing an exclusion reason. `tests/test_definitions.py` exercises the biological comparisons and the fixed-clone starter fixture. `tests/test_pipeline.py` checks input coverage, source data conservation, filtering stages, archive ingestion, root selection and end-to-end execution. Commands used for validation are in [the validation record](VALIDATION.md). Commits follow the short Conventional Commit subjects used by the V1 history.
