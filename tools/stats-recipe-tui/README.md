# Batch recipe builder (tabiew-based Rust TUI)

A menu-driven terminal recipe builder embedding [tabiew](https://github.com/shshemi/tabiew)'s navigable table alongside batch-specific menus. Run it on the machine holding the batch (including over SSH); no browser, XQuartz or HTTP server is needed. Rust 1.95+, the pinned mzML metadata helper and the R environment are installed using the [toolbox quickstart](../../README.md#install-once-ubuntu-or-macos).

From the root of **your own toolbox checkout**:

```bash
BATCH="/path/to/group-repo/docs/mapp_project_XXXXX/mapp_batch_XXXXX"
cargo run --locked --manifest-path tools/stats-recipe-tui/Cargo.toml -- --batch "$BATCH"
```
This command builds a **study recipe**. The first build compiles tabiew's data engine; subsequent launches reuse the binary. Quantification is read **only through its header** and metadata appears in the interactive table. Use Inputs, Metadata, Alignment, Groups, Settings, and Review to inspect every metadata row, verify any filename correction against acquisition records (`VERIFY`), choose an optional **ordination display label** and configure shared preprocessing and PCA/PCoA. On **Groups**, add a study filter field, then toggle its included values. One selected value handles extraction phase `I1`; multiple selected values handle `Greenpatch` and `Yellowpatch`. Values within a field combine with OR, different fields with AND. QC and blanks remain available for preprocessing and can be included in PCA/PCoA separately under Settings; comparisons are restricted to the study's selected biological samples.

For a new study, the default metadata is `<batch>/metadata/treated/<batch-name>_metadata.tsv` (for example, `mapp_batch_00196_metadata.tsv`), regardless of other TSVs in that folder. The builder stops if that file is absent rather than silently choosing another. When it exists, you can explicitly select a different treated TSV on **Inputs**; check the displayed path before saving. Comparisons inherit the metadata sealed by their study.

The default quantification is the first CSV in `results/mzmine` whose header contains `row ID` and at least one `<filename> Peak height` or `<filename> Peak area` column. If a batch also contains a newer MZmine `_full_feature_table.csv` (with `id` and `datafile:<filename>:height` columns), the builder skips it and selects a compatible quantification export such as `_iimn_gnps_quant.csv`. Confirm the selected CSV under **Inputs**. The full feature table is not accepted by the current Biostats reader; when no compatible CSV exists, export one from MZmine rather than renaming columns.

A study requires a horizontal agreement table matching `results/tmp/*_met_annot_unified_horizontal.tsv`. If it is missing, launch met annot unifier for the batch and reopen the builder. When several tables match, confirm the selected file on **Settings**. A comparison inherits the exact table sealed by its study. If the study did not include one, generate the table and run a new study before creating comparisons.

After running the study's printed `validate`, `plan`, `run` commands from `biostats/`, copy the **full** study `run_hash` shown by `plan`. From the toolbox root, open its comparison builder:

```bash
cargo run --locked --manifest-path tools/stats-recipe-tui/Cargo.toml -- --batch "$BATCH" --study "<full-study-run_hash>"
```

This inherits the sealed study's exact inputs and corrected metadata. On Groups, choose a biological grouping column, optional second column, included groups, target labels and contrasts; on Settings choose omnibus, differential and/or PLS-DA. Review independent biological units with the study owner; confirm `INDEPENDENT` or choose descriptive-only when appropriate. PLS-DA requires at least four samples per target and folds no greater than the smallest target group. Save the comparison and run **its** three printed commands. Repeat for additional comparisons: each has its own seal and volcano/inferential outputs but reuses the study preprocessing and ordination.

**Keys:** `Tab`/`Shift+Tab` move focus between Pages, Decisions, and tabiew table; `↑`/`↓` select a page or action and `Enter`/`Space` activate it. In the table, use tabiew's arrows/`hjkl` and page keys. `Esc` closes a chooser; `q` asks before discarding changed decisions. Review shows the configuration hash, any design errors and exact commands. The TUI never runs the statistics.

The **study** Settings page offers PCA and PCoA independent **include QC** and **include blanks** switches, initially off. Selected injections participate in that shared ordination fit and appear separately from biological samples; they never enter inferential comparisons. Altering these switches or preprocessing requires a new study and new comparison recipes referencing its new hash.

`--dry-run` disables saving while retaining the interactive review and command preview. Otherwise the builder saves `<batch>/recipes/<slug>-<first-12-of-configuration-SHA-256>/` with `dataset.yaml`, `recipe.yaml` and, where required, a corrected metadata copy. The configuration fingerprint is **not** the Biostats run hash or a checksum of raw intensities. An identical configuration reuses its existing hashed directory without writing; mismatching contents are rejected. Original metadata and existing recipes are never overwritten. The R runner validates the parent study's sealed output, input, code and environment hashes before reusing it; inspect `validate` and `plan` before `run`. Each successful `run` republishes the dashboard and README under `<batch>/results/stats/`.

Generated `.yaml` files use indented JSON syntax (valid YAML), preserving categorical values such as `yes` and `no` as strings for R. Existing older recipes are not rewritten automatically.
