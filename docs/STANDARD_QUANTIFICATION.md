# Standard quantification in relative mixture levels

Use this workflow to compare **one compound across extracts** using its own external standard series. An estimate of 5 means that the sample peak area corresponds to nominal mixture level 5 on that compound’s fitted curve. It gives neither a concentration in the extract nor a mass per gram of material. Comparing the values between compounds requires known analyte concentrations. Extraction yield and matrix-dependent ion suppression can also change the sample response.

## Prepare Filip’s batch

Run from the toolbox checkout on the batch server. The Python reader and dashboard dependencies are listed below. The batch recipe directory in the researcher repository holds the inputs, accepted assignments and saved chromatogram review. Keep these files with the batch when sharing or copying it. The report contains filenames and sample identifiers, so check access permissions before sharing.

```bash
TOOLBOX="$HOME/git_repos/mapp-metabolomics-unit/biostat_toolbox"
BATCH="$HOME/git_repos/mapp-metabolomics-unit/gjose-stefkov-group/docs/mapp_project_00088/mapp_batch_00293"
RAW="/media/nvme8tb/msdata/mapp_project_00088/mapp_batch_00293"
WORK="$BATCH/recipes/standards"
cd "$TOOLBOX"
```

For a new batch workspace, prepare the nominal levels. For an existing reviewed workspace, skip straight to the editor.

```bash
python3 scripts/standard_quantification.py propose --batch "$BATCH" \
  --metadata "$BATCH/metadata/treated/mapp_batch_00293_metadata.tsv" \
  --sample-id-column original_sample_id \
  --audit "$BATCH/metadata/treated/standards_wikidata_audit.tsv" \
  --quant "$BATCH/results/mzmine/mapp_batch_00293_iimn_gnps_quant.csv" --work "$WORK"
```

Inspect `$WORK/levels.tsv` before continuing. `FL_0-1` proposes mixture `FL1` at 0.1 and `PA_200` proposes `PA1` at 200. Both have eight nominal levels. A mixture link from a filename is a proposal. Edit missing or incorrect entries before extracting chromatograms. Multiple filenames may share a level. The proposal refuses to overwrite an existing workspace.

The standards audit must give `mix`, `wikidata_qid`, `wikidata_revision`, `wikidata_label` and `wikidata_formula`. The optional `reported_m_minus_h_mz` preserves the source table’s negative-ion value. The entity revision in the audit fixes the source of the name and [molecular formula](https://www.wikidata.org/wiki/Property:P274) for an offline run. The batch’s `metadata/original/standards.tsv` and `NOTES.md` document the mixture preparation list and identity audit. For another batch, supply its own audited snapshot, metadata, aligned MZmine peak-area table and polarity.

To display the standard’s reference structure, save the SMILES statements from the same Wikidata revisions and pass the snapshot to `propose` with `--structures`. The snapshot distinguishes isomeric SMILES (`P2017`) from canonical SMILES (`P233`). The browser requests the drawing from the [Natural Products depiction API](https://api.naturalproducts.net/) when enabled. The external request contains the SMILES string and reveals the browser’s network address. Feature assignments and peak areas stay local.

```bash
python3 scripts/standards_structures.py \
  --audit "$BATCH/metadata/treated/standards_wikidata_audit.tsv" \
  --output "$BATCH/metadata/treated/standards_wikidata_structures.json"
```

Use `propose --separate-report` with a distinct `--work` directory to keep an independent set of decisions. Publish the primary batch dashboard once to supply `plotly.min.js`. The named review installs its viewer and fitted report under `results/stats/reviews/<workspace-name>/`. Each editor reads and writes its own assignment sheet.

## Review ion identity before fitting

```bash
python3 scripts/standard_quantification.py review --work "$WORK" \
  --mzml-dir "$RAW" --polarity positive --ppm 5 --rt-window 0.3
(cd "$TOOLBOX/biostats" && rig run -r 4.6.1 -f ../scripts/publish_stats_dashboard.R -- --batch "$BATCH")
```

### Open the assignment editor

```bash
python3 scripts/standard_quantification.py serve --work "$WORK" --port 8094
```

Open the private URL printed by `serve`. In VS Code Remote SSH, forward the review port in the Ports panel if needed and keep its visibility private. A static copy served by VS Code Live Server or GitHub Pages displays the report read-only. The editor writes decisions to the researcher repository on the server. It never requires a browser download or a local copy of the recipe.

Positive-mode review searches `[M+H]+`, `[M+Na]+`, `[M+K]+` and `[M+NH4]+`. Negative-mode review searches `[M-H]-`, `[M+Cl]-` and `[M+HCOO]-`. Limit the search by repeating `--adduct`, for example `--adduct '[M+H]+' --adduct '[M+Na]+'`. Inspect each feature’s mass error, retention time, standard responses and chromatograms. The two-sided mass tolerance is in ppm around each ion’s theoretical mass. The retention-time half-window is in minutes. Select **one feature and its ion per standard**. Calibration and sample estimates use only that feature’s raw MZmine peak areas.

**Suggested quantifier** ranks the inspected compound’s candidate peaks using saved, untransformed MZmine areas. It requires positive detections at three distinct nominal levels, Spearman rank correlation of at least 0.70 against ascending mixture level, and some positive signal in the candidate’s standard chromatograms. Repeated detections at one level contribute their median positive area. The table reports coverage and the number of decreases in area as the level increases. Rank order uses correlation first, detection coverage second and distinct coeluting adducts third. Each supporting ion must independently meet the response criteria and share at least three detected levels with the candidate. Its aligned retention time must fall within the displayed tolerance, initially ±0.05 min. Adjusting the tolerance updates `rt_tolerance_min` in the page URL. Tied leaders and ambiguous same-mixture identities are presented for inspection. Choosing **Inspect feature** leaves the accepted quantifier and evidence unchanged.

In the editor, choose a reviewed `feature_id` for the compound and enter the evidence. Save the assignments before fitting. Check the integrated feature for interference, blank contribution and saturation. Give reference retention time or diagnostic fragmentation evidence when isomers share a formula. Kaempferol and luteolin occur in the same mixture and have the same target mass. A rising response in this shared dilution series cannot distinguish them. Leave the assignment empty when evidence is insufficient. A feature may belong to only one QID. An evidence note can also record why a compound was withheld.

Selecting **Accepted feature** fills editable evidence for that ion. **Fill evidence for selected feature** also works for an existing assignment. The note includes the dilution trend, coverage, reversals, coelution tolerance and supporting peaks. Candidates tied on dilution trend, coverage and adduct support are ordered by median raw peak area across levels detected in all tied candidates. Each level contributes one median positive response regardless of replicate count. Fewer than three common levels or identical median areas leave a tie. Notes name the tied ions even when their intensities differ. Intensity can guide quantifier selection. Same-mixture isomers still need independent identity evidence. Review the draft before choosing **Save assignments**.

## Fit and inspect

Choose `min_level` and `max_level` for each QID, or leave both empty to request all observed levels. Choose `none`, `1/x` or `1/x2` weighting based on the analytical method and residuals. Fit from the editor after saving. To reproduce the fit from the command line using those same saved assignments, run the command below.

```bash
cd "$TOOLBOX"
python3 scripts/standard_quantification.py fit --work "$WORK"
```

Reload the same page. Check the observed calibration points, fitted interval, residuals and back-calculated level error together. Inspect blank and QC peak areas alongside the sample estimates and range flags. An out-of-range response has no numerical sample estimate. The fitted interval is an observed calibration range. At each nominal level, the **Within-level precision** table summarizes repeated injections of the standard mixture. Its peak-area columns use all detections, including those outside the fitted range, and its back-calculated level and bias columns use only injections included in the fit. Nondetections are excluded from the statistics rather than counted as zero. With only two or three replicates, the coefficient of variation is itself imprecise. It stays empty when the mean is zero or negative, which happens to back-calculated levels below the fitted intercept. These injections describe the instrument response to the standard solutions. Limits of detection or quantification, accuracy and precision in the plant extract matrix, recovery and matrix effects require independent experimental evidence.

The current batch report is `results/stats/standards/report.json`. The versionable recipe is `recipes/standards/`. Keep `inputs.json`, `assignments.tsv`, `levels.tsv`, `review.json` and `review_sha256.json` with the researcher repository. The input paths resolve relative to the batch and the batch path resolves relative to the recipe. Fitting a copied batch uses the saved review and checksummed tabular inputs, without reading the original `mzML` files. A new chromatogram extraction also requires the source `mzML` files with the recorded checksums.

### Suggest a calibration range

After assigning features, preview the suggested settings. Use `--write` to save the suggested weighting and bounds for compounds with a passing range. Run `fit` to publish the results and inspect them in the dashboard.

```bash
python3 scripts/standard_quantification.py suggest-ranges --work "$WORK"
python3 scripts/standard_quantification.py suggest-ranges --work "$WORK" --write
python3 scripts/standard_quantification.py fit --work "$WORK"
```

The search applies ICH M10 bias and replicate criteria to every consecutive run of at least three nonzero nominal levels using `none`, `1/x` and `1/x2` weighting. An included standard passes if its absolute back-calculated bias is at most 20% at the lowest included level or 15% at any higher level. At least 75% of included standards overall must pass. At least half of the included standards at each level must also pass.

The suggestion retains the most included levels. Ties go to the smallest total absolute bias across included standards, then to the earlier weighting in the order listed above, then to the lower minimum level. The suggested bounds are the lowest and highest levels the fit includes, so a level without any detection never becomes a bound. The six-level flag shows whether the fit includes at least six levels. The range is chosen using the same standards it is judged on, so treat it as a starting point for review.

## Share compound trends

From the toolbox root, run `python3 scripts/standard_quantification.py trends --work "$WORK"` after fitting the saved assignment sheet. The command reads the fit and the checksummed metadata. It builds `results/stats/compound-trends/` inside the batch. Serve that directory with any static web server, or publish it with the batch documentation on GitHub Pages. Keep the directory together. The viewer uses local chemical structure drawings generated from the revision-pinned Wikidata SMILES.

Each compound has a bar plot for individual samples or a selected metadata field. Calibrated bars summarize in-range estimates in nominal mixture-level units. Raw peak area is a separate view for inspecting signals outside the fitted range. A sample with multiple injections contributes one median to its group. Each plot offers two CSV downloads, one for the displayed bars and one for the underlying measurements and inclusion flags. Rebuild the dashboard after changing the saved fit.

Use **Compare compounds** for a shared bar scale within each metadata group. Checkboxes control both the displayed compounds and the two comparison downloads. The sample counts can differ between compounds because each fit has its own valid range. A nominal level is relative to the individual standard's calibration. Ratios of these levels are concentration ratios only when the stock concentrations and their units justify that conversion. Wikidata revision links are listed under **Dataset provenance**.

## Reproduce the checks

For a separate Python environment, install the pinned chromatogram dependencies from the toolbox root with Python 3.12.

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r scripts/requirements-standards.txt
```

The dashboard publisher uses the toolbox’s `biostats/renv.lock` with R 4.6.1. The Python runtime, package versions, source checksums and input checksums are recorded with the report. Run the offline scientific and workflow tests from the toolbox root.

```bash
python3 -m unittest discover -s tests -p 'test_standard*.py'
```
