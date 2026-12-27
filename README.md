# RF–SVM manuscript: revised reproducible analysis

This package accompanies `Manuscript_RF_vs_SVM_Revised_2026-12-26.docx`. It preserves the tested full-model analysis and adds the completed fold-confined reduced-predictor experiment and model-linked Figure 7 importance. The point datasets and all verified full-model results are unchanged.

## Run the R analyses

Use R 4.3.3 with `randomForest` 4.7-1.1 and `e1071` 1.7-14 for the recorded results. In R, install the two packages if needed:

```r
install.packages(c("randomForest", "e1071"))
```

Extract the archive and open a terminal in `MPBB_RF_SVM_Revised`. The complete full-model run, including all four spatial geometries, is:

```bash
MPBB_RUN_SENSITIVITY=true Rscript Manuscript_Analysis.R
```

Then run the additional screening experiment:

```bash
Rscript Sensitivity.R
```

On Windows or in RStudio, set the working directory to this folder and use:

```r
Sys.setenv(MPBB_RUN_SENSITIVITY = "true")
source("Manuscript_Analysis.R")
source("Sensitivity.R")
```

`Manuscript_Analysis.R` writes to `outputs/`; `Sensitivity.R` writes to `screening_outputs/`. Existing outputs are included, so the screening script can also run directly against the saved full-model results. It loads only the reusable function definitions from the base script, not its analysis sections. It checks that every screened outer-test record matches the saved full-model year, ID, label, block and fold.

Keep the CSV row order unchanged. The partition is `sample(2, n, replace=TRUE, prob=c(0.7,0.3))` with seed 123, followed immediately by fixed-setting RF fitting in the same random-number sequence. It produces 722 training and 299 holdout records; it is not a fixed-size 70/30 split.

## Binary endpoint and datasets

`PresenceAb = 1` means infested and `PresenceAb = 0` means non-infested. The models use a factor response, not severity regression. Both Book files contain the same 1,021 locations and labels, with year-specific predictor values. Their seven full-model predictors are:

```r
features <- c("band4", "NBR", "B54", "TCG", "DEM", "AnomB54", "DiffB54")
```

`MPR_all2009.csv` contains 1,445 ArcGIS random points with extracted attributes, all from 2009. It is used only for descriptive topographic associations, not independent classifier validation. It contains 120 positive and 1,325 negative labels, and 928 exact-coordinate overlaps with Book2009.

## Current manuscript table and figure mapping

The base analysis retains some earlier CSV filenames and code comments for traceability. Those labels are not references to absent supplementary tables. Use the current mapping below; all cited tables and figures are embedded in the revised manuscript.

| Manuscript item | Reproducible output / source |
|---|---|
| Table 1 | Seven-feature list above and dissertation Table 4.3 |
| Table 2 | `archived_seed123_split_counts.csv`, `reference_sample_accounting.csv`, `reference_code_crosswalk.csv`, `mpr_book_coordinate_overlap.csv`; source interpretation described in manuscript |
| Tables 3–5; Figures 3–4 | `fixed_call_refit_metrics.csv`, `fixed_call_holdout_predictions.csv`, `corrected_original_holdout_metrics.csv`, `refit_*_confusion_matrix.csv` |
| Tables 6–7 | `spatial_performance_metrics.csv`, `spatial_block_bootstrap.csv`, `spatial_oof_predictions.csv` |
| Table 8 | `spatial_geometry_sensitivity.csv`; enable the full sensitivity flag |
| Table 9; Figures 1, 5–6 | Retained source maps and reported mapped totals; not regenerated from point data |
| Table 10 | `collinearity_strongest_active7_pairs.csv`, `correlation_*_active7_*.csv` |
| Tables 11–12; Figures 8–9 | `mpr_aspect_rates_with_exact_ci.csv`, `mpr_logistic_regression.csv`, residual diagnostics in `revised_analysis_summary.txt` |
| Table A1; Figure 10 | `spatial_fold_accounting.csv`, `spatial_oof_predictions.csv` |
| Table A2 | `mpr_predictor_scaling.csv` |
| Table A3 | `screening_outputs/screening_performance.csv`, `screening_paired_MCC_intervals.csv`, `fold_feature_selection.csv` |
| Table A4 | Narrative component-level source/reuse crosswalk in the manuscript; not a statistical output |
| Figure 7 | `screening_outputs/verified_binary_RF_importance.csv`, `verified_binary_RF_2005.rds`, `verified_binary_RF_2009.rds` |
| Figures 2, 11 | `archived_partition_locations.csv`; supplied reference locations, not an independent infestation surface |

Files in `archive/` are documentary code, including author-specific paths and regression blocks. They are not executed automatically and should not be used in place of the two current run commands.

## Completed full-model verification

The fixed-setting factor-response RF and SVM calls reproduce all four retained holdout confusion matrices:

| Year/model | TN | FP | FN | TP |
|---|---:|---:|---:|---:|
| 2005 RF | 251 | 4 | 7 | 37 |
| 2005 SVM | 248 | 7 | 6 | 38 |
| 2009 RF | 253 | 2 | 4 | 40 |
| 2009 SVM | 253 | 2 | 5 | 39 |

The paired holdout CSV contains 299 observations for each year, with both RF and SVM predictions. SVM-2009 Kappa is 0.904022 and MCC is 0.904787. The unsupported Kappa value of 0.97 is not used. These are reproducible fixed-setting fits; the complete preceding model-selection history and raster workflow are not reconstructed.

The primary nested spatial comparison uses matched five-fold outer tests, 5,000-unit blocks and 1,000-unit training buffers. Three inner buffered folds tune by mean MCC. RF uses 500 trees and mtry candidates 2, 4 and 7; radial SVM uses costs 0.25, 1, 4 and 16 and gamma candidates 1/14, 1/7 and 2/7. Source coordinate units are not assumed to be verified metres.

## Completed screened-feature experiment

The response-blind selection rule considers nonconstant features in the fixed order shown above. It retains a candidate only if its absolute Pearson correlation with every already retained feature is at most 0.7. Selection is repeated separately within every inner-training set and within each outer-training set. No outer-test predictor or label is used for selection or tuning.

RF mtry candidates 2, 4 and 7 are capped at the locally retained feature count for every fit. SVM uses the same cost grid and gamma multipliers 0.5, 1 and 2 divided by the locally retained feature count. The first maximum mean-MCC grid entry wins ties. This compares complete tuned workflows, not the isolated causal effect of a variable. The screen is a sensitivity rule, not a universally optimized subset.

The screened and full workflows evaluate the same 1,021 outer-test locations in each year. There are 9,999 paired block-bootstrap resamples per year and algorithm for screened-minus-full MCC. Whole outer grid blocks are resampled. These intervals condition on the fixed out-of-fold predictions and do not refit models.

| Year/model | Full MCC | Screened MCC | Screened − full | Conditional 95% interval |
|---|---:|---:|---:|---|
| 2005 RF | 0.815186 | 0.775665 | −0.039520 | −0.085692 to −0.009470 |
| 2005 SVM | 0.763645 | 0.805720 | 0.042076 | −0.048420 to 0.123446 |
| 2009 RF | 0.874105 | 0.849973 | −0.024132 | −0.060827 to 0.003961 |
| 2009 SVM | 0.898919 | 0.879044 | −0.019875 | −0.052247 to 0.024465 |

Every 2005 outer-training set retains Band 4, NBR, DEM and AnomB54. In 2009, DiffB54 is also retained in folds 1, 3 and 4. Inner-training sets independently retain four or five features. Detailed membership, tuning grids and fold accounting are supplied.

Screening did not consistently improve performance. Only the 2005 RF change interval excludes zero. The numerical 2005 RF–SVM ranking reverses after screening; no screened RF-minus-SVM significance claim is made.

## Verified Figure 7 and Figure 10

`Sensitivity.R` refits the fixed-setting seven-predictor RF models in the verified seed sequence, checks their holdout counts, and exports raw and normalized mean decrease in Gini. The plotted B5/B4/NBR percentages are 45.1/34.3 in 2005 and 46.3/39.1 in 2009. These percentages are normalized split importance, not explained variance, ecological effects or conditional importance.

`figures/` includes the two replacement PNG files and their importance data. The optional `make_figures.py` renders those figures using Python with pandas and matplotlib. It does not generate or replace the study-site or classification maps. Figure 10 uses the actual outer-fold memberships with a discrete five-fold legend.

## Source records still required for stronger claims

The dissertation supports iterative baseline construction, representative ROI interpretation, mixed field/survey/image context and B2/TCG/TCB map filtering. It does not supply a point-level disturbance-agent/source/date crosswalk, a frozen preprocessing record, confirmed point-CRS and DEM metadata, a common final raster mask/domain, or the layer supplying MPR labels. A predictor-date audit, duration/threshold sensitivity and independent disagreement-site validation were not performed. These are disclosed in the manuscript and reviewer responses.

The two R scripts start from already extracted point data. They do not reproduce GEE/LandTrendr processing, landscape raster maps, area-adjusted infestation estimates or independent disturbance-agent labels. The retained study-site and classification map bytes are unchanged in the revised Word file. Topographic intervals are nominal rather than spatially corrected. One deterministic outer-fold allocation is used for each tested geometry.

Retain input checksums, output files and both R session records when sharing this analysis. Numerical differences under other software versions should be investigated rather than replaced by expected values.
