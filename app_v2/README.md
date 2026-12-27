# ReMed 2.0 · Learning lab

Eight chapters for a self-guided exhibition visit. Start by revealing a saved prediction error. Follow the Next buttons or use the chapter strip. A browser refresh resets the session for the next visitor. Press F11 in Chrome for exhibition mode.

## Run on this Windows laptop

From the project root in PowerShell, use the installed Python environment without installing or updating anything in it.

```powershell
Set-Location .\app_v2
..\app\.venv\Scripts\python.exe -B -m streamlit run main.py --server.port 8502
```

Open http://127.0.0.1:8502 in a browser. Stop this process with Ctrl+C in its terminal. The original viewer can continue on 8501. Start inside app_v2 so Streamlit reads the local theme and loopback configuration. Code watching is off. Restart after changes.

For a separate environment, from app_v2 with Python 3.12 and internet access for installation only, run

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B -m streamlit run main.py --server.port 8502
```

Keep the research directories alongside app_v2. Make the CSV files available offline before the exhibition. The app reads local data only. It has its own code, styling and configuration and imports no modules from the original viewer.

## Evidence map

Paths are relative to the project root. Panel files below use the prefix `representation_experiment/`. The panel joins on `assay_chembl_id` and `molecule_chembl_id`. Each experimental observation has an `activity_id`. For drawings only, one structure per molecule suffices. Repeat and fold numbers apply within an assay and design.

| Chapter | Files and fields |
| --- | --- |
| Start and Errors | `final_analysis/predictions.csv` uses method, seed, molecule_chembl_id, observed_MIC, RF_MIC, RF_abs_error, nearest_ID and similarity. Selected extremes follow `final_analysis/report.md`. These 50 holdouts per design belong to the separate NTUH4722 study. |
| Molecules | `expansion_audit/structure_checks.csv` supplies status, canonical_smiles and scaffold. Panel `feature_manifest.csv` supplies the four representation_digest columns, with representation replaced by binary, binary_chiral, count or count_chiral. RDKit reproduces radius-2, 2,048-position Morgan vectors and checks each digest. The map uses three shades for 1, 2 and 3 or more occurrences. Hover for exact counts. |
| Teach AI | Panel `prediction_results.csv` supplies design, repeat, fold, representation, log_MIC, standard_value, pred_MIC and abs_error. The interactive rule groups real training examples by occupied binary positions and exponentiates each branch's mean log MIC. Only the revealed forest estimate is a saved model result. |
| Experiment | Panel `fold_memberships.csv` supplies design, repeat, fold, scaffold and binary_group. All other folds in the same repeat form the training set. Panel `repeat_results.csv` and `representation_summary.csv` supply MAE, RMSE, R2 and their repeat summaries including sample SD. Assay labels and methods follow the panel report. |
| Fingerprints | Panel `source_check.csv` covers the 16 collision IDs only. Uses collision, standard_relation, standard_units and standard_value. Panel `fingerprint_comparison.csv` supplies scope, representation, unique_vectors, collision_groups and affected_IDs. Panel predictions and summaries use the same fields as above. |
| Biology | `data/three_strain_mic_comparison.csv` supplies ATCC_33591, ATCC_43300 and Bio_090770. `modelling/three_strain_compound_analysis.csv` confirms all values and MIC_Fold_Range. `data/strain_statistical_results.csv` supplies strain_1, strain_2, median_fold_ratio and twofold_or_more. |
| Findings | The same sources. Average panel MAE gives equal weight to each assay. The isolate study shares ATCC 43300 (2025) with the panel. |

Measurements use µg/mL. On the log₁₀ scale, MAE averages absolute errors, RMSE takes the square root of mean squared error and R² subtracts the ratio of residual to total sums of squares from one. Scores combine test predictions across folds before averaging repeats. A different training mean applies in each fold. Similarity uses intersection divided by union of occupied binary positions. Fold range uses maximum divided by minimum MIC. No model is fitted. The comparisons are descriptive and within existing datasets.

## Check the exhibition build

From app_v2 using the installed environment, run

```powershell
..\app\.venv\Scripts\python.exe -B verify.py
..\app\.venv\Scripts\python.exe -B test_app.py
```

The first checks numeric evidence, memberships and fingerprints. The second exercises all chapters, questions and interactive control types using representative selections. Streamlit can print bare-mode warnings during these checks. Neither test writes experimental outputs.
