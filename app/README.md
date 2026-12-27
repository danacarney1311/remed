# ReMed scientific investigation platform

Use the app to ask whether a model can predict measured antibacterial activity for compounds whose molecular frameworks were held out of training. This is a local, read-only viewer for saved ReMed experiments. It never fits a model or predicts activity for a new structure.

## Run on this Windows laptop

From the ReMed project root, run `python app/main.py` or use **Run Python File** on `app/main.py` in VS Code. This starts Streamlit with the app's local Windows environment and configuration.

To start Streamlit explicitly from the project root, run

```powershell
Set-Location .\app
.\.venv\Scripts\python.exe -B -m streamlit run main.py --server.port 8501
```

Open [the exhibition app](http://127.0.0.1:8501) in a browser. Keep the terminal open. Stop with Ctrl+C. If the app is already running, just open the link. If another service occupies 8501, use 8503 in the explicit command and browser address. The learning app uses 8502. The app binds to the local computer and needs no internet once installed. File watching is disabled. Restart after changing source files or data.

## Suggested exhibition walkthrough

1. **Evaluation Lab** — compare the random and scaffold tests with Binary and MAE selected. Change to R² to see which assays have weak performance. Select a repeat and fold below the chart to see training and test sizes and the training-mean comparator.
2. **Molecular Representation Lab** — compare feature counts and actual errors. Select G4 to show that distinct vectors can still lead to identical predictions. Expand the structure drawings.
3. **Prediction Explorer** — search for an ID within an assay. Change repeat to see new training memberships for a held-out compound. Scroll down for two deliberately selected exceptions from the earlier NTUH4722 experiment.
4. **Biological Variability** — choose a compound and an isolate pair. A ratio above one means the first isolate had a higher measured MIC. Expand the table to see every paired observation.

## Rebuild on another computer

Keep the app folder beside the research directories listed below. Virtual environments are machine-specific. Copy the source and hidden .streamlit folder, excluding .venv. In a clean copy of app/ with Python 3.12 installed, run

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B -m streamlit run main.py --server.port 8501
```

The existing local app environment is separate from the research environment. The tested versions are recorded in requirements.txt. To run the automated interaction and consistency checks from app/, use `.\.venv\Scripts\python.exe -B test_app.py`. Streamlit may print a cache warning outside a browser session.

## Data and interpretation

All paths below start at the ReMed project root. Session caches are in memory. All displays use the saved data, with calculations and RDKit depictions produced locally.

- **Evaluation** reads representation_experiment/representation_summary.csv, repeat_results.csv and fold_results.csv. The top comparison averages ten out-of-fold repeat scores within each assay and weights each assay equally. Each repeat tests each compound once. Random evaluation groups identical original binary vectors. The scaffold arm also keeps entire Bemis–Murcko frameworks together. The paired designs have matched test sizes. The mean baseline uses only training log MIC. SD reflects repeated partition and forest variability. Repeats share observations.
- **Representation** reads representation_experiment/fingerprint_comparison.csv, representation_summary.csv, collision_analysis.csv and collision_groups.csv. The full panel has 308 unique structures in 315 assay–compound observations. Scope affects both plots. G1–G4 refer to original binary-vector identity within assays. A collision counts equality of the complete fingerprint, not just a shared bit.
- **Prediction** reads representation_experiment/prediction_results.csv, feature_manifest.csv and fold_memberships.csv. The 31,500 prediction records include the training mean. The explorer presents the four forest representations. RDKit draws canonical_smiles from expansion_audit/structure_checks.csv by molecule_chembl_id. MIC is in µg/mL. Predicted MIC is the back-transformed forest estimate. Absolute error uses log₁₀ MIC. Tanimoto equals intersection divided by union of the on-bits. It is calculated for the selected test ID against all other folds of the same assay, design and repeat using data/mrsa_fingerprints.npz. The original binary representation is kept as a common similarity reference. All nearest ties are listed. The separate examples use the original RF absolute errors and recorded similarities in final_analysis/predictions.csv, filtered by design. Seeds there are not interchangeable with panel repeats.
- **Biology** checks data/three_strain_mic_comparison.csv against modelling/three_strain_compound_analysis.csv. It reads data/strain_statistical_results.csv for two-sided paired Wilcoxon results. Fold range is maximum divided by minimum MIC. Twofold counts use either direction. Reported p-values are unadjusted. The ATCC 43300 measurements from the 2025 study also occur in the five-assay panel.

This study evaluates chemical generalisation within individual assays. It does not demonstrate clinical efficacy or establish reliable transfer to a different study. Protocols, chemical series and sample sizes vary. Apparent errors can reflect experimental variation as well as model limitations.
