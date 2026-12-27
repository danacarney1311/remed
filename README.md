# ReMed | Investigating the reliability of AI-driven drug repurposing

**When can we trust an AI prediction for an unfamiliar molecule?** ReMed compares saved predictions of antibacterial activity with laboratory measurements from ChEMBL. The exhibition follows a molecule from its chemical representation to a held-out prediction and the evidence for interpreting its error.

This is a read-only scientific exhibition for YSTE. It uses existing results and renders molecular structures locally. It cannot evaluate a new drug, establish clinical efficacy or recommend treatment.

## Start here

The complete Streamlit entry point is **`exhibition/main.py`**. Run it from the repository root with both application folders present. Choose **Begin the investigation** for a guided five-minute demonstration, or enter any component directly. **Guide home** resets visitor selections.

| Component | Purpose | Entry point |
| --- | --- | --- |
| Exhibition | Guided tour and independent access to all components | `exhibition/main.py` |
| [Learning Lab](app_v2/README.md) | Eight teaching chapters, molecular drawings, quizzes and a labelled learning simulation | `app_v2/main.py` |
| [Research platform](app/README.md) | Evaluation, molecular representation, prediction errors and isolate comparisons | `app/main.py` |
| Reliability Report | Inspect one saved prediction, model performance, chemical familiarity and comparable historical errors | Research platform with `?view=reliability`, or select it on the exhibition homepage |

## Install and run

Use 64-bit **Python 3.12** and a fresh virtual environment. Installations require access to the package index. No API keys, database server or model training are required. Keep all data files available locally. A complete Git checkout includes the required hidden configuration files.

### Windows PowerShell

From the repository root, run the first two commands only for a new installation. If the Windows launcher cannot find Python, use the full path to a Python 3.12 executable in place of `py -3.12`. On an existing ReMed laptop with `app\.venv` already installed, use just the last command.

```powershell
py -3.12 -m venv app\.venv
.\app\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\app\.venv\Scripts\python.exe -B -m streamlit run exhibition/main.py --server.address 127.0.0.1 --server.port 8504
```

### macOS or Linux

```sh
python3.12 -m venv app/.venv
source app/.venv/bin/activate
python -m pip install -r requirements.txt
python -B -m streamlit run exhibition/main.py --server.address 127.0.0.1 --server.port 8504
```

Open [the exhibition](http://127.0.0.1:8504) on the same computer. Leave the terminal open. Stop with Ctrl+C. If the port is occupied, choose a free port in both the command and URL. Allow a few seconds for the first chart and molecule. If data checks fail, restore the original files with their exact paths and case. Do not regenerate them from historical scripts.

### Optional standalone viewers

Use a separate terminal for each. On macOS or Linux, replace the Windows interpreter path with `python` after activating the environment.

```powershell
.\app\.venv\Scripts\python.exe -B -m streamlit run app/main.py --server.address 127.0.0.1 --server.port 8501
.\app\.venv\Scripts\python.exe -B -m streamlit run app_v2/main.py --server.address 127.0.0.1 --server.port 8502
```

[Research platform](http://127.0.0.1:8501) · [Reliability Report](http://127.0.0.1:8501/?view=reliability) · [Learning Lab](http://127.0.0.1:8502)

## Deployment

1. Confirm that the proposed release files and data rights have been reviewed. The Git rules intentionally expose only the exhibition, its tests, documentation and required inputs. Avoid uploading the full working folder or its ZIP archive.
2. On [Streamlit Community Cloud](https://docs.streamlit.io/deploy/streamlit-community-cloud/deploy-your-app/file-organization), select the reviewed repository and branch. Use `exhibition/main.py` as the main file and Python 3.12. Leave the secrets field empty.
3. Keep the root `requirements.txt` and `.streamlit/config.toml`. The latter contains the shared theme. The local-only `exhibition/.streamlit/config.toml` binds to the laptop and is excluded from Git. Let the host set its network address and port.
4. After deployment, test a cold start, all six tour stops, an RDKit drawing, and a Reliability Report. Check the deployment log for missing wheels, case-sensitive paths or resource limits. A local Windows test does not establish hosted Linux compatibility.

The root requirements pin Streamlit, Plotly, pandas, NumPy and RDKit. The standalone requirement files list the same packages. Transitive versions are resolved by pip. No training environment or model binaries are needed.

## Research and data map

MIC is the minimum inhibitory concentration, expressed here in µg/mL. The models estimate log₁₀ MIC. The viewer distinguishes observed MIC from back-transformed estimates and reports absolute errors on the log scale. Random evaluation groups equal baseline fingerprints. Scaffold-independent evaluation also holds out whole molecular frameworks. A training-mean comparator uses the training portion of each split.

The five-assay panel contains 315 assay–compound observations. The separate 104-compound study uses repeated holdouts. The three-isolate comparison covers 54 compounds. Repeated predictions share observations and cannot be counted as independent compounds. Assay protocols and isolates differ. Similarity and historical peer errors do not establish an individual confidence interval or a guarantee of accuracy.

Keep these **17 files** in their original locations. Counts below refer to data rows unless marked otherwise. Broad lookup tables contain records beyond the displayed panel.

| Path | Rows or shape | Used for |
| --- | ---: | --- |
| `representation_experiment/feature_manifest.csv` | 315 | Assay, molecule, observed MIC and fingerprint digests |
| `representation_experiment/fold_memberships.csv` | 6,300 | Held-out membership and training neighbours |
| `representation_experiment/fold_results.csv` | 1,800 | Individual fold metrics and baseline |
| `representation_experiment/repeat_results.csv` | 500 | Repeat-level performance |
| `representation_experiment/representation_summary.csv` | 50 | Assay and representation summaries |
| `representation_experiment/prediction_results.csv` | 31,500 | Held-out predictions and errors, including the mean comparator |
| `representation_experiment/fingerprint_comparison.csv` | 24 | Representation counts and collisions |
| `representation_experiment/collision_analysis.csv` | 160 | Errors among affected compounds |
| `representation_experiment/collision_groups.csv` | 400 | Collision group comparisons |
| `representation_experiment/source_check.csv` | 16 | Original records for compounds with collisions |
| `expansion_audit/structure_checks.csv` | 53,101 | SMILES, validity, molecular drawings and scaffolds |
| `expansion_audit/assay_summary.csv` | 15,241 | Assay metadata and eligibility checks |
| `data/mrsa_fingerprints.npz` | 17,678 × 2,048 plus IDs | Binary reference vectors for Tanimoto similarity |
| `final_analysis/predictions.csv` | 2,575 | Earlier 104-compound holdouts and examples |
| `data/three_strain_mic_comparison.csv` | 54 | Paired isolate measurements |
| `modelling/three_strain_compound_analysis.csv` | 54 | Cross-check of isolate values and fold ranges |
| `data/strain_statistical_results.csv` | 3 | Paired statistical comparisons |

The viewers join on ChEMBL assay and molecule IDs, then use evaluation design, repeat, fold and representation where applicable. Shared loading checks live in `exhibition/inputs.py`. The common visual system uses `exhibition/visuals.py` and `app/style.css`. The saved evidence supports inspection and numerical checks. Recreating the complete acquisition and training pipeline requires the separate research archive.

## Verification

Run the following from the root with the installed environment. On Windows, use `.\app\.venv\Scripts\python.exe` in place of `python` if the environment is inactive.

```sh
python -m pip check
python -B quality/test_tour.py
python -B app/test_app.py
python -B app/test_reliability.py
python -B app_v2/test_app.py
python -B app_v2/verify.py
```

The tests cover navigation, saved cases, controls, input failures and the scientific consistency checks in the learning interface. Leave assertions enabled. Streamlit can emit warnings when running outside a browser.

## Data attribution and publication scope

Source measurements and chemical records come from [ChEMBL, EMBL-EBI](https://www.ebi.ac.uk/chembl/), provided under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). ReMed filters and joins records, derives fingerprints and scaffolds, and adds model estimates, errors and summaries. ChEMBL identifiers link records to the source. Check the source release, attribution and share-alike obligations before redistributing derived data. No separate software licence is granted by this README.

The `.gitignore` is an allowlist. Explicitly review and list any future public files. It excludes local environments, secrets, caches, intermediate exports, large raw datasets, training scripts, private audit material and ZIP backups. Git ignore rules do not protect files previously tracked or added by force. Review `git status --short --untracked-files=all` and the staged diff before any publication.

## Five-minute judge script

| Time | Show | Say or ask |
|---|---|---|
| 0:00–0:40 | Start here → Reveal | “Can AI help scientists decide which compounds deserve a closer look? MIC measures how much compound stopped visible growth. Compare the estimate with the laboratory result.” |
| 0:40–1:30 | Teach AI → move the slider and reveal | “The computer sees numbers describing local chemical patterns. This adjustable rule illustrates learning from examples. The saved forest combined 300 trees. We kept test answers hidden.” |
| 1:30–2:30 | Evaluation Lab → binary MAE | “Lower average error is better. The average rose from 0.4404 to 0.4729 log units when whole molecular frameworks were held out. Four assays got worse. Can you spot the exception?” N315 (2022). |
| 2:30–3:15 | Errors → compare the two exceptions | “In the separate 104-compound study, one close match missed by nearly eightfold. A less familiar example came very close. A similarity score cannot tell us whether this particular estimate is right.” |
| 3:15–4:20 | Reliability Report → sections 1, 2 and 6 | “Now look at a different study. For CHEMBL3769805, similarity was 0.847 but the estimate was 26.725 versus 0.25 µg/mL measured. Ten other test IDs had comparable familiarity. Their past errors illustrate variation and cannot guarantee the next result.” |
| 4:20–5:00 | Findings → Isolates | “For 39 of 54 compounds, the largest measured MIC was at least four times the smallest across isolates. Trust depends on the data, the chemical representation and the test. A new laboratory would need independent validation.” |

