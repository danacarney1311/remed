"""Input checks shared by the standalone viewers and the judge tour."""
from pathlib import Path
import pandas as pd
import streamlit as st

EXPECTED={
    "prediction_results":31500, "fold_memberships":6300, "fold_results":1800,
    "repeat_results":500, "feature_manifest":315, "representation_summary":50,
    "fingerprint_comparison":24, "source_check":16, "predictions":2575,
    "three_strain_mic_comparison":54, "three_strain_compound_analysis":54,
    "strain_statistical_results":3,
}

def read_table(path):
    path=Path(path)
    try:
        table=pd.read_csv(path,low_memory=False)
    except (OSError,pd.errors.EmptyDataError,pd.errors.ParserError,UnicodeError) as exc:
        raise ValueError(f"Cannot read {path.parent.name}/{path.name}. Check that the original file is available offline and contains data.") from exc
    n=EXPECTED.get(path.stem)
    if table.empty or (n is not None and len(table)!=n):
        raise ValueError(f"{path.name} has {len(table)} rows. Expected {n if n else 'a nonempty table'} for this research snapshot.")
    if path.stem in ('prediction_results','feature_manifest','predictions','source_check'):
        cols=['molecule_chembl_id']
        cols+=['observed_MIC','RF_MIC','RF_abs_error','similarity'] if path.stem=='predictions' else ['standard_value','activity_id']
        if path.stem=='prediction_results':
            cols+=['pred_MIC','abs_error','fold','repeat','representation']
        if table[cols].isna().any().any():
            raise ValueError(f"Required values missing in {path.name}.")
    return table

def show_view(fn):
    try:
        fn()
    except (OSError,ValueError,KeyError,IndexError,pd.errors.MergeError,AttributeError) as exc:
        st.error("This view could not verify its data. Check the original files, restart the viewer and select a valid record.")
        st.caption(f"Details · {exc}")
