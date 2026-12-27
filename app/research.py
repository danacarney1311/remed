"""Read the saved ReMed tables. No models or write access required."""
from pathlib import Path
import numpy as np
import pandas as pd
import streamlit as st
from rdkit import Chem
from rdkit.Chem import Draw

ROOT = Path(__file__).resolve().parents[1]
import sys
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from exhibition.inputs import read_table, show_view
EXP = "representation_experiment"
A, K = "assay_chembl_id", "molecule_chembl_id"
ASSAYS = {
    "CHEMBL1640440": "NTUH4722 · 2010",
    "CHEMBL6124845": "ATCC 43300 · 2025",
    "CHEMBL5537557": "ATCC 43300 · 2024",
    "CHEMBL3773012": "N315 · 2016",
    "CHEMBL5110689": "N315 · 2022",
}
REPS = {"binary":"Binary", "binary_chiral":"Chiral binary", "count":"Count", "count_chiral":"Chiral count"}
MODELS = {**REPS, "mean":"Training mean"}
DESIGNS = {"random":"Random", "scaffold":"Scaffold-independent"}
ISOLATES = {"ATCC_33591":"ATCC 33591","ATCC_43300":"ATCC 43300","Bio_090770":"Bio-090770"}

@st.cache_data(show_spinner=False)
def csv(name, directory=EXP):
    return read_table(ROOT/directory/(name+'.csv'))

@st.cache_data(show_spinner=False)
def structures():
    m = csv("feature_manifest")
    raw = pd.read_csv(ROOT/"expansion_audit"/"structure_checks.csv",
                      usecols=[K,"status","canonical_smiles"])
    s = raw[raw[K].isin(m[K])].set_index(K,verify_integrity=True)
    if not s.status.eq('valid').all() or len(s)!=m[K].nunique():
        raise ValueError("A panel structure could not be verified.")
    return s.canonical_smiles.to_dict()

@st.cache_data(show_spinner=False)
def drawing(uid):
    mol=Chem.MolFromSmiles(structures()[uid])
    if mol is None:
        raise ValueError("Invalid source structure for "+uid)
    drawer=Draw.MolDraw2DCairo(840,490)
    drawer.drawOptions().padding=.08
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()

@st.cache_resource(show_spinner=False)
def fingerprints():
    with np.load(ROOT/'data/mrsa_fingerprints.npz') as data:
        ids=pd.Index(data['ids'])
        matrix=data['fingerprints']
    panel=list(structures())
    rows=ids.get_indexer(panel)
    if (rows<0).any():
        raise ValueError("A panel compound is missing from the fingerprint archive.")
    return dict(zip(panel,matrix[rows].astype(bool)))

@st.cache_data(show_spinner=False)
def nearest(assay,design,uid):
    m=csv('fold_memberships')
    m=m[(m[A]==assay)&(m.design==design)]
    fp=fingerprints()
    result=[]
    for rep,z in m.groupby('repeat'):
        fold=z.loc[z[K]==uid,'fold'].item()
        train=z.loc[z.fold!=fold,K].tolist()
        if uid in train or len(train)!=z.loc[z[K]==uid,'train_n'].item():
            raise ValueError("Training membership mismatch")
        b=np.stack([fp[j] for j in train])
        sim=(b & fp[uid]).sum(1)/(b | fp[uid]).sum(1)
        result.append((rep,fold,sim.max(),', '.join(np.array(train)[sim==sim.max()])))
    return pd.DataFrame(result,columns=['repeat','fold','similarity','nearest'])

def cases(p):
    # Contrast high and low familiarity in the same assay, representation and design.
    high=p[p.similarity>=.7]
    low=p[p.similarity<.5]
    return (high.loc[high.abs_error.idxmax()] if len(high) else None,
            low.loc[low.abs_error.idxmin()] if len(low) else None)

@st.cache_data(show_spinner=False)
def isolate_data():
    x=csv("three_strain_mic_comparison","data").set_index(K,verify_integrity=True)
    y=csv("three_strain_compound_analysis","modelling").set_index(K,verify_integrity=True)
    if set(x.index)!=set(y.index) or not np.array_equal(x[list(ISOLATES)].values,
            y.loc[x.index,['ATCC33591','ATCC43300','Bio090770']].values):
        raise ValueError("Mismatch between source isolate files")
    x=x.rename(columns=ISOLATES)
    if not np.allclose(x.max(axis=1)/x.min(axis=1),y.loc[x.index,'MIC_Fold_Range']):
        raise ValueError("Fold differences do not match")
    x['Fold range']=y.MIC_Fold_Range
    return x.sort_values('Fold range',ascending=False,kind='stable')
