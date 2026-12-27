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


import hashlib
from rdkit.Chem import rdFingerprintGenerator as F

@st.cache_data(show_spinner=False)
def source():
    raw=pd.read_csv(ROOT/'expansion_audit/structure_checks.csv',usecols=[K,'canonical_smiles','status','scaffold'])
    z=csv('feature_manifest').merge(raw,on=K,validate='many_to_one')
    if len(z)!=315 or z[K].nunique()!=308 or not z.status.eq('valid').all():
        raise ValueError("Check assay membership or structures")
    return z.drop_duplicates(K).set_index(K)

@st.cache_data(show_spinner=False)
def vector(uid,rep):
    s=source().loc[uid]
    mol=Chem.MolFromSmiles(s.canonical_smiles)
    gen=F.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=rep.endswith('chiral'))
    v=(gen.GetCountFingerprintAsNumPy(mol).astype(np.int32) if rep.startswith('count')
       else gen.GetFingerprintAsNumPy(mol).astype(bool))
    if hashlib.sha256(v.tobytes()).hexdigest()!=s[rep+'_digest']:
        raise ValueError("Fingerprint differs from the experiment for "+uid)
    return v.astype(int)

@st.cache_data(show_spinner=False)
def draw(uid,mode='Full molecule',position=None):
    s=source().loc[uid]
    smi=s.scaffold if mode=='Scaffold only' else s.canonical_smiles
    if not isinstance(smi,str) or not smi:
        return None
    mol=Chem.MolFromSmiles(smi)
    atoms=set()
    if position is not None:
        info=F.AdditionalOutput()
        info.AllocateBitInfoMap()
        F.GetMorganGenerator(radius=2,fpSize=2048).GetFingerprint(mol,additionalOutput=info)
        for center,radius in info.GetBitInfoMap().get(position,()):
            atoms.add(center)
            for i in Chem.FindAtomEnvironmentOfRadiusN(mol,radius,center):
                b=mol.GetBondWithIdx(i)
                atoms.update([b.GetBeginAtomIdx(),b.GetEndAtomIdx()])
    drawer=Draw.MolDraw2DCairo(920,370)
    drawer.drawOptions().padding=.08
    drawer.drawOptions().setHighlightColour((.81,.73,1))
    drawer.DrawMolecule(mol,highlightAtoms=list(atoms))
    drawer.FinishDrawing()
    return drawer.GetDrawingText()

def examples(p):
    high=p[p.similarity>=.7]
    low=p[p.similarity<.5]
    return pd.concat([high.nlargest(1,'RF_abs_error'),low.nsmallest(1,'RF_abs_error'),
                      p.nlargest(2,'RF_abs_error')])

