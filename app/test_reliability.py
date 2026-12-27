"""Run from app/ with .venv/Scripts/python.exe -B test_reliability.py."""
from pathlib import Path
import logging
import numpy as np
from streamlit.testing.v1 import AppTest

logging.getLogger("streamlit.runtime.caching.cache_data_api").setLevel(logging.ERROR)
from research import A,K,REPS,ASSAYS,csv,nearest
from reliability_data import assess,assay_data,band

assert [band(x) for x in (0,.3,.5,.7,1)]==["[0, 0.3)","[0.3, 0.5)","[0.5, 0.7)","[0.7, 1]","[0.7, 1]"]
cases=[
    ("CHEMBL6124845","CHEMBL6175847",1,.98182,.273937,16),
    ("CHEMBL5537557","CHEMBL1541",1,.08163,.044151,5),
    ("CHEMBL3773012","CHEMBL3769805",7,.84722,2.028976,10),
    ("CHEMBL1640440","CHEMBL1630689",8,.25,.003468,14),
    ("CHEMBL5537557","CHEMBL5564340",3,.98039,.413415,0),
    ("CHEMBL5110689","CHEMBL9",2,.18824,.145498,1),
]
t=AppTest.from_file(str(Path(__file__).with_name("main.py")),default_timeout=150)
def check():
    t.run()
    assert not t.exception,[x.message for x in t.exception]
    assert not t.error,[x.value for x in t.error]
check()
t.radio[0].set_value("Reliability Report")
check()
for i,(aid,uid,run,similarity,error,n) in enumerate(cases):
    if i<4:
        t.button[i].click()
    else:
        t.selectbox(key="rr_assay").select(aid)
        check()
        t.selectbox(key="rr_id_"+aid).select(uid)
        t.selectbox(key="rr_run").select(run)
    check()
    assert [v.value for v in t.selectbox]==[aid,uid,"scaffold","binary",run]
    assert any(f"{n} of " in v.value for v in t.markdown)
    assert bool(t.info)==(n==0)
    print("Rendered",uid,n,"peers",flush=True)
t.selectbox(key="rr_assay").select("CHEMBL3773012")
check()
t.selectbox(key="rr_id_CHEMBL3773012").select("CHEMBL3769986")
t.selectbox(key="rr_design").select("random")
for rep in REPS:
    t.selectbox(key="rr_model").select(rep)
    check()
    assert t.dataframe[2].value["Other identical IDs"].tolist()==[4,4,0,0]
print("Collision, representation controls and both designs passed",flush=True)

p=csv("prediction_results")
for aid in ASSAYS:
    data=assay_data(aid)
    src=p[p[A]==aid]
    for (arm,rep),z in src.groupby(["design","representation"]):
        scores=data[4].loc[(arm,rep)]
        by_run=z.groupby("repeat")
        mae=by_run.abs_error.mean()
        mse=(z.abs_error**2).groupby(z["repeat"]).mean()
        r2=1-mse/by_run.log_MIC.var(ddof=0)
        for k,vals in [("MAE",mae),("RMSE",np.sqrt(mse)),("R2",r2)]:
            np.testing.assert_allclose([vals.mean(),vals.std()],[scores[k],scores[k+"_sd"]],atol=1e-10)
    for a,uid,run,similarity,error,n in cases:
        if a!=aid:
            continue
        e=assess(data,uid,"scaffold",run,"binary")
        s=e.selected
        assert abs(s.similarity-similarity)<.00001 and abs(s.abs_error-error)<.000001
        assert not e.training.same_scaffold.any() and uid not in e.training.index
        assert len(e.peers)==n
        # Independently use Prediction Explorer's bitwise method and raw prediction rows.
        z=src[(src.design=="scaffold")&(src["repeat"]==run)&(src.fold==s.fold)&(src.representation=="binary")]
        matched={}
        bounds=next((lo,hi) for lo,hi in [(0,.3),(.3,.5),(.5,.7),(.7,1.01)] if lo<=s.similarity<hi)
        for row in z.itertuples():
            u=row.molecule_chembl_id
            sim=nearest(aid,"scaffold",u).set_index("repeat").at[run,"similarity"]
            if u==uid:
                np.testing.assert_allclose([sim,row.standard_value,row.pred_MIC],[s.similarity,s.standard_value,s.pred_MIC])
            elif bounds[0]<=sim<bounds[1]:
                matched[u]=abs(np.log10(row.pred_MIC/row.standard_value))
        assert set(matched)==set(e.peers[K])
        for row in e.peers.itertuples():
            np.testing.assert_allclose(matched[row.molecule_chembl_id],row.abs_error,atol=1e-10)
    print("Verified",aid,flush=True)
print("All Reliability Report checks passed.")
