"""Run from app/ with the local environment. Does not write test data."""
from streamlit.testing.v1 import AppTest
from pathlib import Path
import numpy as np
from research import A,K,ASSAYS,csv,structures,drawing,isolate_data

app=AppTest.from_file(str(Path(__file__).with_name("main.py")),default_timeout=90)
def check():
    app.run()
    if app.exception:
        raise AssertionError([e.message for e in app.exception])
    assert not app.error
    print(app.radio[0].value,[v.value for v in app.selectbox],flush=True)

check()
def pick(key,val):
    app.selectbox(key=key).select(val)
    check()

def visit(i):
    app.radio[0].set_value(app.radio[0].options[i])
    check()

pick('metric','R2')
pick('metric','RMSE')
pick('fold',5)
pick('run_assay','CHEMBL5537557')
assert app.selectbox(key='fold').value in (1,2,3)
pick('run_design','random')
pick('run',10)
pick('fold',3)
pick('eval_rep','count_chiral')
visit(1)
for g in ['G2','G3','G4']:
    pick('group',g)
pick('fp_arm','random')
pick('fp_scope','CHEMBL3773012')
assert app.selectbox(key='group').value in ('G1','G2')
for a in ASSAYS:
    pick('fp_scope',a)
visit(2)
pick('pred_run',10)
pick('pred_arm','random')
for a in ASSAYS:
    pick('pred_assay',a)
    pick('uid_'+a,app.selectbox(key='uid_'+a).options[-1])
pick('pred_rep','binary_chiral')
pick('pred_arm','scaffold')
visit(3)
pick('pair',1)
pick('pair',2)
pick('isolate_uid',app.selectbox(key='isolate_uid').options[-1])
visit(0)
assert len(structures())==308
assert len(drawing('CHEMBL1630395'))>1000
assert len(isolate_data())==54
p=csv('prediction_results')
assert len(p)==31500
for (a,d,r),z in p.groupby([A,'design','representation']):
    s=csv('representation_summary')
    t=s[(s[A]==a)&(s.design==d)&(s.representation==r)].iloc[0]
    assert np.isclose(t.MAE,z.abs_error.mean())
    mse=z.abs_error.pow(2).groupby(z['repeat']).mean()
    assert np.isclose(t.RMSE,np.sqrt(mse).mean())
    assert np.isclose(t.R2,(1-mse/z.log_MIC.groupby(z['repeat']).var(ddof=0)).mean())
print("All section and data checks passed.")
