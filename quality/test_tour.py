"""Exercise the combined guide and failure paths without modifying any project data."""
from pathlib import Path
import sys,time
from streamlit.testing.v1 import AppTest
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
app=AppTest.from_file(str(root/'exhibition/main.py'),default_timeout=150)
def check(button=None):
    if button: app.button(key=button).click()
    start=time.perf_counter()
    app.run()
    print(button or 'home',round(time.perf_counter()-start,2),[r.value for r in app.radio[:1]],flush=True)
    assert not app.exception,[x.message for x in app.exception]
    assert not app.error,[x.value for x in app.error]

check()
for step,page in enumerate(['Start here','Teach AI','Evaluation Lab','Errors','Reliability Report','Findings']):
    check('advance' if step else 'begin')
    assert app.radio[0].value==page
    if step==4:
        assert app.selectbox(key='rr_id_CHEMBL3773012').value=='CHEMBL3769805'
        assert app.selectbox(key='rr_run').value==7
check('continue')
for i,page in enumerate(['Start here','Evaluation Lab','Reliability Report'],6):
    check('free'+str(i))
    assert app.radio[0].value==page
    check('guidehome')
check('stop4')
check('guidehome')
from unittest.mock import patch
from exhibition.inputs import read_table
import pandas as pd
for result in [FileNotFoundError(),pd.errors.EmptyDataError('empty'),pd.DataFrame(),pd.DataFrame({'a':[1]})]:
    with patch('exhibition.inputs.pd.read_csv',side_effect=[result]):
        try: read_table(root/'representation_experiment/feature_manifest.csv')
        except ValueError: pass
        else: raise AssertionError('Accepted invalid input')
for query in ["read_table('nonexistent.csv')","read_table('empty.csv')","{}['bad choice']","[][1]"]:
    code="from exhibition.inputs import read_table,show_view\nshow_view(lambda: "+query+")"
    with patch('exhibition.inputs.pd.read_csv',side_effect=FileNotFoundError() if 'nonexistent' in query else pd.errors.EmptyDataError('empty')):
        t=AppTest.from_string(code).run()
    assert t.error and not t.exception
print('Tour, independent routes, reset and input checks passed.')
