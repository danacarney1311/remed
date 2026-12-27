from streamlit.testing.v1 import AppTest
from pathlib import Path
t=AppTest.from_file(str(Path(__file__).with_name('main.py')),default_timeout=45)
def check():
    t.run()
    assert not t.exception,[x.message for x in t.exception]
    assert not t.error,[x.value for x in t.error]
def choose(widget,value):
    widget.set_value(value)
    check()
check()
for i,name in enumerate(t.radio[0].options):
    print(name,flush=True)
    assert t.radio[0].value==name
    for option in t.radio[-1].options:
        choose(t.radio[-1],option)
    if i==0: choose(t.toggle[0],True)
    if i==1:
        choose(t.selectbox[0],'CHEMBL1630402')
        choose(t.selectbox[1],'CHEMBL1630400')
        choose(t.radio[1],'Scaffold only')
        choose(t.radio[1],'Locate a pattern')
        choose(t.selectbox[2],int(t.selectbox[2].options[1].split()[1]))
    if i==2:
        choose(t.slider[0],t.slider[0].min)
        choose(t.selectbox[0],t.selectbox[0].options[-1])
        choose(t.toggle[0],True)
    if i==3:
        for option in t.selectbox[0].options:
            choose(t.selectbox[0],option.split()[-1])
            for d in ['random','scaffold']: choose(t.selectbox[1],d)
        choose(t.select_slider[0],10)
        choose(t.radio[1],2)
        for m in ['R2','RMSE','MAE']: choose(t.selectbox[2],m)
    if i==4:
        for d in ['random','scaffold']:
            choose(t.selectbox[0],d)
            for x in t.selectbox[1].options: choose(t.selectbox[1],x)
            choose(t.selectbox[2],t.selectbox[2].options[-1])
            choose(t.selectbox[3],int(t.selectbox[3].options[-1]))
    if i==5:
        for j,k in enumerate(['count','binary_chiral','count_chiral','binary']):
            choose(t.selectbox[0],'G'+str(j+1))
            choose(t.selectbox[1],k)
        choose(t.selectbox[2],'random')
        choose(t.selectbox[0],'G2')
        choose(t.selectbox[3],t.selectbox[3].options[-1])
        choose(t.selectbox[4],t.selectbox[4].options[1])
        choose(t.select_slider[0],5)
    if i==6:
        choose(t.selectbox[0],t.selectbox[0].options[-1])
        for j in range(3): choose(t.selectbox[1],j)
    if i==7:
        for opt in t.radio[1].options: choose(t.radio[1],opt)
        t.button[0].click()
        check()
        assert t.radio[0].value=='Biology'
    t.button(key='next').click()
    check()
t.button(key='next').click()
check()
assert t.radio[0].value=='Start here'
choose(t.radio[0],'Molecules')
t.button[0].click()
check()
assert t.radio[0].value=='Start here'
print('All chapters and controls passed')
