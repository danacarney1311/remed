"""One local Streamlit process with the unmodified standalone entry points."""
from pathlib import Path
import runpy
import sys
import streamlit as st

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from exhibition.visuals import WORDMARK

for folder in ("app","app_v2"):
    if str(ROOT/folder) not in sys.path:
        sys.path.insert(0,str(ROOT/folder))

st.set_page_config(page_title="ReMed · Exhibition",layout="wide",initial_sidebar_state="collapsed")
st.html("<style>"+(ROOT/"app/style.css").read_text(encoding="utf-8")+
        (ROOT/"exhibition/guide.css").read_text(encoding="utf-8")+"</style>")

STEPS=[
    ("0:40","The question","app_v2","Start here","Reveal the measured concentration. Could you tell how far off the prediction was just by looking at the molecule?"),
    ("0:50","How it learns","app_v2","Teach AI","Move the threshold in the teaching exercise, then reveal the saved forest estimate. The slider changes only the simulation."),
    ("1:00","A fair test","app","Evaluation Lab","Compare the two binary MAEs. Whole frameworks are held out in purple. Look for the exception in N315 (2022)."),
    ("0:45","A prediction failure","app_v2","Errors","Compare the close and distant matches in the earlier NTUH4722 study. A fingerprint match is no guarantee of accuracy."),
    ("1:05","Review the evidence","app","Reliability Report","Inspect the N315 example. Compare measured and predicted MIC, then check the training neighbours and matched errors. This is a separate five-assay experiment."),
    ("0:40","What we learned","app_v2","Findings","Try the Isolates finding. Consider how the test design, molecular description and bacterial sample limit what a prediction can tell us.")
]

def go(step):
    # Avoid carrying a compound or a quiz answer into another visitor's tour.
    for key in list(st.session_state):
        if key!='tour_step':
            del st.session_state[key]
    st.session_state.tour_step=step
    st.session_state.new_stop=True

def button(text,step,key,primary=False):
    st.button(text,key=key,on_click=go,args=(step,),width="stretch",type="primary" if primary else "secondary")

def home():
    st.html(f"""<div class="ex-hero"><div class="ex-top">{WORDMARK}
    <div class="ex-kicker">YSTE &nbsp; / &nbsp; INTERACTIVE INVESTIGATION</div></div>
    <div class="ex-spread"><h1>When can we trust <em>an AI prediction?</em></h1>
    <p>Antibiotic resistance makes some infections harder to treat. Could an existing medicine have a new use?
    ReMed asks how well AI estimates antibacterial activity when the chemistry is unfamiliar.</p></div>
    <div class="ex-path">Molecule <span>→</span> Prediction <span>→</span> Laboratory measurement <span>→</span> Evidence</div></div>""")
    l,r=st.columns([1.3,1],gap="large")
    with l,st.container(key="itinerary"):
        st.html('<div class="section">Five-minute judge tour</div>')
        st.write("Follow a prediction from the training examples to the checks that reveal its limits. Use the guide bar to move between stops.")
        button("Begin the investigation →",0,"begin",True)
        for i,(duration,label,_,_,_) in enumerate(STEPS):
            button(f"**0{i+1}**     ·     {label}     /     *{duration}*",i,"stop"+str(i))
    with r,st.container(key="independent"):
        st.html('<div class="section">Explore independently</div>')
        st.write("Learn the ideas, inspect all five assays or review an individual held-out prediction.")
        for label,i in [("Learning Lab",6),("Research platform",7),("Reliability Report",8)]:
            button(label,i,"free"+str(i))
        st.html('<div class="readout"><b>What counts as evidence?</b><br>Compare saved estimates with real measurements from ChEMBL. These records describe laboratory tests. They do not establish clinical efficacy.</div>')
    st.caption("ReMed   /   Investigating the reliability of AI-driven drug repurposing   ·   Local, read-only exhibition")

step=st.session_state.get("tour_step",-1)
arrived=st.session_state.pop("new_stop",False)
if arrived:
    st.html(f'<script>document.getElementById("stMain")?.scrollTo(0,0) /* stop {step} */</script>',unsafe_allow_javascript=True)
if step==-1:
    home()
else:
    guided=step<len(STEPS)
    if guided:
        duration,label,folder,page,hint=STEPS[step]
    else:
        folder,page=[("app_v2","Start here"),("app","Evaluation Lab"),("app","Reliability Report")][step-6]
    if arrived:
        st.session_state.page=page
        if step==4:
            st.session_state.update(rr_assay="CHEMBL3773012",rr_id_CHEMBL3773012="CHEMBL3769805",
                                    rr_run=7)
    with st.container(key="guidebar"):
        left,middle,right=st.columns([1,4,1.3],vertical_alignment="center")
        with left:
            button("Guide home",-1,"guidehome")
        with middle:
            if guided:
                st.html(f'<div class="ex-hint"><b>0{step+1} / 06 &nbsp; · &nbsp; {label} &nbsp; · &nbsp; {duration}</b><br>{hint}</div>')
            else:
                st.caption("Independent exploration · Return to the guide to change interfaces or start the tour.")
        with right:
            if guided:
                button("Next stop →" if step<5 else "Finish tour",step+1 if step<5 else -1,"advance",True)
            else:
                button("Start tour →",0,"tour",True)
    runpy.run_path(str(ROOT/folder/"main.py"))
    if guided:
        button("Continue to "+STEPS[step+1][1]+" →" if step<5 else "Finish and reset",step+1 if step<5 else -1,"continue",True)
