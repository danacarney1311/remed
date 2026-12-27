"""ReMed exhibition viewer. No training or inference."""
from pathlib import Path
import sys

# VS Code's Run Python File starts ordinary Python. Streamlit and AppTest
# already have a script context and must never start another server.
if __name__ == "__main__" and "streamlit" not in sys.modules:
    import subprocess

    directory = Path(__file__).resolve().parent
    python = directory / ".venv" / "Scripts" / "python.exe"
    command = [str(python) if python.is_file() else sys.executable,
               "-B", "-m", "streamlit", "run", "main.py",
               "--server.port", "8501", *sys.argv[1:]]
    try:
        raise SystemExit(subprocess.call(command, cwd=directory))
    except KeyboardInterrupt:
        raise SystemExit(0)

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from research import (A,K,ASSAYS,REPS,MODELS,DESIGNS,ISOLATES,csv,structures,drawing,
                      nearest,cases,isolate_data,show_view)

st.set_page_config(page_title="ReMed · MRSA research",layout="wide",initial_sidebar_state="collapsed")
from exhibition.visuals import CHARCOAL, PURPLE, SOFT, plot, masthead
MET={"MAE":"MAE","RMSE":"RMSE","R2":"R²"}
PAGES=["Evaluation Lab","Molecular Representation Lab","Prediction Explorer","Biological Variability"]
PAGES.append("Reliability Report")
masthead("MRSA &nbsp; / &nbsp; ChEMBL")
with st.container(key="nav"):
    page=st.radio("Investigation",PAGES,index=len(PAGES)-1 if st.query_params.get("view")=="reliability" else 0,
                  horizontal=True,width="stretch",label_visibility="collapsed",key="page")

def intro(question,sub):
    st.html(f'<div class="eyebrow">INVESTIGATION &nbsp; 0{PAGES.index(page)+1} / {len(PAGES):02}</div><div class="heading" role="heading" aria-level="1">{question}</div><div class="lede">{sub}</div>')

def title(s):
    st.html(f'<div class="section" role="heading" aria-level="2">{s}</div>')

def note(s):
    st.html(f'<div class="readout">{s}</div>')

def stats(*pairs):
    st.html('<div class="numbers">'+''.join(f'<div class="stat"><small>{a}</small><strong>{b}</strong></div>' for a,b in pairs)+'</div>')

def select(label,opts,key,index=0):
    return st.selectbox(label,list(opts),format_func=opts.get,index=index,key=key)

def assay(key):
    return select("Assay", {a:f"{s}  /  {a}" for a,s in ASSAYS.items()},key)

def design(key):
    return select("Evaluation",DESIGNS,key,1)

def table(df):
    st.dataframe(df.round(4),hide_index=True,width="stretch",height="content")

def comparison(z,field,labels,group,options,colors,unit):
    fig=go.Figure()
    for (code,label),color in zip(options.items(),colors):
        rows=z[z[group]==code].set_index(field).loc[list(labels)]
        fig.add_bar(name=label,x=rows[unit],y=list(labels.values()),orientation="h",
                    marker_color=color,hovertemplate="%{y}<br>"+label+" · %{x:.4f}<extra></extra>")
    fig.update_layout(barmode="group",bargap=.32,bargroupgap=.1)
    fig.update_yaxes(autorange="reversed",showgrid=False)
    fig.update_xaxes(title_text=MET[unit]+(" · log₁₀ MIC" if unit!="R2" else ""),rangemode="tozero")
    plot(fig,320)

def evaluation():
    intro("Can a model predict activity for unfamiliar molecules?",
          "A random split can put related molecules on both sides of a test. A scaffold split holds out entire molecular frameworks. Explore how the same model performs in each setting.")
    left,right=st.columns([1.95,1],gap="large")
    with left,st.container(border=False):
        c,d=st.columns([1.25,1])
        with c: rep=select("Morgan representation",REPS,"eval_rep")
        with d: metric=select("Performance measure",MET,"metric")
        s=csv("representation_summary")
        z=s[s.representation==rep]
        comparison(z,A,ASSAYS,"design",DESIGNS,[CHARCOAL,PURPLE],metric)
        st.caption("Five separate assays · 10 repeats per design · hover for scores to four decimal places.")
    with right,st.container(border=False):
        title("Across the five assays")
        avg=z.groupby('design')[metric].mean()
        stats(("Random",f"{avg.random:.3f}"),("Scaffold",f"{avg.scaffold:.3f}"))
        delta=avg.scaffold-avg.random
        worse=delta>0 if metric!="R2" else delta<0
        note(f"On unfamiliar scaffolds, average <b>{MET[metric]} {'rose' if delta>0 else 'fell'} by {abs(delta):.3f}</b>. This indicates {'poorer' if worse else 'better'} average performance. Each assay has equal weight.")
        st.write({"MAE":"MAE is the average size of a miss, ignoring its direction. Lower is better.",
                  "RMSE":"RMSE gives larger misses more weight. Lower is better.",
                  "R2":"R² measures improvement in squared error over the observed test mean. Higher is better. Negative values are possible."}[metric])
        st.caption("MIC is the lowest concentration that inhibits visible bacterial growth. We evaluate predictions on a log₁₀ scale. An absolute error of 0.301 means a twofold difference.")
    title("Inspect one assay")
    a,b,c=st.columns([1.45,1,1])
    with a: aid=assay("run_assay")
    with b: arm=design("run_design")
    with c: run=st.selectbox("Evaluation run",range(1,11),format_func=lambda x:f"Repeat {x}",key="run")
    def subset(frame):
        return frame[(frame[A]==aid)&(frame.design==arm)&frame.representation.isin([rep,"mean"])]
    summary=subset(s).set_index("representation")
    original,base=summary.loc[rep],summary.loc["mean"]
    title(f"{ASSAYS[aid]} · ten-repeat comparison")
    table(pd.DataFrame([{"Model":MODELS[idx],"Compounds":int(row.n),
           **{v:f"{row[m]:.4f} ± {row[m+'_sd']:.4f}" for m,v in MET.items()}}
           for idx,row in [(rep,original),("mean",base)]]))
    st.caption("Mean ± sample SD across repeats. The baseline predicts the training mean log₁₀ MIC for every test compound. Repeats reuse molecules, so this spread is not a confidence interval.")
    r=subset(csv("repeat_results"))
    u=r[r['repeat']==run].set_index("representation")
    title(f"Repeat {run} · all held-out predictions together")
    st.caption("A fold is one test group. Every compound appears in one test fold per repeat. Run scores use all test predictions together, giving each compound equal weight.")
    table(pd.DataFrame([{"Model":MODELS[i],**{v:u.at[i,m] for m,v in MET.items()},"Spearman":u.at[i,"Spearman"] if i!= "mean" else None} for i in [rep,"mean"]]))
    folds=subset(csv("fold_results"))
    folds=folds[folds['repeat']==run]
    fold=st.selectbox("Inspect a test fold",sorted(folds.fold.unique().tolist()),key="fold")
    h=folds[folds.fold==fold].set_index("representation")
    table(pd.DataFrame([{"Model":MODELS[i],"Train":int(h.at[i,"train_n"]),"Test":int(h.at[i,"test_n"]),
           **{v:h.at[i,m] for m,v in MET.items()},"Model seed":str(h.at[i,"model_seed"]) if i!= "mean" else "—"} for i in [rep,"mean"]]))
    with st.expander("Methods and all repeat scores"):
        st.write("The random arm keeps identical original binary fingerprints together. The scaffold arm also keeps each Bemis–Murcko framework together. Test sizes match between arms. Each model is a 300-tree Random Forest with square-root feature sampling. No study is used to train another.")
        st.caption("MAE difference = model MAE − training-mean MAE. Negative values favour the model.")
        scores=r[['repeat','representation','MAE','RMSE','R2','delta_mean']].copy()
        scores['representation']=scores.representation.map(MODELS)
        table(scores.rename(columns={'repeat':'Repeat','representation':'Model','R2':'R²','delta_mean':'MAE difference'}))

def representation():
    intro("What does a molecular fingerprint leave out?",
          "A fingerprint describes local patterns of atoms. Binary fingerprints record whether a pattern occurs. Counts retain how often it occurs. Chiral versions also encode specified stereochemistry.")
    a,b=st.columns([1.5,1])
    with a: scope=select("Fingerprint population",{"panel":"Full panel · unique compounds",**ASSAYS},"fp_scope")
    with b: arm=design("fp_arm")
    f=csv("fingerprint_comparison")
    f=f[f.scope==scope].set_index('representation').loc[list(REPS)]
    s=csv('representation_summary')
    z=s[(s.design==arm)&s.representation.isin(REPS)]
    if scope!='panel': z=z[z[A]==scope]
    scores=z.groupby("representation").MAE.mean().reindex(list(REPS))
    left,right=st.columns([1.4,1],gap="large")
    with left,st.container(border=False):
        title("Can the encoding distinguish the molecules?")
        stats(("Compounds",int(f.IDs.iloc[0])),("Binary vectors",int(f.loc['binary','unique_vectors'])),
              ("Count vectors",int(f.loc['count','unique_vectors'])))
        table(pd.DataFrame({"Fingerprint":list(REPS.values()),"Distinct":f.unique_vectors,"Groups":f.collision_groups,
                            "Affected IDs":f.affected_IDs,"Pairs":f.colliding_pairs}))
        st.caption("A collision group contains different compounds with exactly the same vector. All four settings use radius 2 and 2,048 positions.")
    with right,st.container(border=False):
        title("Held-out MAE · lower is better")
        fig=go.Figure(go.Bar(y=list(REPS.values()),x=scores,orientation="h",marker_color=[CHARCOAL,"#77717D",PURPLE,SOFT],
            text=[f"{v:.4f}" for v in scores],textposition="outside",hovertemplate="%{y} · %{x:.5f}<extra></extra>"))
        fig.update_xaxes(range=[0,scores.max()*1.28],title="MAE · log₁₀ MIC")
        fig.update_yaxes(autorange='reversed',showgrid=False)
        plot(fig,215,False)
        st.caption("Equal weight per assay, then averaged across the panel." if scope=='panel' else "Mean of ten repeat scores for this assay.")
    note("<b>Why collisions matter</b><br>A fitted deterministic model gives identical inputs the same prediction. If measured MICs differ, it must miss at least one. Distinct inputs allow different predictions, but the model may still return the same value.")
    title("Inspect the original collision groups")
    c=csv("collision_analysis")
    c=c[(c.design==arm)&(c.representation!='mean')]
    if scope!='panel': c=c[c[A]==scope]
    if c.empty:
        st.write("This assay has no identical binary fingerprints. Select the full panel to inspect other assays.")
        return
    groups={g:f"{g} · {ASSAYS[t[A].iat[0]]} · {t[K].nunique()} compounds" for g,t in c.groupby("collision")}
    group=select("Collision group",groups,"group")
    t=c[c.collision==group]
    r=t.pivot(index=[K,'standard_value'],columns='representation',values='MAE').reset_index()
    title(f"Measured MIC spans {r.standard_value.max()/r.standard_value.min():g}× in this group")
    table(r[[K,"standard_value",*REPS]].rename(columns={K:"Compound","standard_value":"MIC (µg/mL)",**REPS}))
    st.caption("Model columns show each compound’s mean absolute error across ten held-out appearances, in log₁₀ MIC units.")
    g=csv("collision_groups")
    g=g[(g.design==arm)&(g.collision==group)&(g.representation=='count')]
    note(f"With counts, the model returned more than one prediction within this group in <b>{(g.predicted_levels>1).sum()} of {len(g)} repeats</b>. All members of the group were tested together.")
    with st.expander("View the source structures"):
        cols=st.columns(2)
        for i,uid in enumerate(r[K]):
            cols[i%2].image(drawing(uid),caption=uid,width="stretch")

def explorer():
    intro("How close was the prediction for one molecule?",
          "Each estimate was made while this compound was held out of training. Compare the observed minimum inhibitory concentration (MIC) with the model’s estimate across ten repeats.")
    c1,c2,c3=st.columns([1.5,1,1])
    with c1: aid=assay("pred_assay")
    with c2: arm=design("pred_arm")
    with c3: rep=select("Representation",REPS,"pred_rep")
    p=csv("prediction_results")
    p=p[(p[A]==aid)&(p.design==arm)&(p.representation==rep)]
    manifest=csv("feature_manifest")
    ids=sorted(manifest[manifest[A]==aid][K])
    c1,c2=st.columns([1.5,1])
    with c1: uid=st.selectbox("Compound · search by ChEMBL ID",ids,key="uid_"+aid)
    with c2: run=st.selectbox("Repeat",range(1,11),key="pred_run")
    z=p[p[K]==uid].merge(nearest(aid,arm,uid),on=['repeat','fold'],validate='1:1').sort_values('repeat')
    if len(z)!=10:
        st.error("Fold and prediction records do not agree.")
        return
    row=z[z['repeat']==run].iloc[0]
    left,right=st.columns([1,1.55],gap="large")
    with left,st.container(border=False):
        title(uid)
        st.image(drawing(uid),width="stretch")
        st.caption(f"RDKit drawing from recorded SMILES · ChEMBL activity {row.activity_id}")
        with st.expander("Molecular identifiers"):
            st.write("Canonical SMILES")
            st.code(structures()[uid],language=None,wrap_lines=True)
            st.write("Bemis–Murcko scaffold")
            st.code(row.scaffold,language=None,wrap_lines=True)
    with right,st.container(border=False):
        title(f"Repeat {run} · fold {row.fold} of {p.fold.max()}")
        stats(("Observed · µg/mL",f"{row.standard_value:g}"),("Predicted · µg/mL",f"{row.pred_MIC:.4g}"),
              ("Absolute log₁₀ error",f"{row.abs_error:.4f}"))
        fig=go.Figure()
        fig.add_scatter(x=[1,10],y=[row.standard_value]*2,name="Measured MIC",mode="lines",
                        line=dict(color=CHARCOAL,dash="dash"),hovertemplate="%{y:g} µg/mL<extra>Observed</extra>")
        fig.add_scatter(x=z['repeat'],y=z.pred_MIC,name="Held-out prediction",mode="markers",
                        marker=dict(size=[14 if r==run else 9 for r in z['repeat']],color=[PURPLE if r==run else SOFT for r in z['repeat']]),
                        hovertemplate="Repeat %{x} · %{y:.4g} µg/mL<extra>Predicted</extra>")
        fig.update_xaxes(title="Repeat",dtick=1,range=[.6,10.4])
        fig.update_yaxes(title="MIC (µg/mL)",rangemode="tozero")
        plot(fig,227)
        st.caption(f"Error = |log₁₀(predicted / observed)|. These values differ by a factor of {10**row.abs_error:.3f}.")
    note(f"Nearest training similarity <b>{row.similarity:.3f}</b> on a 0–1 scale · {row.nearest}<br>Calculated from this fold’s {row.train_n} training compounds using original binary Morgan fingerprints and Tanimoto similarity, regardless of the model representation. A score of 1 means identical bit vectors.")
    with st.expander("All ten held-out predictions"):
        table(z[['repeat','fold','standard_value','pred_MIC','abs_error','similarity','nearest','model_seed']].rename(columns={'standard_value':'Observed MIC','pred_MIC':'Predicted MIC'}))
    title("When similarity is misleading · NTUH4722 only")
    st.caption("Separate experiment · NTUH4722 only · original binary model · 50 holdouts per design. These examples come from final_analysis, with different test memberships from the panel above.")
    legacy=csv("predictions","final_analysis")
    legacy=legacy[legacy.method==DESIGNS[arm]].rename(columns={'RF_abs_error':'abs_error'})
    for col,t,label,rule in zip(st.columns(2),cases(legacy),["Large error despite high similarity","Small error despite low similarity"],
                               ["Largest error at similarity ≥ 0.7","Smallest error below 0.5 similarity"]):
        with col,st.container(border=False):
            title(label)
            if t is None:
                st.caption("No qualifying observation.")
                continue
            st.write(f"**{t[K]}** · {DESIGNS[arm]} · seed {t.seed}")
            stats(("Similarity",f"{t.similarity:.3f}"),("Log₁₀ error",f"{t.abs_error:.4f}"))
            st.write(f"Measured **{t.observed_MIC:g}** µg/mL · predicted **{t.RF_MIC:.5g}** µg/mL")
            st.caption(rule+". Selected extreme, not a typical result.")

def biology():
    intro("Does the same compound give the same result in every isolate?",
          "These are laboratory measurements from one study. Each of 54 compounds was tested against three MRSA isolates. Lower MIC means less compound was required to inhibit visible growth in that assay.")
    x=isolate_data()
    iso=list(ISOLATES.values())
    stats(("Matched compounds",len(x)),("At least 2×",int((x['Fold range']>=2).sum())),
          ("At least 4×",int((x['Fold range']>=4).sum())),("Largest range",f"{x['Fold range'].max():g}×"))
    l,r=st.columns([1.2,1],gap="large")
    with l,st.container(border=False):
        title("One compound across three isolates")
        uid=st.selectbox("Compound · ordered by fold range",x.index.tolist(),key="isolate_uid")
        z=x.loc[uid]
        fig=go.Figure(go.Bar(x=iso,y=z[iso],text=[f"{v:g}" for v in z[iso]],textposition="outside",
                             marker_color=[CHARCOAL,PURPLE,SOFT],cliponaxis=False,
                             hovertemplate="%{x} · %{y:g} µg/mL<extra></extra>"))
        fig.update_yaxes(title="Observed MIC (µg/mL)",range=[0,z[iso].max()*1.23])
        plot(fig,240,False)
        note(f"Highest ÷ lowest MIC = {z[iso].max():g} ÷ {z[iso].min():g} = <b>{z['Fold range']:g}×</b>. This describes variation across these measurements.")
    with r,st.container(border=False):
        title("Paired comparison")
        tests=csv("strain_statistical_results","data")
        i=select("MIC ratio", {i:ISOLATES[t.strain_1]+" / "+ISOLATES[t.strain_2] for i,t in tests.iterrows()},"pair")
        test=tests.loc[i]
        one,two=ISOLATES[test.strain_1],ISOLATES[test.strain_2]
        ratio=x[one]/x[two]
        bins=ratio.value_counts().sort_index()
        fig=go.Figure(go.Bar(x=np.log2(bins.index),y=bins.values,marker_color=[CHARCOAL if j<=1 else PURPLE for j in bins.index],
                            customdata=bins.index,hovertemplate="Ratio %{customdata:g} · %{y} compounds<extra></extra>"))
        fig.update_xaxes(title="MIC ratio · log₂ spacing",tickvals=np.log2(bins.index),ticktext=[f"{v:g}" if v>=1 else f"1/{1/v:g}" for v in bins.index])
        fig.update_yaxes(title="Compounds")
        plot(fig,240,False)
        st.write(f"Median ratio **{test.median_fold_ratio:g}** · **{int(test.twofold_or_more)}/{len(x)}** differ at least twofold in either direction.")
        st.caption(f"{uid} has a ratio of {ratio[uid]:g}. A ratio above 1 means a higher MIC in {one}.")
    with st.expander("All matched measurements and paired statistics"):
        t=x.copy()
        t["Selected ratio"]=ratio
        table(t.reset_index())
        st.write("Two-sided Wilcoxon signed-rank tests on raw paired MICs. P-values are unadjusted for the three comparisons. Ties and related chemical series limit interpretation.")
        table(pd.DataFrame([{"Comparison":ISOLATES[v.strain_1]+" / "+ISOLATES[v.strain_2],
                "Median ratio":v.median_fold_ratio,"At least twofold":v.twofold_or_more,"W":v.wilcoxon_statistic,"p":f"{v.p_value:.4g}"} for v in tests.itertuples()]))
    st.caption("Source document CHEMBL6121016 · assays CHEMBL6124844, CHEMBL6124845 and CHEMBL6124846. ATCC 43300 is also in the five-assay panel. These data cannot establish the biological cause of a difference.")

if page == "Reliability Report":
    from reliability_report import render
    show_view(lambda: render(note, stats, plot, table))
else:
    show_view([evaluation,representation,explorer,biology][PAGES.index(page)])
st.divider()
st.caption("ReMed   /   Retrospective ChEMBL research   ·   Saved experimental data and held-out predictions   ·   No clinical or treatment recommendations")
