"""Streamlit Reliability Report. All figures describe saved test predictions."""
from pathlib import Path
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from research import (A, K, ASSAYS, DESIGNS, REPS, csv, drawing, structures, isolate_data)
from reliability_data import assess, assay_data

from exhibition.visuals import CHARCOAL, PURPLE
EXAMPLES = {
    "Close neighbour": ("CHEMBL6124845", "CHEMBL6175847", 1),
    "Distant neighbour": ("CHEMBL5537557", "CHEMBL1541", 1),
    "Close match, large miss": ("CHEMBL3773012", "CHEMBL3769805", 7),
    "Distant match, small miss": ("CHEMBL1640440", "CHEMBL1630689", 8),
}


def choose_example(case):
    aid, uid, run = EXAMPLES[case]
    st.session_state.update({"rr_assay": aid, "rr_id_"+aid: uid, "rr_run": run,
                             "rr_model": "binary", "rr_design": "scaffold"})


def controls():
    st.html('<div class="eyebrow">INVESTIGATION &nbsp; 05 / 05 &nbsp; · &nbsp; RETROSPECTIVE REVIEW</div>'
            '<div class="heading" role="heading" aria-level="1">Reliability Report</div>'
            '<div class="lede">How much evidence supports this prediction? Choose a saved test case. '
            'The report updates with each selection.</div>')
    with st.container(border=False):
        a,b,c,d,e = st.columns([1.5,1.3,1.3,1.15,.64])
        aid = a.selectbox("Assay · isolate and year", list(ASSAYS), format_func=ASSAYS.get, key="rr_assay")
        manifest = csv("feature_manifest")
        ids = sorted(manifest.loc[manifest[A]==aid,K])
        uid = b.selectbox("Compound", ids, key="rr_id_"+aid)
        design = c.selectbox("Evaluation", list(DESIGNS), format_func=DESIGNS.get, index=1, key="rr_design")
        rep = d.selectbox("Fingerprint", list(REPS), format_func=REPS.get, key="rr_model")
        run = e.selectbox("Repeat", range(1,11), key="rr_run")
        with st.expander("Try four contrasting cases · selected examples, not typical outcomes"):
            for col,case in zip(st.columns(4),EXAMPLES):
                col.button(case, on_click=choose_example, args=(case,), width="stretch")
            st.caption("All four use the binary model and scaffold-independent testing. Examples were chosen after looking at the results.")
    return aid,uid,design,rep,run


def section(n,text):
    st.html(f'<div class="rr-section" role="heading" aria-level="2"><span>{n:02}</span>{text}</div>')


def profile(e,rep):
    s=e.selected
    uid=s[K]
    ratio=10**s.abs_error
    section(1,"Compound overview")
    with st.container(border=False):
        left,right=st.columns([1,1.75],vertical_alignment="center",gap="large")
        with left:
            st.image(drawing(uid),width="stretch")
        with right:
            st.html(f'<div class="eyebrow">MRSA &nbsp; / &nbsp; {ASSAYS[s[A]]} &nbsp; / &nbsp; {s[A]}</div>'
                    f'<div class="rr-id">{uid}</div>')
            st.html(f"""<div class="rr-values">
                <div>Measured MIC<strong>{s.standard_value:g}</strong>µg/mL · laboratory</div>
                <div>Predicted MIC<strong>{s.pred_MIC:.5g}</strong>µg/mL · forest</div>
                <div>Absolute error<strong>{s.abs_error:.5f}</strong>log₁₀ MIC</div></div>""")
            st.write(f"The larger concentration was **{ratio:.5g}×** the smaller. MIC is the lowest tested concentration that prevented visible growth.")
            st.caption(f"{DESIGNS[s.design]} · {REPS[rep]} Morgan · repeat {s['repeat']} · fold {s.fold} · model seed {s.model_seed} · activity {s.activity_id}")
    with st.expander("Structure, scaffold and fingerprint details"):
        st.write("**Canonical SMILES** · recorded structure")
        st.code(structures()[uid],language=None,wrap_lines=True)
        st.write("**Bemis–Murcko scaffold** · rings and their connecting chains")
        st.code(s.scaffold,language=None,wrap_lines=True)
        st.write(f"Morgan radius 2 covers local patterns up to two bonds away. **{e.bits} of 2,048** original binary positions are occupied. The selected model uses {REPS[rep].lower()} inputs.")


def chemistry(e,rep,stats,plot):
    section(2,"Chemical familiarity")
    s,t=e.selected,e.training
    closest=t.index[t.similarity==s.similarity].tolist()
    matches=t.index.intersection(e.duplicates[rep])
    left,right=st.columns([1.1,1],gap="large")
    with left:
        fig=go.Figure(go.Histogram(x=t.similarity,xbins=dict(start=0,end=1.05,size=.05),
                     marker_color=CHARCOAL,hovertemplate="%{x} · %{y} training compounds<extra></extra>"))
        fig.add_vline(x=s.similarity,line_color=PURPLE,line_width=3)
        fig.update_layout(bargap=.12)
        fig.update_xaxes(title="Binary Morgan similarity to the selected compound",range=[0,1.02])
        fig.update_yaxes(title="Training compounds",rangemode="tozero")
        plot(fig,218,False)
        st.caption(f"All {len(t)} training compounds in this fold. Purple marks the maximum. Tanimoto similarity divides shared on-bits by all positions on in either molecule.")
    with right:
        stats(("Nearest similarity",f"{s.similarity:.4f}"),("Same scaffold",f"{t.same_scaffold.sum()} / {len(t)}"),
              ("Identical inputs",str(len(matches))))
        st.write("**Nearest training ID"+("s" if len(closest)>1 else "")+"** · "+", ".join(closest))
        st.write("The forest saw this framework in training." if t.same_scaffold.any() else
                 "This exact framework was absent from training. Smaller chemical features can still be familiar.")
        st.caption("The similarity reference stays binary across models. Identical inputs use the selected representation. Neither measure gives the probability of a correct prediction.")
    with st.expander("Inspect the training neighbours and scaffold matches"):
        st.dataframe(t.reset_index().rename(columns={K:"Training ID","similarity":"Similarity",
            "same_scaffold":"Same scaffold","scaffold":"Scaffold SMILES"}),hide_index=True,width="stretch",height=255)


def performance(e,rep,plot,table):
    section(3,"Model evaluation evidence")
    st.write("How did this forest compare with guessing the training average log MIC for every test compound?")
    rows=[]
    for arm,label in DESIGNS.items():
        for key,name in [(rep,REPS[rep]+" forest"),("mean","Training mean")]:
            x=e.scores.loc[(arm,key)]
            rows.append({"Evaluation":label,"Method":name,**{
                label:f"{x[k]:.4f} ± {x[k+'_sd']:.4f}" for k,label in
                [("MAE","MAE"),("RMSE","RMSE"),("R2","R²")]}})
    table(pd.DataFrame(rows))
    st.caption("This assay only · mean ± sample standard deviation over ten repeats. MAE averages absolute log errors. RMSE gives larger misses more weight. Lower is better for both. Higher R² is better, with zero matching a constant guess at the observed mean and negative values doing worse.")
    s=e.selected
    repeats=csv("repeat_results")
    repeats=repeats[(repeats[A]==s[A]) & repeats.representation.isin([rep,"mean"])]
    left,right=st.columns([1.35,1],gap="large")
    with left:
        fig=go.Figure()
        for arm,color in zip(DESIGNS,[CHARCOAL,PURPLE]):
            for key,style in [(rep,"solid"),("mean","dot")]:
                z=repeats[(repeats.design==arm)&(repeats.representation==key)].sort_values("repeat")
                fig.add_scatter(x=z["repeat"],y=z.MAE,mode="lines+markers",
                    name=arm.title()+(" forest" if key==rep else " mean"),
                    line=dict(color=color,dash=style),marker_size=5)
        fig.update_xaxes(title="Repeat",dtick=1)
        fig.update_yaxes(title="MAE · log₁₀ MIC")
        plot(fig,237)
    with right:
        st.write("**What changes when we hold out whole frameworks?**")
        st.write("Random grouping keeps identical binary inputs together but can share frameworks. Scaffold testing holds out whole frameworks, making it more relevant for a new chemical core.")
        st.caption("Each repeat pools all test folds before scoring. The repeats reuse compounds. Their spread describes model and split variation. It cannot predict this compound’s personal error.")


def sensitivity(e,rep,table,note):
    section(4,"Representation sensitivity")
    s=e.selected
    v=e.variants
    rows=[]
    for key,label in REPS.items():
        x=v.loc[key]
        rows.append({"Morgan input":label,"Other identical IDs":len(e.duplicates[key]),
                     "Predicted MIC":f"{x.pred_MIC:.5g}","Absolute error":f"{x.abs_error:.5f}",
                     "Assay MAE":f"{e.scores.loc[(s.design,key),'MAE']:.4f}"})
    table(pd.DataFrame(rows))
    st.caption(f"{DESIGNS[s.design]} · same compound, training IDs and test fold. MIC in µg/mL. Error and ten-repeat assay MAE in log₁₀ units. Matching vectors are counted among other IDs in this assay, including test IDs.")
    binary=e.duplicates["binary"]
    if binary:
        note(f"<b>Binary collision {s.collision}</b> · "+", ".join(binary)+
             " share this compound’s binary input. The fixed binary forest must give them the same estimate. Counting repeated patterns separates these structures.")
    else:
        st.write("No other compound in this assay has the same binary vector. Counts can still change how repeated patterns influence a prediction.")
    delta=v.at["count","abs_error"]-v.at["binary","abs_error"]
    change=("smaller" if delta<0 else "larger")
    st.write((f"Counting changed this saved absolute error by **{abs(delta):.5g} log units** ({change} than binary)." if delta else
              "Binary and count gave the same absolute error here.")+
             " Chiral versions also encode recorded spatial arrangements. Distinct inputs allow different predictions without guaranteeing improvement.")


def experimental(e,stats,table):
    section(5,"Experimental context")
    s,m=e.selected,e.meta
    stats(("Source records",m.records),("Bounded results",m.censored),
          ("Modelled compounds",m.strict),("Modelled scaffolds",m.strict_scaffolds))
    strain=m.strain if pd.notna(m.strain) else f"{m.strain_hint} (from assay description)"
    st.write(f"**{s[A]}** · {strain} · {m.journal}, {int(m.year)} · {m.first_document}")
    st.caption(m.description)
    st.write("The original NTUH4722 dataset has only 104 compounds. It is included in the five-assay experiment, which has 315 assay–compound records for 308 IDs. Each forest learned from one assay. Only exact MICs were included, so excluding bounds may affect the activity range.")
    st.caption("A different isolate, protocol or endpoint can change a measurement. Reusing an ID or isolate name does not make studies interchangeable.")
    manifest=csv("feature_manifest")
    other=manifest[(manifest[K]==s[K])&(manifest[A]!=s[A])]
    iso=isolate_data()
    if len(other) or s[K] in iso.index:
        with st.expander("Other recorded measurements for this ID · kept separate"):
            if len(other):
                table(pd.DataFrame({"Other panel assay":other[A],"Isolate and year":other[A].map(ASSAYS),
                                     "Measured MIC (µg/mL)":other.standard_value}))
            if s[K] in iso.index:
                st.write("Three-isolate comparison · document CHEMBL6121016 · measured MIC in µg/mL")
                table(iso.loc[[s[K]]])
                st.caption("ATCC 43300 here is the same 2025 measurement included in the panel. Fold range divides the largest MIC by the smallest.")


def empirical(e,stats,plot,table):
    section(6,"Comparable prediction errors")
    s,p=e.selected,e.peers
    st.write(f"**{len(p)} of {s.test_n-1} other test compounds** had nearest-training similarity in **{s.band}**, the same band as {s[K]}. Each was scored once by the same fitted forest.")
    st.caption("The ReMed bands are [0, 0.3), [0.3, 0.5), [0.5, 0.7) and [0.7, 1]. Each includes its lower bound. Matching familiarity does not mean these compounds resemble each other. Cutoffs are descriptive.")
    if p.empty:
        st.info("No other compound meets these criteria. No error estimates or examples are available for this comparison. The band has not been widened.")
        return
    x=p.abs_error
    stats(("Median error",f"{x.median():.5f}"),("Mean error",f"{x.mean():.5f}"),
          ("Minimum",f"{x.min():.5f}"),("Maximum",f"{x.max():.5f}"))
    if len(p)==1:
        st.caption("One observation only. The mean, median and both extremes all describe that single miss.")
    else:
        fig=go.Figure(go.Scatter(x=x,y=list(range(1,len(x)+1)),text=p[K],
            mode="markers",marker=dict(size=10,color=CHARCOAL),hovertemplate="%{text}<br>Error %{x:.5f}<extra></extra>"))
        fig.add_vline(x=s.abs_error,line_color=PURPLE,line_dash="dot")
        fig.update_xaxes(title="Absolute error · log₁₀ MIC",range=[0,max(.001,s.abs_error,x.max())*1.05])
        fig.update_yaxes(title="Rank",dtick=max(1,len(x)//5))
        plot(fig,211,False)
        st.caption("Each dot represents one matched test compound ordered by error. The purple line marks the selected compound, excluded from the statistics.")
    rows=p.iloc[[0,-1] if len(p)>1 else [0]]
    def format_cases(z):
        return z[[K,"similarity","standard_value","pred_MIC","abs_error"]].rename(columns={
            K:"Compound","similarity":"Nearest similarity","standard_value":"Measured MIC",
            "pred_MIC":"Predicted MIC","abs_error":"Log error"}).assign(**{
                "Predicted MIC":z.pred_MIC.map(lambda v:f"{v:.5g}"),
                "Log error":z.abs_error.map(lambda v:f"{v:.5f}")})
    st.write("**Smallest and largest observed misses** · MIC in µg/mL" if len(p)>1 else "**Only matched observation** · MIC in µg/mL")
    table(format_cases(rows))
    st.caption("These are historical errors. Small groups and related chemical series can distort the summary. The observed range is not an interval for a future prediction.")
    if len(p)>2:
        with st.expander("All comparable compounds"):
            table(format_cases(p))


def provenance(e,table):
    s=e.selected
    if s[A]=="CHEMBL1640440":
        with st.expander("Separate historical check · original 104-compound study"):
            z=csv("predictions","final_analysis")
            z=z[(z[K]==s[K])&(z.method==DESIGNS[s.design])]
            st.write(f"{len(z)} test appearances for this ID among 50 {DESIGNS[s.design].lower()} holdouts. The original binary forest used different partitions. These rows are excluded from the report statistics.")
            table(z[["seed","similarity","observed_MIC","RF_MIC","RF_abs_error"]].rename(columns={
                "seed":"Seed","similarity":"Nearest similarity","observed_MIC":"Measured MIC",
                "RF_MIC":"Predicted MIC","RF_abs_error":"Absolute log error"}))
    with st.expander("Source files and calculation notes"):
        st.markdown("""
- **Experiment** · `representation_experiment/` — `prediction_results.csv`, `feature_manifest.csv`, `fold_memberships.csv`, `repeat_results.csv` and `representation_summary.csv`.
- **Chemistry** · `data/mrsa_fingerprints.npz` and `expansion_audit/structure_checks.csv`. Exact vector matches use the saved fingerprint digests. The nearest score uses all other folds of this repeat in the same assay and design.
- **Measurements** · `expansion_audit/assay_summary.csv` and the experiment manifest. Additional comparisons where applicable use `data/three_strain_mic_comparison.csv`, `modelling/three_strain_compound_analysis.csv` and `final_analysis/predictions.csv`.
- **Error** · absolute value of log₁₀(predicted MIC ÷ measured MIC). A log error near 0.301 means a twofold difference. Displayed values are rounded after calculation.
""")


def peer_context(p):
    """Keep the original matching rule. Describe support and single-ID sensitivity."""
    n=len(p)
    if not n:
        return "No other test compound matched. A historical error summary is unavailable."
    if n==1:
        return "One matched observation cannot show how errors vary. Its error alone is not a typical miss."
    x=p.abs_error.to_numpy()
    cores=p.scaffold.nunique()
    text=(f"{n} matched IDs cover {cores} distinct "+("scaffold. " if cores==1 else "scaffolds. ")+
          "They share a fitted model and may be chemically related. ")
    if cores==1:
        text+="All peers share one framework. "
    if p.binary_group.nunique()<n:
        text+="Some peers also share identical binary fingerprints. "
    if n<=3:
        import statistics
        medians=[statistics.median([v for j,v in enumerate(x) if i!=j]) for i in range(n)]
        text+=(f"With only {n} peers, omitting one at a time gives medians from "
               f"{min(medians):.5f} to {max(medians):.5f} log units. This is a sensitivity check, not a prediction interval.")
    return text


def conclusion(e,rep,note):
    s=e.selected
    base=e.variants.loc["mean"]
    model=e.scores.loc[("scaffold",rep)]
    ref=e.scores.loc[("scaffold","mean"),"MAE"]
    diff=model.MAE-ref
    seen=e.training.same_scaffold.sum()
    section(7,"What the evidence supports")
    st.write("**Selected compound · one test prediction**")
    st.write(f"**{s[K]} was held out.** Its measurement was available for checking the saved estimate. The forest used {s.train_n} other training compounds. "+
             (f"None shared its {REPS[rep].lower()} fingerprint." if not set(e.duplicates[rep]).intersection(e.training.index) else
              "An identical fingerprint was present in training."))
    st.write(f"The training-mean prediction for this fold was **{base.pred_MIC:.5g} µg/mL**. Its log error was **{base.abs_error:.5f}**, compared with **{s.abs_error:.5f}** for the forest.")
    st.write("**Model · this assay across ten scaffold repeats**")
    st.write(f"For {REPS[rep].lower()} inputs, scaffold MAE was **{model.MAE:.5f}** versus **{ref:.5f}** for the training mean (difference {diff:+.5f}). Mean R² was **{model.R2:.4f}**. These averages describe repeated fits, not this compound’s expected error.")
    caution=[]
    if diff>=0:
        caution.append("The forest did not beat the training mean on scaffold MAE.")
    if model.R2<0:
        caution.append("Negative average R² means the model did worse on squared error than guessing the observed mean of the scored set. This comparison uses a different reference from the training mean.")
    if caution:
        note(" ".join(caution)+" A close individual estimate cannot establish reliable performance on new frameworks.")
    st.write("**Historical comparisons · same fitted forest**")
    st.write(peer_context(e.peers))
    section(8,"Reasons for caution and missing evidence")
    st.write((f"Training included {seen} compounds with the same framework, so this run cannot establish performance on a new framework." if seen else
              "The model had no training example with this framework. Even a close fingerprint match may hide differences that affect activity."))
    if e.duplicates[rep]:
        st.write("Another assay member has identical model inputs. This encoding cannot separate their responses.")
    st.write("**Unavailable evidence** · No calibrated individual error interval, independent laboratory validation or estimate of measurement repeatability is available from these results. Repeated splits reuse the same chemistry.")
    section(9,"Recommended next validation steps")
    st.markdown("1. Check the structure, units and activity record against the source publication. Review repeated measurements if available.\n"
                "2. Keep the model and analysis rules fixed, then check performance on independently collected, comparable data with new chemical frameworks.\n"
                "3. Evaluate each isolate and study separately before drawing conclusions about transfer.")
    direction="above" if s.pred_MIC>s.standard_value else "below" if s.pred_MIC<s.standard_value else "equal to"
    comparison=("closer to the measurement than" if s.abs_error<base.abs_error else
                "further from the measurement than" if s.abs_error>base.abs_error else
                "the same distance from the measurement as")
    note(f"<b>In plain English</b><br>For {s[K]}, the model estimated <b>{s.pred_MIC:.5g} µg/mL</b>, {direction} the measured <b>{s.standard_value:g} µg/mL</b>. "
         f"On the log scale it was {comparison} a simple training-average guess. "+
         ("On new frameworks this model did not beat the simple guess on average absolute error. " if diff>=0 else
          "The model reduced average absolute error on new frameworks but struggled with larger misses. " if model.R2<0 else
          "An average advantage on unseen scaffolds does not guarantee a close estimate. ")+
         ("There are no matched examples. " if e.peers.empty else
          "The matched set is too small to characterise typical performance. " if len(e.peers)<=3 else
          f"Among {len(e.peers)} past examples, the median of the individual error factors was {(10**e.peers.abs_error).median():.4g}×. ")+
         "These results cannot tell us how close a new prediction will be or whether a compound works in patients.")


def render(note,stats,plot,table):
    st.html("<style>"+Path(__file__).with_name("reliability.css").read_text(encoding="utf8")+"</style>")
    aid,uid,design,rep,run=controls()
    try:
        e=assess(assay_data(aid),uid,design,run,rep)
    except (ValueError, KeyError, FileNotFoundError) as exc:
        st.error(f"Cannot verify the data for this report. {exc}")
        return
    profile(e,rep)
    chemistry(e,rep,stats,plot)
    performance(e,rep,plot,table)
    sensitivity(e,rep,table,note)
    experimental(e,stats,table)
    empirical(e,stats,plot,table)
    provenance(e,table)
    conclusion(e,rep,note)
