from pathlib import Path
import streamlit as st
import pandas as pd
import numpy as np
import plotly.graph_objects as go
from evidence import A,K,ASSAYS,REPS,DESIGNS,ISOLATES,csv,isolate_data,vector,draw,source,examples,show_view

st.set_page_config(page_title="ReMed · Learning lab",layout="wide",initial_sidebar_state="collapsed")
from exhibition.visuals import CHARCOAL, PURPLE, SOFT, plot, masthead
MET={"MAE":"MAE","RMSE":"RMSE","R2":"R²"}
masthead("LEARNING LAB &nbsp; / &nbsp; 2.0", Path(__file__).with_name("style.css"))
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




PAGES=['Start here','Molecules','Teach AI','Experiment','Errors','Fingerprints','Biology','Findings']
with st.container(key='nav'):
    page=st.radio('Chapter',PAGES,horizontal=True,width='stretch',label_visibility='collapsed',key='page')
idx=PAGES.index(page)
if st.session_state.pop('jump',False):
    st.html('<script>document.querySelector("section.stMain")?.scrollTo(0,0)</script>',unsafe_allow_javascript=True)

def jump(i):
    st.session_state.page=PAGES[i]
    st.session_state.jump=True

def intro(question,sub):
    st.html(f'<div class="eyebrow">CHAPTER &nbsp; 0{idx+1} / 08 &nbsp; · &nbsp; {page.upper()}</div><div class="heading" role="heading" aria-level="1">{question}</div><div class="lede">{sub}</div>')

def flow(*steps):
    st.html('<div class="flow">'+''.join(f'<div><strong>{i:02} &nbsp;→</strong>{v}</div>' for i,v in enumerate(steps,1))+'</div>')

def quiz(question,answers,correct,why):
    with st.container(border=False):
        choice=st.radio(question,answers,index=None,horizontal=True,key='quiz'+str(idx))
        if choice:
            note(('<b>Correct.</b> ' if choice==answers[correct] else '<b>Look again.</b> ')+why)

def molecule(uid,mode='Full molecule',position=None):
    pic=draw(uid,mode,position)
    if pic:
        st.image(pic,width='stretch')
    else:
        st.caption('No ring framework recorded.')

def start():
    intro('When should we trust an AI prediction?',
          'ReMed asks how much the data we give a computer and the way we test it change how reliable its predictions look.')
    l,r=st.columns([1.13,1],gap="large")
    with l:
        title('Why look again at existing drugs?')
        st.write('Bacteria can develop resistance, so an antibiotic that once worked may stop working. MRSA is a type of Staphylococcus aureus resistant to several antibiotics.')
        st.write('**Drug repurposing** means looking for a new use for an existing medicine. Artificial intelligence (AI) could help researchers decide what to investigate first by spotting patterns in past tests.')
        note('ReMed checked predictions against existing laboratory records from ChEMBL, a database of chemicals and their effects. The compounds include research molecules. This study did not establish a treatment.')
    with r,st.container(border=False):
        title('One real test case')
        u='CHEMBL1630402'
        molecule(u)
        st.caption(u+' · NTUH4722 · separate prediction study')
        reveal=st.toggle('Reveal the laboratory result')
        t=csv('predictions','final_analysis')
        t=t[(t[K]==u)&(t.seed==84)&(t.method==DESIGNS['scaffold'])].iloc[0]
        st.write('How much compound stopped visible growth? Units are micrograms per millilitre (µg/mL).')
        stats(('AI estimate',f'{t.RF_MIC:.3f}'),('Measured',f'{t.observed_MIC:g}' if reveal else '?'))
        if reveal:
            st.caption(f'The estimate was {t.RF_MIC/t.observed_MIC:.1f} times the measurement. Explore this case in Errors.')
    flow('Read the molecule','Learn from measurements','Hide some answers','Check the predictions')
    quiz('What would give the fairest check?', ['Ask about examples already studied','Hide some examples until testing'],1,
         'Hiding examples tests whether the model can use what it learned on other molecules.')

def molecules():
    intro('How does a computer see a molecule?',
          'A molecule is a group of atoms joined by bonds. In these drawings, lines show bonds and unlabelled corners usually mark carbon atoms. Each ChEMBL code identifies a compound.')
    flow('Structure · atoms and bonds','SMILES · structure as text','Morgan fingerprint · local patterns as numbers')
    st.write('A **Morgan fingerprint** looks around each atom, here up to two bonds away. It assigns patterns to 2,048 numbered positions. Binary records presence (0 or 1). Counts record how often patterns land there.')
    st.caption('A scaffold is the central framework of rings and their connecting chains. Switch to the scaffold to see what remains after side branches are removed.')
    ids=sorted(source().index)
    l,r=st.columns(2,gap="large")
    with l: u=st.selectbox('Compound A',ids,index=ids.index('CHEMBL3769986'))
    with r: v=st.selectbox('Compound B',ids,index=ids.index('CHEMBL3771082'))
    mode=st.radio('View',['Full molecule','Scaffold only','Locate a pattern'],horizontal=True)
    counts=[vector(x,'count') for x in [u,v]]
    a,b=counts
    pos=None
    positions=sorted(map(int,np.flatnonzero(a+b)),key=lambda i:-abs(a[i]-b[i]))
    if mode=='Locate a pattern':
        pos=st.selectbox('Fingerprint position · largest count differences first',positions,format_func=lambda i:f'Position {i}   ·   A × {a[i]}    /    B × {b[i]}')
        st.caption('Purple highlights all neighbourhoods assigned to this position. Different patterns can map to the same position.')
    for col,x,c in zip(st.columns(2),[u,v],counts):
        with col,st.container(border=False):
            molecule(x,mode,pos)
            with st.expander('Read the full SMILES string'):
                st.write('SMILES spells out atoms and connections. Parentheses introduce branches and matching numbers close rings.')
                st.code(source().loc[x,'canonical_smiles'],language=None,wrap_lines=True)
            st.caption(f'Full fingerprint · {np.count_nonzero(c)} occupied positions · darker purple means more occurrences')
            st.html('<div class="bits">'+''.join('<i title="Position %d · %d" style="background:%s"></i>'%(i,n,('#F1ECF5','#C9B9DE','#9777BB','#48245F')[min(n,3)]) for i,n in enumerate(c))+'</div>')
    d=int(((a>0)!=(b>0)).sum())
    note(f'<b>{d} binary positions differ · {(a!=b).sum()} count positions differ.</b> '+('Choose two different IDs.' if u==v else 'The binary fingerprint loses the difference between these molecules.' if not d else 'A binary model can see differences between these inputs.'))
    with st.expander('Inspect the numbers · occupied positions'):
        table(pd.DataFrame({'Position':positions,'A binary':(a[positions]>0).astype(int),'B binary':(b[positions]>0).astype(int),'A count':a[positions],'B count':b[positions]}))
    quiz('A pattern occurs six times. What does its binary position store?', ['1','6'],0,'Binary asks only whether the pattern is present. A count can preserve repetitions.')

def teach():
    intro('How does a forest learn a number?',
          'An assay is a laboratory test. Its minimum inhibitory concentration (MIC) is the lowest tested concentration that prevents visible bacterial growth. Predicting a number like MIC is called regression.')
    flow('Read fingerprints','Pair with MIC','Learn patterns','Hide a molecule','Predict MIC','Check the error')
    st.write('The **training set** supplies examples with answers. A decision tree asks a series of questions about their fingerprints and averages answers in each final group. A **random forest** averages many trees built with different samples and feature choices. ReMed used 300 trees.')
    st.write('MIC spans a wide range. We use **log₁₀**, the power of ten that gives the MIC. Each tenfold increase adds one step. The forest averages on this scale, then raises ten to its answer.')
    z=csv('prediction_results')
    z=z[(z[A]=='CHEMBL1640440')&(z.design=='random')&(z.repeat==1)&(z.representation=='binary')]
    train=z[z.fold!=1]
    test=z[z.fold==1].set_index(K)
    l,r=st.columns(2,gap="large")
    with l,st.container(border=False):
        title('Teaching simulation · one question')
        st.caption('Real training measurements · adjustable rule only. This is not a fitted tree or a ReMed prediction.')
        sizes=train[K].map(lambda x:int(vector(x,'binary').sum()))
        cut=st.slider('Split by number of occupied positions',int(sizes.min()),int(sizes.max())-1,int(sizes.median()))
        groups=sizes>cut
        means=train.groupby(groups).log_MIC.mean()
        stats(*[(f'{symbol} {cut} · {sum(groups==g)} examples',f'{10**means[g]:.3g} µg/mL') for g,symbol in [(False,'≤'),(True,'>')]])
        st.caption('Each branch shows its average log MIC converted back to concentration. Move the threshold to regroup the examples.')
    with r,st.container(border=False):
        title('Test on a hidden molecule')
        st.caption('Test set means examples the model did not learn from. NTUH4722 · random groups · repeat 1 · test group 1.')
        u=st.selectbox('Test compound',test.index)
        n=vector(u,'binary').sum()
        t=test.loc[u]
        st.write(f'{n} occupied positions → **{"above" if n>cut else "at or below"} {cut}**')
        note(f'Simulated estimate <b>{10**means[n>cut]:.3g} µg/mL</b>')
        if st.toggle('Reveal the real forest and measurement'):
            stats(('Saved forest · µg/mL',f'{t.pred_MIC:.4g}'),('Measured · µg/mL',f'{t.standard_value:g}'))
            st.caption(f'Absolute error is the distance between answer and measurement on the log scale. Here it is {t.abs_error:.4f} log₁₀ units.')
    quiz('Which answers should the forest see while learning?', ['Training only','Training and test'],0,'Using test answers to learn would give away information intended for the final check.')


def panel():
    return csv('representation_summary')

def experiment():
    intro('What counts as an unseen molecule?',
          'A scaffold is the central chemical framework. A model might recognise that framework in a new compound. How much does that familiarity help? Each assay is a separate laboratory test, modelled on its own.')
    l,r=st.columns(2,gap="large")
    with l: aid=assay('test_a')
    with r: arm=select('How should we divide the compounds?',DESIGNS,'test_d')
    note('<b>Random compound groups.</b> IDs with identical binary fingerprints stay together. Close relatives can land on opposite sides, making a familiar pattern easier to recognise.' if arm=='random' else '<b>Scaffold-independent.</b> Entire frameworks stay together. The test asks about unseen frameworks, although other features can still be familiar.')
    z=csv('fold_memberships')
    z=z[(z[A]==aid)&(z.design==arm)].fillna({'scaffold':''})
    with st.container(border=False):
        title('Rebuild a real split')
        st.caption('Each repeat divides compounds into groups called folds. One fold takes a turn as the test set. The rest supply the training examples. Switch designs to compare the same number of test places.')
        l,r=st.columns([1,2],gap="large")
        with l:
            rep=st.select_slider('Repeat',sorted(z.repeat.unique().tolist()))
            f=st.radio('Test fold',sorted(z.fold.unique().tolist()),horizontal=True)
        z=z[z.repeat==rep].sort_values(['scaffold',K])
        test=z.fold==f
        shared=set(z[test].scaffold)&set(z[~test].scaffold)
        with r:
            st.caption('One square per compound, ordered by framework. Hover to identify it.')
            colors=[PURPLE if x.fold==f else SOFT if x.scaffold in shared else CHARCOAL for x in z.itertuples()]
            st.html('<div class="split">'+''.join(f'<i style="background:{c}" title="{u} · {role}"></i>' for c,u,role in zip(colors,z[K],np.where(test,'Test','Training')))+'</div>')
            st.html(f'<small><b style="color:{CHARCOAL}">■ Training ({sum(~test)})</b> including <b style="color:#806696">■ lavender relatives</b> sharing a test framework &nbsp; · &nbsp; <b style="color:{PURPLE}">■ Test ({sum(test)})</b></small>')
            st.write(f'**{len(shared)}** of **{z[test].scaffold.nunique()}** test frameworks also appear in training.')
        with st.expander('Check compound assignments'):
            table(pd.DataFrame({'Compound':z[K],'Set':np.where(test,'Test','Training'),'Framework in both':z.scaffold.isin(shared),'Scaffold SMILES':z.scaffold}))
    title('Did the forest beat a simple guess?')
    st.write('The **training mean** guesses the same number for every test compound in a fold, the average log MIC of its training examples. Compare this baseline with the binary fingerprint forest.')
    metric=select('Choose a score',{'MAE':'MAE · mean absolute error','RMSE':'RMSE · root mean squared error','R2':'R² · coefficient of determination'},'score')
    note({'MAE':'Average distance between predicted and observed log MIC. Lower is better. A distance of 0.30 corresponds to about a twofold miss.',
          'RMSE':'Square each log error, average, then take the square root. Large misses matter more. Lower is better.',
          'R2':'1 means perfect agreement. Zero matches the error from guessing the observed average of the scored set, using squared errors. Negative is worse. Higher is better. The training mean can differ from that reference.'}[metric])
    s=panel()
    s=s[s.representation.isin(['binary','mean'])].copy()
    runs=csv('repeat_results')
    runs=runs[(runs[A]==aid)&runs.representation.isin(['mean','binary'])]
    l,r=st.columns(2,gap="large")
    with l:
        title('Five assays · binary forest')
        fig=go.Figure()
        for d,c in zip(DESIGNS,[CHARCOAL,PURPLE]):
            y=s[(s.design==d)&(s.representation=='binary')].set_index(A).loc[list(ASSAYS),metric]
            fig.add_bar(name=DESIGNS[d],x=y.values,y=list(ASSAYS.values()),orientation='h',marker_color=c,hovertemplate='%{y} · %{x:.4f}<extra>%{fullData.name}</extra>')
        fig.update_yaxes(autorange='reversed')
        fig.update_xaxes(title=MET[metric])
        plot(fig)
    with r:
        title(ASSAYS[aid]+' · ten repeats')
        fig=go.Figure()
        for d,c in zip(DESIGNS,[CHARCOAL,PURPLE]):
            for k in ['binary','mean']:
                q=runs[(runs.design==d)&(runs.representation==k)].sort_values('repeat')
                fig.add_scatter(x=q.repeat,y=q[metric],mode='lines+markers',name=d.title()+(' mean' if k=='mean' else ' forest'),line=dict(color=c,dash='dot' if k=='mean' else 'solid'))
        fig.update_xaxes(title='Repeat',dtick=1)
        fig.update_yaxes(title=MET[metric])
        plot(fig)
    t=s[s[A]==aid].copy()
    t['Design']=t.design.map(DESIGNS)
    t['Method']=t.representation.map({'binary':'Forest','mean':'Training mean'})
    table(t[['Design','Method','MAE','RMSE','R2',metric+'_sd']].rename(columns={'R2':'R²',metric+'_sd':MET[metric]+' spread (SD)'}))
    st.caption('Scores combine all test folds within each repeat, then average ten repeats. Spread is the standard deviation across repeats. These reuse compounds. MAE and RMSE use log₁₀ MIC units. R² has no units.')
    scores=s[(s[A]==aid)&(s.representation=='binary')].set_index('design')[metric]
    baseline=s[(s[A]==aid)&(s.design=='scaffold')&(s.representation=='mean')][metric].item()
    note(f"{ASSAYS[aid]} · binary forest {MET[metric]} changed from <b>{scores.random:.4f}</b> with random groups to <b>{scores.scaffold:.4f}</b> on unseen scaffolds. The scaffold training-mean baseline scored <b>{baseline:.4f}</b>.")
    quiz('Which test rules out seeing the same scaffold during training?',list(DESIGNS.values()),1,'Only scaffold-independent evaluation holds whole frameworks aside. Neither design tests a new laboratory.')

def errors():
    intro('Does a close match guarantee a good prediction?',
          'Look for the closest training molecule. Its similarity score is the fraction of occupied binary positions the two fingerprints share out of all positions occupied by either one. A score of 1 means matching fingerprints.')
    st.caption('Separate NTUH4722 analysis · 50 splits per design · random rows or whole scaffolds held out. Each seed identifies one saved run. MIC is the concentration that stopped visible growth.')
    d=design('error_d')
    p=csv('predictions','final_analysis')
    p=p[p.method==DESIGNS[d]]
    e=examples(p)
    labels=['High similarity · large miss','Low similarity · close estimate','Largest miss','Second largest miss','Explore any compound']
    pick=st.selectbox('Open a recorded example',labels)
    if pick==labels[-1]:
        l,r=st.columns(2,gap="large")
        with l: uid=st.selectbox('Test compound',sorted(p[K].unique()))
        q=p[p[K]==uid]
        with r: seed=st.selectbox('Available seed',sorted(q.seed.unique().tolist()))
        t=q[q.seed==seed].iloc[0]
    else:
        t=e.iloc[labels.index(pick)]
    l,r=st.columns(2,gap="large")
    for col,u,label in [(l,t[K],'Test compound'),(r,t.nearest_ID,'Closest training example')]:
        with col,st.container(border=False):
            title(label)
            molecule(u)
            st.caption(u+' · seed '+str(t.seed))
    stats(('Measured MIC · µg/mL',f'{t.observed_MIC:g}'),('Saved prediction · µg/mL',f'{t.RF_MIC:.5g}'),('Absolute log₁₀ error',f'{t.RF_abs_error:.5f}'),('Nearest similarity',f'{t.similarity:.3f}'))
    note(f'The larger value is <b>{10**t.RF_abs_error:.5g}×</b> the smaller one. Absolute log error measures this gap on a scale where one step means a factor of ten.')
    title('Compare exceptions with the full set')
    l,r=st.columns([1.2,1],gap="large")
    with l:
        fig=go.Figure(go.Scatter(x=p.similarity,y=p.RF_abs_error,mode='markers',text=p[K],marker=dict(color=CHARCOAL,opacity=.24,size=6),hovertemplate='%{text} · %{x:.3f} / %{y:.4f}<extra></extra>'))
        fig.add_scatter(x=[t.similarity],y=[t.RF_abs_error],mode='markers',marker=dict(color=PURPLE,size=14,line=dict(width=2,color='white')))
        fig.update_xaxes(title='Nearest training similarity')
        fig.update_yaxes(title='Absolute log₁₀ error')
        plot(fig,285,False)
        st.caption('One dot per test appearance. Purple marks your selection. Compounds appear repeatedly.')
    with r:
        for label,(_,row) in zip(labels,e.head(2).iterrows()):
            title(label)
            st.write(f"{row[K]} · seed {row.seed} · similarity **{row.similarity:.3f}**")
            st.caption(f"Measured {row.observed_MIC:g} vs predicted {row.RF_MIC:.5g} µg/mL · absolute log error {row.RF_abs_error:.5f}")
        st.caption('Selected extremes at similarity ≥ 0.7 and below 0.5. Lower similarity tended to bring larger errors on average, but similar structures can differ in activity.')
    quiz('Is 0.8 similarity an 80% chance of being right?', ['Yes','No'],1,'It measures shared fingerprint features. It has no direct interpretation as a probability of success.')


def prints():
    intro('What if two molecules look identical to the model?',
          'A fingerprint collision happens when different molecules produce exactly the same list of numbers. A fixed forest given only that list must follow the same branches and give the same answer.')
    st.write('Binary records presence. Count keeps repetitions. The **chiral** versions also consider recorded spatial arrangements, such as mirror-image differences. They cannot recover missing spatial information.')
    l,m,r=st.columns(3)
    with l: group=st.selectbox('Binary collision group',['G1','G2','G3','G4'])
    with m: key=select('Representation',REPS,'rep')
    with r: d=design('rep_d')
    z=csv('source_check')
    if not z.standard_relation.eq('=').all() or not z.standard_units.eq('ug.mL-1').all():
        raise ValueError('Check collision measurement units')
    z=z[z.collision==group].sort_values('standard_value')
    aid=z[A].iloc[0]
    st.caption(ASSAYS[aid]+' · '+aid+' · measured MIC in µg/mL. Choose a pair from this group.')
    ids=z[K].tolist()
    pair=[]
    for i,col in enumerate(st.columns(2)):
        with col,st.container(border=False):
            opts=ids if not i else [u for u in ids if u!=pair[0]]
            u=st.selectbox('Compound '+('A' if not i else 'B'),opts,index=len(opts)-1 if i else 0)
            pair.append(u)
            molecule(u)
            st.caption(f"Measured MIC · {z.loc[z[K]==u,'standard_value'].item():g} µg/mL")
    a,b=[vector(u,key) for u in pair]
    dif=np.flatnonzero(a!=b)
    note(f'<b>{len(dif)} of 2,048 positions differ.</b> '+('These inputs can be told apart. The forest may still predict the same value.' if len(dif) else 'Repeated chain segments can add more of a pattern without adding a new one. Switch to Count to see what the presence flags lost.'))
    if len(dif):
        table(pd.DataFrame({'Position':dif,'A':a[dif],'B':b[dif]}))
    title('Did the predictions change?')
    rep=st.select_slider('Saved repeat',list(range(1,11)))
    p=csv('prediction_results')
    p=p[(p.design==d)&(p.repeat==rep)&(p.collision==group)&(p.representation==key)]
    table(p[[K,'fold','standard_value','pred_MIC','abs_error']].rename(columns={K:'Compound','fold':'Test fold','standard_value':'Measured MIC','pred_MIC':'Predicted MIC','abs_error':'Absolute log error'}))
    st.caption('All members of this group were tested together. Their shared binary input can hide different MICs. A measurement can also be the same for different structures.')
    title('Across all five assays')
    comp=csv('fingerprint_comparison')
    c=comp[comp.scope=='panel'].set_index('representation').loc[list(REPS)]
    s=panel()
    y=s[s.design==d].groupby('representation').MAE.mean()
    c['Mean MAE']=y
    c['Encoding']=c.index.map(REPS)
    table(c[['Encoding','unique_vectors','collision_groups','affected_IDs','Mean MAE']].rename(columns={'unique_vectors':'Distinct inputs','collision_groups':'Groups','affected_IDs':'IDs affected'}))
    st.caption('308 distinct compounds. MAE is the average absolute distance on the log MIC scale. Lower is better. Each assay has equal weight.')
    t=s[s.design==d].pivot(index=A,columns='representation',values='MAE').loc[list(ASSAYS),list(REPS)]
    t['Change']=t[key]-t.binary
    t.index=t.index.map(ASSAYS)
    table(t.rename(columns=REPS).rename_axis('Assay').reset_index())
    st.caption('Change compares '+REPS[key]+' with binary. Negative means smaller error.')
    note(f"{DESIGNS[d]} · average MAE changed from {y.binary:.4f} for binary to {y['count']:.4f} for count. We cannot attribute the change solely to resolving collisions.")
    quiz('Which change separated all 308 inputs here?', ['Chirality alone','Counting patterns'],1,'Counting kept repeated features. Adding chirality to binary fingerprints left all four groups intact.')

def biology():
    intro('Can the same molecule give different measurements?',
          'An isolate is a sample of bacteria collected from a particular source. Even within MRSA, isolates can differ in how they respond. MIC measures how much compound stopped visible growth in the test.')
    x=isolate_data()
    iso=list(ISOLATES.values())
    st.caption('Laboratory measurements only · 54 matched compounds · one study (CHEMBL6121016). A twofold difference means one value is twice the other.')
    l,r=st.columns(2,gap="large")
    with l,st.container(border=False):
        uid=st.selectbox('Compound · largest differences first',x.index.tolist())
        z=x.loc[uid,iso]
        fig=go.Figure(go.Bar(x=iso,y=z,text=[f'{v:g}' for v in z],textposition='outside',marker_color=[CHARCOAL,PURPLE,SOFT],cliponaxis=False))
        fig.update_yaxes(title='Measured MIC (µg/mL)',range=[0,z.max()*1.25])
        plot(fig,240,False)
        note(f'Highest ÷ lowest MIC = {z.max():g} ÷ {z.min():g} = <b>{z.max()/z.min():g}×</b>')
    with r,st.container(border=False):
        title('How common are these differences?')
        bins=x['Fold range'].value_counts().sort_index()
        fig=go.Figure(go.Bar(x=[f'{v:g}×' for v in bins.index],y=bins.values,text=bins.values,marker_color=[PURPLE if v==x.loc[uid,'Fold range'] else CHARCOAL for v in bins.index]))
        fig.update_yaxes(title='Compounds')
        fig.update_xaxes(title='Highest ÷ lowest · selected group in purple')
        plot(fig,267,False)
        note(f"<b>{sum(x['Fold range']>=4)} of {len(x)}</b> differed at least fourfold.")
    title('Compare two isolates at a time')
    tests=csv('strain_statistical_results','data')
    i=select('Paired MIC ratio · first divided by second',{i:ISOLATES[t.strain_1]+' / '+ISOLATES[t.strain_2] for i,t in tests.iterrows()},'pair')
    test=tests.loc[i]
    one,two=ISOLATES[test.strain_1],ISOLATES[test.strain_2]
    ratio=x[one]/x[two]
    stats(('Selected compound',f'{ratio[uid]:g}×'),('Middle ratio · median',f'{test.median_fold_ratio:g}×'),('At least twofold either way',f'{int(test.twofold_or_more)} / {len(x)}'))
    st.caption(f'Each ratio compares the same compound. Above 1 means a higher MIC in {one}. The middle ratio summarises the ordered values. These data cannot separate biological causes from measurement variability.')
    with st.expander('All matched measurements · µg/mL'):
        table(x.assign(Ratio=ratio).rename_axis('Compound').reset_index())
    quiz('If the MIC doubles, how much compound was needed to stop visible growth?', ['Half as much','Twice as much'],1,'A higher MIC means more compound was required under those test conditions.')

def findings():
    intro('What did ReMed discover?',
          'Reliability depends on what the model saw, what the test asked and what the laboratory measured. Open a finding to examine the evidence and its limits.')
    s=panel()
    y=s.groupby(['design','representation']).MAE.mean()
    a=y['random','binary']
    b=y['scaffold','binary']
    c=y['scaffold','count']
    variability=isolate_data()['Fold range']
    topics={
        'Test design':(3,f'Average absolute prediction error (MAE) rose from {a:.4f} to {b:.4f} log MIC units when whole chemical frameworks were held out. Each assay counted equally.',
        'Sharing frameworks can make a test easier. The split is part of the result.','Neither approach establishes how a model performs in an independent laboratory.'),
        'Unseen scaffolds':(3,'Binary forest errors rose in four of five assays. N315 (2022) went the other way.',
        'The average hides changes in which compounds are difficult to predict.','Testing on unseen frameworks is not always harder. Repeated splits reuse molecules.'),
        'Similarity':(4,'In the separate NTUH4722 study, even a close fingerprint match sometimes came with a large miss.',
        'A chemical resemblance score cannot tell us how far off one estimate will be.','Selected exceptions cannot tell us how often predictions fail.'),
        'Representation':(5,f'Counting patterns separated all 308 inputs and reduced average scaffold MAE from {b:.4f} to {c:.4f}, about {(1-c/b)*100:.1f}%.',
        'The information we keep changes what a model can distinguish.','The gain was modest. Random-group error increased on average. These comparisons do not prove a universal advantage.'),
        'Isolates':(6,f'{sum(variability>=4)} of {len(variability)} compounds had at least a fourfold difference between their highest and lowest measured MIC.',
        'The bacterial sample matters when interpreting a measurement.','One study cannot identify the cause of the differences or show that a drug works in patients.')}
    topic=st.radio('Explore the evidence',topics.keys(),horizontal=True)
    target,*lines=topics[topic]
    with st.container(border=False):
        for label,line in zip(['Observation','Why it matters','Limit'],lines):
            st.markdown(f'**{label}**  \n{line}')
        st.button('Revisit '+PAGES[target],on_click=jump,args=(target,))
    quiz('Which conclusion does the evidence support?', ['ReMed found a treatment','The test design affects apparent reliability'],1,'ReMed checked predictions retrospectively against saved measurements. Clinical effectiveness requires separate evidence.')
    note('<b>An AI prediction is only as trustworthy as the data, representations and evaluation methods used to support it.</b>')

show_view([start,molecules,teach,experiment,errors,prints,biology,findings][idx])
with st.expander('Quick definitions and evidence'):
    st.markdown("""**MIC** · Lowest tested concentration that stopped visible growth, in micrograms per millilitre. Lower means less was needed in that test.  
**Assay** · A laboratory test. **Isolate** · A particular bacterial sample.  
**Fingerprint** · Numbers describing local atomic patterns. **Scaffold** · Rings and their connecting chains.  
**Training** · Learning from examples. **Testing** · Checking on hidden examples. **Regression** · Predicting a number.  
**Log₁₀** · A scale where one step means tenfold. **MAE** · Average absolute error. **RMSE** · Error score giving larger misses more weight. **R²** · How well predictions account for variation, with 1 meaning a perfect fit.""")
    st.caption('Sources · '+['final_analysis/predictions.csv','expansion_audit/structure_checks.csv and representation_experiment/feature_manifest.csv','representation_experiment/prediction_results.csv','representation_experiment/fold_memberships.csv, repeat_results.csv and representation_summary.csv','final_analysis/predictions.csv','representation_experiment/fingerprint_comparison.csv, prediction_results.csv and representation_summary.csv','data/three_strain_mic_comparison.csv and strain_statistical_results.csv','Five-assay experiment, NTUH4722 holdouts and three-isolate measurements'][idx])
    st.caption('Only exact MIC records entered the panel. Excluding measurements reported as bounds can change which compounds are represented. These are retrospective comparisons.')
l,r=st.columns([1,2],gap="large")
with l:
    st.button('← Back',disabled=idx==0,on_click=jump,args=(idx-1,))
with r:
    nxt=(idx+1)%8
    st.button(('Next · '+PAGES[nxt]+' →') if nxt else 'Return to the beginning',on_click=jump,args=(nxt,),key='next',type='primary',width='stretch')
st.caption('ReMed   /   Retrospective ChEMBL research   ·   Educational use   ·   No clinical or treatment recommendations')


