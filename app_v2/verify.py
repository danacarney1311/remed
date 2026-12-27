"""Cross-check saved values without fitting a model or writing results."""
from evidence import *
import logging
logging.disable(logging.WARNING)
eq=lambda x,y:np.testing.assert_allclose(x,y,atol=1e-10,rtol=1e-10)
p=csv('prediction_results')
s=csv('feature_manifest')
assert len(p)==31500
assert len(p.merge(s,on=[A,K,'activity_id','standard_value','collision']))==len(p)
eq(np.log10(p.standard_value),p.log_MIC)
eq(10**p.pred_log_MIC,p.pred_MIC)
eq(abs(p.pred_log_MIC-p.log_MIC),p.abs_error)
g=[A,'design','representation']
runs=csv('repeat_results').set_index(g+['repeat'])
for k,z in p.groupby(g+['repeat']):
    e=z.abs_error.to_numpy()
    eq([e.mean(),np.sqrt(np.mean(e**2)),1-sum(e**2)/sum((z.log_MIC-z.log_MIC.mean())**2)],runs.loc[k,['MAE','RMSE','R2']].astype(float))
summary=csv('representation_summary').set_index(g)
for k,z in runs.groupby(level=g):
    for col in ['MAE','RMSE','R2']:
        eq([z[col].mean(),z[col].std()],summary.loc[k,[col,col+'_sd']])
m=csv('fold_memberships')
assert len(p.merge(m,on=[A,K,'repeat','fold','design','scaffold','binary_group']))==len(p)
for k,z in m.groupby([A,'design','repeat']):
    assert z[K].is_unique and z.groupby('binary_group').fold.nunique().max()==1
    if k[1]=='scaffold': assert z.groupby('scaffold').fold.nunique().max()==1
for k,z in p[p.representation=='mean'].groupby([A,'design','repeat']):
    for f,x in z.groupby('fold'):
        eq(x.pred_log_MIC,z[z.fold!=f].log_MIC.mean())
print('All panel metrics, baselines and memberships verified',flush=True)
z=csv('source_check')
z['standard_value']=z.standard_value.astype(float)
assert len(z.merge(s,on=[A,K,'standard_value','activity_id','collision']))==16
assert z.set_index(K).canonical_smiles.equals(source().loc[z[K],'canonical_smiles'])
for rep in REPS:
    c=csv('fingerprint_comparison')
    c=c[(c.scope=='panel')&(c.representation==rep)].iloc[0]
    _,counts=np.unique(np.stack([vector(uid,rep) for uid in source().index]),axis=0,return_counts=True)
    eq([len(counts),sum(counts>1),counts[counts>1].sum()],[c.unique_vectors,c.collision_groups,c.affected_IDs])
print('All fingerprint digests and collision totals verified',flush=True)
# The teaching rule uses real training values but never fits a forest.
lesson=p[(p[A]=='CHEMBL1640440') & (p.design=='random') & (p['repeat']==1) & (p.representation=='binary')]
train=lesson[lesson.fold!=1]
test=lesson[lesson.fold==1]
assert set(train[K]).isdisjoint(test[K])
sizes=train[K].map(lambda uid: int(vector(uid,'binary').sum()))
for cut in range(int(sizes.min()),int(sizes.max())):
    means=train.groupby(sizes>cut).log_MIC.mean()
    for group in [False,True]:
        values=train.loc[(sizes>cut)==group,'standard_value']
        assert len(values)>0
        eq(10**means[group],np.exp(np.log(values).mean()))
for uid in source().index:
    assert draw(uid,'Scaffold only').startswith(b'\x89PNG')
    assert draw(uid,position=int(np.flatnonzero(vector(uid,'binary'))[0])).startswith(b'\x89PNG')
print('Scaffold and feature drawings and all teaching thresholds verified',flush=True)
h=csv('predictions','final_analysis')
eq(h.RF_MIC,10**h.RF_log10_MIC)
eq(h.RF_abs_error,abs(np.log10(h.observed_MIC)-h.RF_log10_MIC))
ids=s[s[A]=='CHEMBL1640440'].set_index(K)
eq(h.observed_MIC,ids.loc[h[K],'standard_value'])
b=np.stack([vector(u,'binary') for u in ids.index])
both=b@b.T
sim=pd.DataFrame(both/(b.sum(1)[:,None]+b.sum(1)-both),index=ids.index,columns=ids.index)
for _,z in h.groupby(['method','seed']):
    scores=sim.loc[z[K],ids.index.difference(z[K])]
    eq(scores.max(axis=1),z.similarity)
    eq([scores.loc[u,v] for u,v in zip(z[K],z.nearest_ID)],z.similarity)
for d in DESIGNS.values():
    print(d,examples(h[h.method==d])[[K,'seed','similarity','observed_MIC','RF_MIC','RF_abs_error']].to_string(index=False))
x=isolate_data()
for t in csv('strain_statistical_results','data').itertuples():
    r=x[ISOLATES[t.strain_1]]/x[ISOLATES[t.strain_2]]
    eq([r.median(),sum((r>=2)|(r<=.5))],[t.median_fold_ratio,t.twofold_or_more])
print('All legacy predictions, nearest similarities and isolate comparisons verified')
