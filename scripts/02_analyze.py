"""Paired compositional analysis on simulated counts. Run after 01_simulate.py."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'; RES=ROOT/'results'; FIG=ROOT/'figures'
RES.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
rng=np.random.default_rng(2027)
counts=pd.read_csv(DATA/'counts.tsv',sep='\t',index_col=0); meta=pd.read_csv(DATA/'metadata.tsv',sep='\t',index_col=0)
truth=pd.read_csv(DATA/'truth.tsv',sep='\t').set_index('feature')
assert counts.index.is_unique and meta.index.is_unique and set(counts.index)==set(meta.index)
assert np.isfinite(counts).all().all() and (counts>=0).all().all() and (counts%1==0).all().all()
meta=meta.loc[counts.index]; assert set(meta.status)=={'flare','remission'}
assert (meta.groupby(['patient_id','status']).size().unstack()==1).all().all()
assert (counts.sum(axis=1)==meta.depth).all() and (meta.depth>=8000).all()
f=meta[meta.status=='flare'].sort_values('patient_id'); r=meta[meta.status=='remission'].sort_values('patient_id'); assert list(f.patient_id)==list(r.patient_id)
# Alpha diversity: rarefy full QC count table without replacement to equal depth.
rare=np.array([rng.multivariate_hypergeometric(row,8000) for row in counts.to_numpy()]); p=rare/8000
shannon=-np.sum(np.where(p>0,p*np.log(np.maximum(p,1e-300)),0),axis=1)
a=pd.DataFrame({'shannon':shannon,'richness':(rare>0).sum(axis=1)},index=counts.index)
a.join(meta[['patient_id','status']]).to_csv(RES/'alpha_samples.tsv',sep='\t')
alpha=[]
for col in a:
    x=a.loc[f.index,col].to_numpy(); y=a.loc[r.index,col].to_numpy(); stat,pv=stats.wilcoxon(y,x)
    alpha.append([col,np.median(x),np.median(y),np.median(y-x),pv])
alpha=pd.DataFrame(alpha,columns=['metric','flare_median','remission_median','median_paired_change','p']); alpha['q']=multipletests(alpha.p,method='fdr_bh')[1]; alpha.to_csv(RES/'alpha_tests.tsv',sep='\t',index=False)
# Paired regression: patient fixed intercepts cancel in within-patient differences.
# Day interval is centered: intercept estimates contrast at mean interval, with no medication/antibiotic/batch change.
X=r[['medication','antibiotics','batch','day']].to_numpy()-f[['medication','antibiotics','batch','day']].to_numpy(); X=X.astype(float); X[:,3]=(X[:,3]-X[:,3].mean())/100
X=sm.add_constant(X); assert np.linalg.matrix_rank(X)==X.shape[1]
def clr_and_fit(prevalence=.10,pseudocount=.5):
    c=counts.loc[:,(counts>0).mean()>=prevalence]; assert c.shape[1]>1
    log=np.log(c+pseudocount); clr=log.sub(log.mean(axis=1),axis=0)
    d=clr.loc[r.index].to_numpy()-clr.loc[f.index].to_numpy()
    output=[]
    for j,name in enumerate(c.columns):
        fit=sm.OLS(d[:,j],X).fit(cov_type='HC3',use_t=True); lo,hi=fit.conf_int()[0]
        output.append([name,fit.params[0],lo,hi,fit.pvalues[0],np.mean(d[:,j]>0)])
    tab=pd.DataFrame(output,columns=['feature','clr_effect','ci_low','ci_high','p','fraction_positive_pairs']).set_index('feature'); tab['q']=multipletests(tab.p,method='fdr_bh')[1]; tab['significant']=tab.q<.05
    return clr,tab
clr,tab=clr_and_fit(); tab=tab.join(truth); tab.to_csv(RES/'differential.tsv',sep='\t')
# Euclidean Aitchison paired PERMANOVA: condition after patient fixed effects.
# Swapping labels within each pair is equivalent to sign flipping its CLR difference.
d=clr.loc[r.index].to_numpy()-clr.loc[f.index].to_numpy(); n=len(d); total=np.sum(d*d)
def pseudo_f(sumdiff):
    ss=np.sum(sumdiff*sumdiff,axis=-1)/n
    return ss/np.maximum((total-ss)/(n-1),1e-15)
obs=float(pseudo_f(d.sum(axis=0))); signs=rng.choice([-1,1],size=(9999,n)); perm=pseudo_f(signs@d); pval=(1+np.sum(perm>=obs))/10000
pd.DataFrame([{'pseudo_F':obs,'p':pval,'permutations':9999,'partial_R2':float(np.sum(d.mean(axis=0)**2)*n/total)}]).to_csv(RES/'beta_test.tsv',sep='\t',index=False)
# Euclidean PCoA equals PCA of centered CLR coordinates.
z=clr.to_numpy()-clr.to_numpy().mean(axis=0); u,s,_=np.linalg.svd(z,full_matrices=False); coords=u[:,:2]*s[:2]; variance=s[:2]**2/np.sum(s*s)
pd.DataFrame(coords,index=clr.index,columns=['PCo1','PCo2']).to_csv(RES/'ordination.tsv',sep='\t')
# Sensitivity: vary pseudocount and prevalence, compare effect directions and q values.
sens=[]
for pr,pc in [(.05,.5),(.20,.5),(.10,1),(.10,.1)]:
    _,t=clr_and_fit(pr,pc); t['prevalence']=pr;t['pseudocount']=pc;sens.append(t.reset_index())
sensitivity=pd.concat(sens); sensitivity.to_csv(RES/'sensitivity.tsv',sep='\t',index=False)
primary=set(tab.index[tab.significant]); planted=set(truth.index[truth.planted_log_effect!=0]); tp=len(primary&planted); fp=len(primary-planted); fn=len(planted-primary)
summary={'samples':len(counts),'patients':n,'features_initial':counts.shape[1],'features_retained':len(tab),'zero_fraction':float((counts==0).mean().mean()),'beta_F':obs,'beta_p':float(pval),'beta_R2':float(np.sum(d.mean(axis=0)**2)*n/total),'discoveries':len(primary),'TP':tp,'FP':fp,'FN':fn,'sensitivity':tp/len(planted),'empirical_FDP':fp/max(len(primary),1)}
(RES/'summary.json').write_text(json.dumps(summary,indent=2))
# Figures: all generated from simulated data.
plt.figure(figsize=(6,4)); x=a.loc[f.index,'shannon']; y=a.loc[r.index,'shannon']; plt.plot([0,1],np.vstack([x,y]),color='gray',alpha=.18); plt.scatter(np.zeros(n),x,s=12,label='Flare');plt.scatter(np.ones(n),y,s=12,label='Remission');plt.xticks([0,1],['Flare','Remission']);plt.ylabel('Shannon diversity');plt.title('Simulated paired samples');plt.tight_layout();plt.savefig(FIG/'alpha.png',dpi=170);plt.close()
plt.figure(figsize=(6,4));
for status in ['flare','remission']:
    mask=meta.status==status;plt.scatter(coords[mask,0],coords[mask,1],s=18,alpha=.65,label=status)
plt.xlabel(f'PCo1 ({variance[0]:.1%})');plt.ylabel(f'PCo2 ({variance[1]:.1%})');plt.title('Simulated Aitchison ordination');plt.legend();plt.tight_layout();plt.savefig(FIG/'beta.png',dpi=170);plt.close()
top=tab.sort_values('q').head(12).sort_values('clr_effect');plt.figure(figsize=(7,5));plt.errorbar(top.clr_effect,range(len(top)),xerr=[top.clr_effect-top.ci_low,top.ci_high-top.clr_effect],fmt='o');plt.yticks(range(len(top)),top.index);plt.axvline(0,color='gray');plt.xlabel('Adjusted remission minus flare CLR (natural log)');plt.title('Simulated features: top 12 by q');plt.tight_layout();plt.savefig(FIG/'differential.png',dpi=170);plt.close()
print(json.dumps(summary,indent=2));print(alpha.to_string(index=False))
