# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas>=2.2", "numpy>=1.26", "matplotlib>=3.8", "scipy>=1.11"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""Direct standardisation; fixed reference, stratified PSU linearization."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t, f
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / 'nhanes_data' / 'raw'
OUT = ROOT / 'results' / '06_standardisation'
YEARS = list(range(1999, 2018, 2))
MODELS = {'crude': [], 'age': ['age_band'], 'age_sex': ['age_band','sex'],
          'age_sex_race': ['age_band','sex','race']}

def load():
    frames = []
    for i, year in enumerate(YEARS):
        suffix = '_' + chr(65+i) if i else ''
        cbc = ['LAB25','L25_B','L25_C'][i] if i < 3 else 'CBC'+suffix
        def read(name):
            x = pd.read_sas(RAW / str(year) / (name+'.xpt'), format='xport')
            x.columns = x.columns.str.upper()
            return x
        d = read('DEMO'+suffix)
        cols = ['SEQN','RIDAGEYR','RIAGENDR','RIDRETH1','RIDSTATR','WTMEC2YR','SDMVSTRA','SDMVPSU']
        if i < 2: cols += ['WTMEC4YR']
        d = d[cols].merge(read(cbc)[['SEQN','LBXPLTSI']], on='SEQN', how='left', validate='one_to_one')
        d = d[(d.RIDSTATR==2)&np.isfinite(d.WTMEC2YR)&(d.WTMEC2YR>=1e-70)&np.isfinite(d.SDMVSTRA)&np.isfinite(d.SDMVPSU)].copy()
        d['year'] = year
        d['ref_weight'] = d.WTMEC4YR/2 if i<2 else d.WTMEC2YR
        d['sex'] = d.RIAGENDR
        d['race'] = d.RIDRETH1
        frames.append(d)
    return pd.concat(frames, ignore_index=True)

def cells(d, keys):
    return pd.Series(list(map(tuple,d[keys].to_numpy())) if keys else [()] * len(d), index=d.index)

def estimate(full, sample, ref, keys):
    s = sample.copy(); r = ref.copy()
    s['cell'] = cells(s,keys); r['cell'] = cells(r,keys)
    p = r.groupby('cell').ref_weight.sum(); p = p/p.sum()
    s['wx'] = s.WTMEC2YR*s.LBXPLTSI
    g = s.groupby('cell').agg(n=('LBXPLTSI','size'), w=('WTMEC2YR','sum'), wx=('wx','sum'))
    g = g.reindex(p.index); g['reference_share'] = p; g['mean'] = g.wx/g.w
    g['status'] = np.where(g.n.isna(),'empty',np.where(g.n<30,'sparse','ok'))
    if g.n.isna().any(): return np.nan,np.nan,np.nan,np.nan,g
    mean = float((p*g['mean']).sum())
    # Influence totals for ratio means, with reference shares treated as fixed.
    s['score'] = s.WTMEC2YR*(s.LBXPLTSI-s.cell.map(g['mean']))*s.cell.map(p/g.w)
    psu = full[['SDMVSTRA','SDMVPSU']].drop_duplicates().set_index(['SDMVSTRA','SDMVPSU'])
    psu['score'] = s.groupby(['SDMVSTRA','SDMVPSU']).score.sum().reindex(psu.index,fill_value=0)
    v=0.; df=0
    for _, h in psu.groupby(level=0):
        m=len(h)
        if m<2: return mean,np.nan,np.nan,np.nan,g
        v += m/(m-1)*((h.score-h.score.mean())**2).sum(); df += m-1
    se=np.sqrt(v); margin=t.ppf(.975,df)*se
    return mean,se,mean-margin,mean+margin,g


# Fixed benchmark requested for the supplementary forest plots.
FOREST_REFERENCE = -11.2
RACE_LABELS = {1:'Mexican American',2:'Other Hispanic',3:'Non-Hispanic White',4:'Non-Hispanic Black',5:'Other / multiracial'}

def survey_fit(sample, full, columns):
    """Weighted least squares with stratified, full-domain PSU score covariance."""
    X = np.column_stack([np.ones(len(sample)), *columns])
    y = np.log(sample.LBXPLTSI.to_numpy(float))
    w = sample.WTMEC2YR.to_numpy(float); w = w / w.mean()
    if np.linalg.matrix_rank(X) != X.shape[1]:
        raise ValueError('Rank deficient regression')
    beta = np.linalg.lstsq(X*np.sqrt(w[:,None]), y*np.sqrt(w), rcond=None)[0]
    bread = np.linalg.inv(X.T @ (w[:,None]*X))
    scores = X*(w*(y-X@beta))[:,None]
    keys = ['year','SDMVSTRA','SDMVPSU']
    totals = pd.DataFrame(scores,index=pd.MultiIndex.from_frame(sample[keys])).groupby(level=[0,1,2]).sum()
    universe = pd.MultiIndex.from_frame(full[keys].drop_duplicates())
    totals = totals.reindex(universe,fill_value=0)
    meat = np.zeros_like(bread); df = 0
    for _, h in totals.groupby(level=[0,1]):
        m = len(h)
        if m < 2: raise ValueError('Singleton stratum in full design')
        z = h.to_numpy(); z = z - z.mean(axis=0)
        meat += m/(m-1)*(z.T@z); df += m-1
    return beta, bread@meat@bread, df

def subgroup_inference(data):
    rows=[]; tests=[]
    for group,lo,hi,bins in [('age20plus',20,np.inf,[20,40,60,80,np.inf]),('age6to19',6,19,[6,10,15,20])]:
        d=data[data.RIDAGEYR.between(lo,hi)&np.isfinite(data.LBXPLTSI)&(data.LBXPLTSI>0)&data.sex.isin([1,2])&data.race.isin([1,2,3,4,5])].copy()
        d['age_band']=pd.cut(d.RIDAGEYR,bins,right=False,labels=False)
        d['post']=(d.year>=2009).astype(float)
        d['age']=d.RIDAGEYR.astype(float)
        d['female']=(d.sex==2).astype(float)
        labels={'sex':{1:'Male',2:'Female'},'race':RACE_LABELS,'age_band':{i:(f'{int(a)}+' if np.isinf(b) else f'{int(a)}-{int(b)-1}') for i,(a,b) in enumerate(zip(bins,bins[1:]))}}
        def fit_row(h,key,level,label):
            row=dict(age_group=group,variable=key,level=level,label=label,n=len(h),n_pre=int((h.post==0).sum()),n_post=int((h.post==1).sum()))
            try:
                if set(h.year)!=set(YEARS): raise ValueError('Not all ten cycles represented')
                cols=[h.post,h.age]
                if key!='sex': cols.append(h.female)
                b,v,df=survey_fit(h,data,cols)
                se=np.sqrt(max(0,v[1,1])); margin=t.ppf(.975,df)*se
                row.update(log_step=b[1],se=se,df=df,change_pct=100*np.expm1(b[1]),ci_lower=100*np.expm1(b[1]-margin),ci_upper=100*np.expm1(b[1]+margin),status='ok')
            except (ValueError,np.linalg.LinAlgError) as e: row['status']=str(e)
            rows.append(row)
        fit_row(d,'overall','all','Overall')
        for key in ['sex','age_band','race']:
            levels=list(labels[key])
            for level in levels: fit_row(d[d[key]==level],key,level,labels[key][level])
            row=dict(age_group=group,variable=key,n=len(d),reference=labels[key][levels[0]])
            try:
                if any(set(d.loc[d[key]==lev,'year'])!=set(YEARS) for lev in levels): raise ValueError('Subgroup missing a cycle')
                dummy=[(d[key]==lev).astype(float) for lev in levels[1:]]
                # Sex main effect is already represented by the sex dummy.
                cols=[d.post,d.age]+([] if key=='sex' else [d.female])+dummy+[d.post*z for z in dummy]
                b,v,df=survey_fit(d,data,cols); q=len(dummy)
                delta=b[-q:]; cov=v[-q:,-q:]
                if np.linalg.matrix_rank(cov)!=q: raise ValueError('Singular interaction covariance')
                stat=float(delta@np.linalg.solve(cov,delta)/q)
                row.update(wald_f=stat,df_num=q,df_den=df,p_value=f.sf(stat,q,df),status='ok')
            except (ValueError,np.linalg.LinAlgError) as e: row['status']=str(e)
            tests.append(row)
    results=pd.DataFrame(rows); interactions=pd.DataFrame(tests)
    results.to_csv(OUT/'subgroup_steps.csv',index=False)
    interactions.to_csv(OUT/'subgroup_interactions.csv',index=False)
    for group,h in results.groupby('age_group',sort=False):
        h=h.reset_index(drop=True); fig,ax=plt.subplots(figsize=(10, max(5,.43*len(h)+2)))
        for i,r in h.iterrows():
            if r.status=='ok':
                ax.errorbar(r.change_pct,i,xerr=[[r.change_pct-r.ci_lower],[r.ci_upper-r.change_pct]],fmt='o',capsize=3)
            else: ax.text(.02,i,'Not estimable',transform=ax.get_yaxis_transform(),va='center')
        ax.axvline(FOREST_REFERENCE,linestyle='--',label='Requested benchmark: -11.2%')
        ax.axvline(0,color='gray',linewidth=.8)
        ax.set_yticks(range(len(h)),[f'{r.variable}: {r.label}' for r in h.itertuples()]); ax.invert_yaxis()
        ax.set(xlabel='Post-2009 change in geometric mean (%) with 95% CI',title=group+' - subgroup regression'); ax.legend(); fig.tight_layout(); fig.savefig(OUT/f'forest_{group}.png',dpi=220); plt.close(fig)
    with (OUT/'notebook_entry.md').open('a') as handle:
        handle.write('\n## Subgroup inference\nAll ten cycles; log platelet WLS, WTMEC2YR normalized globally within each fit to match Step 5. Age and sex adjusted, except sex is omitted within sex strata. Full examined PSU structure retained with zero scores outside domains. Interaction models include subgroup main effects and post-by-subgroup terms; joint Wald F uses design degrees of freedom. Nominal p-values and CIs, no multiplicity correction. Non-significance does not establish equivalence. Forest benchmark -11.2% is supplied, not estimated here. CIs conditional on 2009 selection.\n\n'+results.to_string(index=False)+'\n\n'+interactions.to_string(index=False)+'\n')
    print(interactions.to_string(index=False))

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    data=load(); rows=[]; audits=[]; refs=[]; changes=[]
    for group, lo, hi, bins in [('age20plus',20,np.inf,[20,40,60,80,np.inf]),('age6to19',6,19,[6,10,15,20])]:
        eligible=data.RIDAGEYR.between(lo,hi)&data.sex.isin([1,2])&data.race.isin([1,2,3,4,5])
        d=data.loc[eligible].copy(); d['age_band']=pd.cut(d.RIDAGEYR,bins,right=False,labels=False)
        ref=d[(d.year<2009)&np.isfinite(d.ref_weight)&(d.ref_weight>=1e-70)].copy()
        if set(ref.year)!=set(YEARS[:5]): raise ValueError('Missing reference cycles')
        for model,keys in MODELS.items():
            r=ref.copy(); r['cell']=cells(r,keys); shares=r.groupby('cell').ref_weight.sum(); shares/=shares.sum()
            for cell,share in shares.items(): refs.append(dict(age_group=group,model=model,cell=str(cell),share=share))
            for year in YEARS:
                full=data[data.year==year]; s=d[(d.year==year)&np.isfinite(d.LBXPLTSI)]
                mean,se,low,high,g=estimate(full,s,ref,keys)
                rows.append(dict(age_group=group,model=model,year=year,n=len(s),mean=mean,se=se,ci_lower=low,ci_upper=high,sparse_cells=int((g.status=='sparse').sum()),empty_cells=int((g.status=='empty').sum())))
                for cell,row in g.iterrows(): audits.append(dict(age_group=group,model=model,year=year,cell=str(cell),**row.to_dict()))
    result=pd.DataFrame(rows); result.to_csv(OUT/'standardised_means.csv',index=False)
    pd.DataFrame(audits).to_csv(OUT/'cell_diagnostics.csv',index=False)
    pd.DataFrame(refs).to_csv(OUT/'reference_shares.csv',index=False)
    for (group,model),g in result.groupby(['age_group','model']):
        x=g.set_index('year')['mean']; pre=x.loc[YEARS[:5]]; post=x.loc[YEARS[5:]]
        changes.append(dict(age_group=group,model=model,change_2007_2009_pct=100*(x[2009]/x[2007]-1),pre_mean=pre.mean(skipna=False),post_mean=post.mean(skipna=False),pre_post_pct=100*(post.mean(skipna=False)/pre.mean(skipna=False)-1)))
    changes=pd.DataFrame(changes); changes.to_csv(OUT/'changes.csv',index=False)
    for group,g in result.groupby('age_group'):
        fig,ax=plt.subplots(figsize=(9,5))
        for model,h in g.groupby('model',sort=False):
            ax.plot(h.year,h['mean'],'o-',label=model); ax.fill_between(h.year,h.ci_lower,h.ci_upper,alpha=.09)
        ax.axvspan(2007,2009,alpha=.12); ax.set(xlabel='Cycle start year',ylabel='Platelets (10^9/L)',title=group+' - demographic standardisation'); ax.legend(); fig.tight_layout(); fig.savefig(OUT/f'trends_{group}.png',dpi=180); plt.close(fig)
    # Within-demographic-group trends (weighted means, descriptive).
    sub=[]
    for group,lo,hi,bins in [('age20plus',20,np.inf,[20,40,60,80,np.inf]),('age6to19',6,19,[6,10,15,20])]:
        d=data[data.RIDAGEYR.between(lo,hi)&np.isfinite(data.LBXPLTSI)&data.sex.isin([1,2])&data.race.isin([1,2,3,4,5])].copy(); d['age_band']=pd.cut(d.RIDAGEYR,bins,right=False)
        for key in ['age_band','sex','race']:
            fig,ax=plt.subplots(figsize=(9,5))
            for level,h in d.groupby(key,observed=True):
                vals=[]
                for year,s in h.groupby('year'):
                    mean=np.average(s.LBXPLTSI,weights=s.WTMEC2YR); vals.append((year,mean)); sub.append(dict(age_group=group,variable=key,level=str(level),year=year,n=len(s),mean=mean))
                ax.plot(*zip(*vals),'o-',label=str(level))
            ax.set(xlabel='Cycle start year',ylabel='Platelets (10^9/L)',title=f'{group}: {key}'); ax.legend(); fig.tight_layout(); fig.savefig(OUT/f'subgroups_{group}_{key}.png',dpi=180); plt.close(fig)
    pd.DataFrame(sub).to_csv(OUT/'subgroup_means.csv',index=False)
    (OUT/'notebook_entry.md').write_text('# Step 6: Direct standardisation\n\nReference: examined pre-break population, including those without CBC. First two cycles use WTMEC4YR/2 for reference pooling; later cycles use WTMEC2YR. Cycle estimates use WTMEC2YR. All models use common valid demographic and platelet sample. RIDRETH1 categories 1-5 retained. Age bands coded from zero in diagnostics. Sparse cells (<30) flagged, empty reference cells invalidate estimate; no renormalisation. Taylor intervals retain full examined PSU structure, conditional on fixed reference shares; reference estimation uncertainty omitted. Changes are descriptive, no change CI.\n\n'+changes.to_string(index=False)+'\n')
    subgroup_inference(data)
    print(changes.to_string(index=False)); print('Results:',OUT)

if __name__=='__main__': main()

