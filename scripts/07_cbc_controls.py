# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas>=2.2", "numpy>=1.26", "matplotlib>=3.8", "scipy>=1.11"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""CBC controls: descriptive breaks and full-domain Taylor regression."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / 'nhanes_data' / 'raw'
OUT = ROOT / 'results' / '07_cbc_controls'
YEARS = list(range(1999, 2018, 2))
GROUPS = {'age20plus': (20, np.inf), 'age6to19': (6, 19)}
# Explicit aliases only; verify units and methods against cycle codebooks.
MARKERS = {
    'Platelets': ('LBXPLTSI',), 'MPV': ('LBXMPSI',),
    'WBC': ('LBXWBCSI',), 'RBC': ('LBXRBCSI',),
    'Haemoglobin': ('LBXHGB',), 'Haematocrit': ('LBXHCT',),
    'MCV': ('LBXMCVSI',), 'MCH': ('LBXMCHSI',),
    'MCHC': ('LBXMC',), 'RDW': ('LBXRDW',),
}

# CDC cycle codebooks reviewed 2026-12-02 (labels and methodology/analytic notes).
FILES = ['LAB25','L25_B','L25_C','CBC_D','CBC_E','CBC_F','CBC_G','CBC_H','CBC_I','CBC_J']
UNITS = dict(zip(MARKERS, ['10^3 cells/uL','fL','10^3 cells/uL','10^6 cells/uL','g/dL','%','fL','pg','g/dL','%']))
METHODS = {
1999: 'MAXM; Coulter counting/sizing; photometric haemoglobin.',
2001: 'MAXM; Coulter counting/sizing; photometric haemoglobin.',
2003: 'MAXM; no equipment, method or site change reported.',
2005: 'MAXM; no equipment, method or site change reported.',
2007: 'Explicit MAXM to HMX change; generic text still names MAXM.',
2009: 'Generic text names MAXM, conflicts with 2007 HMX note; no method/site change reported.',
2011: 'Generic text names MAXM; 2013 analytic note identifies HMX then DxH during 2012. CDC flags PLT, HCT, RBC, MCHC and WBC trends.',
2013: 'DxH 800; analytic note dates HMX to DxH transition to 2012; flags RDW, WBC, HCT, MCH, MCHC effects.',
2015: 'No equipment, method or site change reported; DxH 800 inferred from adjacent cycles.',
2017: 'DxH 800; no equipment, method or site change reported.'}
WARNINGS = {
'Platelets': 'CDC 2011 notes unexplained decline acknowledged by manufacturer.',
'Haematocrit': 'CDC 2011 suggests EDTA change; 2013 notes instrument-specific effect.',
'RBC': 'CDC 2011 suggests possible EDTA effect.',
'MCHC': 'CDC 2011 links rise to HCT decline; 2013 notes instrument-specific effect.',
'WBC': 'CDC 2011 reports unexplained decline; 2013 notes general instrument effect.',
'RDW': 'CDC 2013 notes general instrument effect.',
'MCH': 'CDC 2013 notes instrument-specific effect.'}
def documentation(year, marker):
    inferred = year < 2003 and marker in ['Platelets','WBC','RBC']
    note = ('Early codebook platelet percent label inconsistent with count scale; unit inferred from later explicit labels.' if marker=='Platelets' else 'Early label SI only; unit inferred from later explicit labels.') if inferred else 'Explicit codebook heading unit.'
    return dict(codebook_reviewed=True, review_date='2026-12-02',
        codebook_url=f'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{FILES[YEARS.index(year)]}.htm',
        reporting_unit=UNITS[marker], unit_evidence=note, unit_explicit=not inferred,
        method_documentation_reviewed=True, method_summary=METHODS[year],
        marker_warning=WARNINGS.get(marker,'No marker-specific warning identified in 2011/2013 analytic notes; equivalence not established.'),
        cross_cycle_method_equivalence='not_established')

def read(year, name):
    d = pd.read_sas(RAW / str(year) / (name + '.xpt'), format='xport')
    d.columns = d.columns.str.upper()
    return d

def load():
    frames, audit = [], []
    for i, year in enumerate(YEARS):
        suffix = '_' + chr(65+i)
        demo = read(year, 'DEMO' if i == 0 else 'DEMO'+suffix)
        cbc = read(year, ['LAB25','L25_B','L25_C'][i] if i < 3 else 'CBC'+suffix)
        c = cbc[['SEQN']].copy()
        for marker, aliases in MARKERS.items():
            found = [a for a in aliases if a in cbc]
            if len(found)>1: raise ValueError(f'Ambiguous aliases: {year} {marker}: {found}')
            c[marker] = cbc[found[0]] if found else np.nan
            audit.append(dict(year=year, marker=marker, source=found[0] if found else '', available=bool(found), n_nonmissing=int(c[marker].notna().sum()), **documentation(year, marker)))
        cols = ['SEQN','RIDAGEYR','RIAGENDR','RIDSTATR','WTMEC2YR','SDMVSTRA','SDMVPSU']
        d = demo[cols].merge(c, on='SEQN', how='left', validate='one_to_one')
        d = d[(d.RIDSTATR==2)&np.isfinite(d.WTMEC2YR)&(d.WTMEC2YR>=1e-70)].copy()
        if not np.isfinite(d[['SDMVSTRA','SDMVPSU']]).all().all(): raise ValueError(f'Missing design IDs: {year}')
        d['year']=year
        d['stratum']=str(year)+'_'+d.SDMVSTRA.astype(str)
        d['psu']=d.stratum+'_'+d.SDMVPSU.astype(str)
        frames.append(d)
    return pd.concat(frames,ignore_index=True), pd.DataFrame(audit)

def taylor(full, sample, X, y):
    w=sample.WTMEC2YR.to_numpy(); w=w/w.mean()
    A=X*np.sqrt(w)[:,None]
    if np.linalg.matrix_rank(A)<X.shape[1]: raise ValueError('Rank deficient regression')
    beta=np.linalg.lstsq(A,y*np.sqrt(w),rcond=None)[0]
    bread=np.linalg.inv(A.T@A)
    scores=pd.DataFrame(X*(w*(y-X@beta))[:,None])
    scores['stratum']=sample.stratum.to_numpy(); scores['psu']=sample.psu.to_numpy()
    universe=pd.MultiIndex.from_frame(full[['stratum','psu']].drop_duplicates())
    totals=scores.groupby(['stratum','psu']).sum().reindex(universe,fill_value=0)
    meat=np.zeros_like(bread); df=0; lonely=0
    for _, block in totals.groupby(level=0):
        z=block.to_numpy(); m=len(z)
        if m<2: lonely+=1; continue
        z=z-z.mean(axis=0); meat+=m/(m-1)*(z.T@z); df+=m-1
    cov=bread@meat@bread
    se=np.sqrt(max(0,cov[1,1])) if df>0 and not lonely else np.nan
    margin=t.ppf(.975,df)*se if df>0 else np.nan
    return dict(log_period_contrast=beta[1],se=se,df=df,singleton_strata=lonely,n_psu=len(universe),n_strata=full.stratum.nunique(),change_pct=100*np.expm1(beta[1]),ci_lower=100*np.expm1(beta[1]-margin),ci_upper=100*np.expm1(beta[1]+margin))

def breaks(y):
    n=len(y); time=np.arange(n); one=np.ones(n); rows=[]
    def fit(model,X,split=None):
        b=np.linalg.lstsq(X,y,rcond=None)[0]; rss=np.sum((y-X@b)**2)
        bic=n*np.log(max(rss/n,np.finfo(float).eps))+(X.shape[1]+(split is not None))*np.log(n)
        rows.append(dict(model=model,first_post_year=YEARS[split] if split is not None else np.nan,bic=bic,rss=rss))
    fit('constant',one[:,None]); fit('linear',np.column_stack([one,time]))
    for j in range(2,n-1):
        post=(time>=j).astype(float)
        fit('step',np.column_stack([one,post]),j)
        fit('linear_plus_step',np.column_stack([one,time,post]),j)
    return pd.DataFrame(rows)

def save(fig,name):
    fig.tight_layout(); fig.savefig(OUT/name,dpi=300,bbox_inches='tight'); plt.close(fig)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    full,audit=load(); audit.to_csv(OUT/'variable_audit.csv',index=False)
    means=[]; steps=[]; candidates=[]; winners=[]; changes=[]
    for group,(lo,hi) in GROUPS.items():
        base=full[full.RIDAGEYR.between(lo,hi)]
        for marker in MARKERS:
            for year in YEARS:
                d=base[base.year==year]; s=d[np.isfinite(d[marker])]
                means.append(dict(age_group=group,marker=marker,year=year,n_eligible=len(d),n_valid=len(s),n_nonpositive=int((s[marker]<=0).sum()),mean=np.average(s[marker],weights=s.WTMEC2YR) if len(s) else np.nan,min=s[marker].min(),max=s[marker].max()))
            y=np.array([r['mean'] for r in means[-10:]])
            if not np.isfinite(y).all():
                steps.append(dict(age_group=group,marker=marker,status='incomplete_cycle_series')); continue
            changes.append(dict(age_group=group,marker=marker,immediate_pct=100*(y[5]/y[4]-1),pre_post_pct=100*(y[5:].mean()/y[:5].mean()-1)))
            f=breaks(y); f.insert(0,'marker',marker); f.insert(0,'age_group',group); candidates.append(f)
            best=f.loc[f.bic.idxmin()].to_dict(); b=f[f.model.isin(['step','linear_plus_step'])]; nb=f[~f.model.isin(['step','linear_plus_step'])]
            best.update(best_break_first_post_year=b.loc[b.bic.idxmin(),'first_post_year'],break_bic_minus_best_no_break=b.bic.min()-nb.bic.min()); winners.append(best)
            s=base[np.isfinite(base[marker])&(base[marker]>0)&base.RIAGENDR.isin([1,2])].copy()
            if set(s.year)!=set(YEARS):
                steps.append(dict(age_group=group,marker=marker,status='incomplete_regression_sample')); continue
            X=np.column_stack([np.ones(len(s)),s.year>=2009,s.RIDAGEYR-s.RIDAGEYR.mean(),s.RIAGENDR==2]).astype(float)
            try:
                r=taylor(full,s,X,np.log(s[marker].to_numpy()))
                steps.append(dict(age_group=group,marker=marker,n=len(s),status='ok' if np.isfinite(r['se']) else 'variance_unavailable',**r))
            except ValueError as e:
                steps.append(dict(age_group=group,marker=marker,status=str(e)))
    m=pd.DataFrame(means); r=pd.DataFrame(steps); b=pd.DataFrame(winners); ch=pd.DataFrame(changes)
    r['contrast']='2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio'
    if not b.empty:
        r=r.merge(b[['age_group','marker','model','first_post_year']].rename(columns={'model':'selected_model','first_post_year':'selected_first_post_year'}),on=['age_group','marker'],how='left')
    m['normalized']=m.groupby(['age_group','marker'])['mean'].transform(lambda x:x/x.iloc[:5].mean(skipna=False))
    m.to_csv(OUT/'cycle_means.csv',index=False); r.to_csv(OUT/'adjusted_period_contrasts.csv',index=False); b.to_csv(OUT/'best_breakpoints.csv',index=False); ch.to_csv(OUT/'changes.csv',index=False)
    if candidates: pd.concat(candidates,ignore_index=True).to_csv(OUT/'breakpoint_candidates.csv',index=False)
    for group in GROUPS:
        fig,ax=plt.subplots(figsize=(11,6))
        for marker,d in m[m.age_group==group].groupby('marker',sort=False):
            ax.plot(d.year,d.normalized,'o-',label=marker,linewidth=2.8 if marker=='Platelets' else 1.2)
        ax.axhline(1,ls=':'); ax.axvspan(2007,2009,alpha=.12); ax.set(xlabel='Cycle start year',ylabel='Mean / 1999-2008 mean',title=group); ax.legend(ncol=2); save(fig,f'normalized_{group}.png')
        fig,ax=plt.subplots(figsize=(9,6)); d=r[r.age_group==group].reset_index(drop=True)
        for i,row in d.iterrows():
            if row.status=='ok': ax.errorbar(row.change_pct,i,xerr=[[row.change_pct-row.ci_lower],[row.ci_upper-row.change_pct]],fmt='o',capsize=3)
            else: ax.text(.02,i,'Unavailable',transform=ax.get_yaxis_transform())
        ax.set_yticks(range(len(d)),d.marker); ax.invert_yaxis(); ax.axvline(0,ls=':'); ax.set(xlabel='Adjusted pre/post-2009 geometric mean difference (%) and 95% CI',title=group+' | 2009–2018 vs 1999–2008'); save(fig,f'forest_{group}.png')
        fig,ax=plt.subplots(figsize=(9,5))
        for marker in ['Platelets','MPV']:
            d=m[(m.age_group==group)&(m.marker==marker)]; ax.plot(d.year,d.normalized,'o-',label=marker)
        ax.axvspan(2007,2009,alpha=.12); ax.axhline(1,ls=':'); ax.set(xlabel='Cycle start year',ylabel='Mean / 1999-2008 mean'); ax.legend(); save(fig,f'platelet_mpv_{group}.png')
    if not b.empty:
        fig,ax=plt.subplots(figsize=(8,6)); grid=np.full((len(MARKERS),len(GROUPS)),np.nan)
        for i,marker in enumerate(MARKERS):
            for j,group in enumerate(GROUPS):
                d=b[(b.marker==marker)&(b.age_group==group)]
                if len(d):
                    row=d.iloc[0]; grid[i,j]=row.first_post_year
                    ax.text(j,i,str(int(row.first_post_year)) if pd.notna(row.first_post_year) else 'No break',ha='center',va='center')
                else: ax.text(j,i,'Unavailable',ha='center',va='center')
        im=ax.imshow(np.ma.masked_invalid(grid),vmin=2003,vmax=2015,aspect='auto',cmap='viridis'); ax.set_xticks(range(len(GROUPS)),list(GROUPS)); ax.set_yticks(range(len(MARKERS)),list(MARKERS)); fig.colorbar(im,ax=ax,label='First post-break year'); save(fig,'breakpoint_heatmap.png')
    (OUT/'notebook_entry.md').write_text('# Step 7: CBC controls\n\nMarker-specific available cases; positive values for log regression only. Full examined PSU structure, two-year MEC weights matching Step 5. BIC search descriptive; Fixed period contrasts are not estimates of abrupt marker-specific breaks. CIs refer to the fixed period contrast. No formal between-marker contrast or multiplicity adjustment. CBC indices are correlated and some are derived from others. All ten CDC codebook headings and methodology notes reviewed; early count units inferred where ambiguous. See variable_audit.csv for URLs, instrument contradictions and marker warnings. Cross-cycle method equivalence is not established; separate laboratory procedure manuals were not reviewed.\n\n'+ch.to_string(index=False)+'\n\n'+r.to_string(index=False)+'\n')
    print(r.to_string(index=False)); print('Results:',OUT)

if __name__=='__main__': main()

