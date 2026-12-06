# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas>=2.2", "numpy>=1.26", "matplotlib>=3.8"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""Hypothetical multiplicative platelet corrections; not laboratory calibration."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
RESULTS=ROOT/'results'; OUT=RESULTS/'08_correction_factors'
YEARS=list(range(1999,2018,2)); GROUPS=['age20plus','age6to19']

def read(folder,name):
    p=RESULTS/folder/name
    if not p.is_file(): raise FileNotFoundError(f'{p}: run the preceding analysis first')
    return pd.read_csv(p)

def ratio(s):
    s=s.set_index('year').value.reindex(YEARS)
    if s.isna().any() or (s<=0).any(): raise ValueError('Missing or nonpositive cycle estimate')
    return s.loc[2009]/s.loc[2007], s.iloc[5:].mean()/s.iloc[:5].mean()

def save(fig,name):
    fig.tight_layout(); fig.savefig(OUT/name,dpi=300,bbox_inches='tight'); plt.close(fig)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    cycle=read('05_breakpoint','cycle_estimates.csv')
    reg=read('05_breakpoint','regression_results.csv')
    std=read('06_standardisation','changes.csv')
    pct=read('04_percentiles','percentile_ratios.csv')
    rows=[]
    def add(group,method,r,low=np.nan,high=np.nan):
        if not np.isfinite(r) or r<=0: raise ValueError(f'Invalid ratio: {group} {method}')
        rows.append(dict(age_group=group,method=method,observed_ratio=r,change_pct=100*(r-1),multiplier=1/r,ratio_ci_lower=low,ratio_ci_upper=high,multiplier_ci_lower=1/high if high>0 else np.nan,multiplier_ci_upper=1/low if low>0 else np.nan))
    for group in GROUPS:
        c=cycle[(cycle.age_group==group)&(cycle.metric=='mean')]
        a,b=ratio(c); add(group,'mean_immediate',a); add(group,'mean_pre_post',b)
        for model in ['age_sex','age_sex_time','age_sex_nonlinear']:
            h=reg[(reg.age_group==group)&(reg.model==model)&(reg.variance_method=='stratified_taylor')]
            if len(h)!=1: raise ValueError(f'Expected one regression row: {group} {model}')
            h=h.iloc[0]; add(group,model,1+h.change_pct/100,1+h.ci_lower/100,1+h.ci_upper/100)
        h=std[(std.age_group==group)&(std.model=='age_sex_race')]
        if len(h)!=1: raise ValueError('Missing standardisation result')
        add(group,'standardised_pre_post',1+h.iloc[0].pre_post_pct/100)
        for h in pct[pct.age_group==group].itertuples():
            add(group,f'P{h.percentile:g}_immediate',h.ratio_2009_2007)
            add(group,f'P{h.percentile:g}_pre_post',h.ratio_after_before)
    factors=pd.DataFrame(rows); factors.to_csv(OUT/'correction_factors.csv',index=False)
    factors[factors.method.isin(['age_sex','age_sex_time','age_sex_nonlinear'])].to_csv(OUT/'correction_uncertainty.csv',index=False)
    adult=factors[(factors.age_group=='age20plus')&(factors.method=='age_sex')].iloc[0]
    child=factors[(factors.age_group=='age6to19')&(factors.method=='age_sex')].iloc[0]
    if not 0<adult.observed_ratio<1: raise ValueError('Primary estimate is not a decline; review before defining scenarios')
    primary_label='Estimated correction, assuming the 2009–10 step is entirely non-biological'
    scenarios=[]
    def scenario(name,r,source):
        if not np.isfinite(r) or r<=0: return
        scenarios.append(dict(scenario=name,assumed_artificial_decline_pct=100*(1-r),platelet_multiplier=1/r,fib4_multiplier=r,first_post_year=2009,source=source))
    scenario('none',1,'No bias assumed')
    scenario('boundary_86',1/1.10627,'Fixed boundary-based sensitivity: platelet multiplier 1.10627 from 2009; hypothetical, not validated calibration')
    for p in [.25,.5,.75,1]: scenario(f'adult_fraction_{int(p*100)}',1-p*(1-adult.observed_ratio),primary_label if p==1 else 'Fraction of adult estimated proportional decline attributed to bias')
    for p in [.05,.08,.15]: scenario(f'fixed_{int(p*100)}pct',1-p,'Illustrative sensitivity values')
    scenario('child_full',child.observed_ratio,'Pediatric age-sex contrast')
    scenario('adult_ci_lower_decline',adult.ratio_ci_upper,'Adult regression upper ratio confidence limit; conditional on full bias')
    scenario('adult_ci_upper_decline',adult.ratio_ci_lower,'Adult regression lower ratio confidence limit; conditional on full bias')
    sc=pd.DataFrame(scenarios); sc.to_csv(OUT/'sensitivity_scenarios.csv',index=False)
    # Alternative person-level lookup scenarios. Never silently substitute missing estimates.
    sub=read('06_standardisation','subgroup_steps.csv')
    ages=sub[(sub.age_group=='age20plus')&(sub.variable=='age_band')].copy()
    bands=['20-39','40-59','60-79','80+']
    if len(ages)!=4 or set(ages.label)!=set(bands) or not ages.status.eq('ok').all():
        raise ValueError('Incomplete or failed adult age-band regression estimates')
    ages=ages.set_index('label').loc[bands].reset_index().rename(columns={'label':'age_band'})
    ages['age_min']=[20,40,60,80]; ages['age_max']=[39,59,79,np.inf]
    ages['observed_ratio']=1+ages.change_pct/100
    ages['platelet_multiplier']=1/ages.observed_ratio
    ages['multiplier_ci_lower']=1/(1+ages.ci_upper/100)
    ages['multiplier_ci_upper']=1/(1+ages.ci_lower/100)
    ages['first_post_year']=2009
    ages['scenario']='adult_age_specific'
    ages.to_csv(OUT/'age_specific_factors.csv',index=False)
    q=pct.copy().sort_values(['age_group','percentile'])
    for g in GROUPS:
        h=q[q.age_group==g]
        if list(h.percentile)!=[5,10,25,50,75,90,95]: raise ValueError(f'Incomplete percentile lookup: {g}')
        if not (np.diff(h.mean_after)>0).all() or not (np.diff(h.mean_before)>0).all():
            raise ValueError(f'Non-increasing percentile anchors: {g}')
    q['observed_ratio']=q.ratio_after_before
    q['platelet_multiplier']=1/q.observed_ratio
    q['observed_platelet_anchor']=q.mean_after
    q['target_platelet_anchor']=q.mean_before
    q['first_post_year']=2009
    q['scenario']='percentile_'+q.age_group
    q.to_csv(OUT/'percentile_factors.csv',index=False)
    c=cycle[(cycle.age_group=='age6to19')&(cycle.metric=='mean')].set_index('year').value.reindex(YEARS)
    baseline=c.loc[1999:2007].mean()
    cy=pd.DataFrame({'year':YEARS,'child_cycle_mean':c.values,'child_pre_mean':baseline})
    cy['observed_ratio']=cy.child_cycle_mean/baseline
    cy['platelet_multiplier']=np.where(cy.year>=2009,1/cy.observed_ratio,1.)
    cy['scenario']='child_cycle_specific'
    cy.to_csv(OUT/'cycle_specific_factors.csv',index=False)
    for h in [ages,q,cy]:
        if not np.isfinite(h.platelet_multiplier).all() or not h.platelet_multiplier.gt(0).all():
            raise ValueError('Invalid lookup multiplier')
    manifest=pd.DataFrame([
        dict(scenario='adult_age_specific',lookup='age_specific_factors.csv',rule='Adult age band; inclusive bounds; pre-2009 unchanged'),
        dict(scenario='percentile_age20plus',lookup='percentile_factors.csv',rule='Adult anchors: interpolate corrected platelet values linearly between observed anchors; constant endpoint multiplier outside P5-P95; pre-2009 unchanged'),
        dict(scenario='child_cycle_specific',lookup='cycle_specific_factors.csv',rule='Apply pediatric cycle multiplier to adults in matching survey cycle; pre-2009 unchanged')])
    manifest.to_csv(OUT/'lookup_scenarios.csv',index=False)
    # Supplementary checks only: constant scaling of summaries is exact by construction.
    supp=OUT/'supplementary'; supp.mkdir(exist_ok=True)
    d=cycle[cycle.age_group.isin(GROUPS)].merge(sc[['scenario','platelet_multiplier']],how='cross')
    d['observed']=d.value; d['corrected']=d.value*np.where(d.year>=2009,d.platelet_multiplier,1)
    d[d.metric=='mean'].to_csv(supp/'corrected_cycle_means.csv',index=False)
    d[d.metric!='mean'].to_csv(supp/'corrected_percentiles.csv',index=False)
    fig,ax=plt.subplots(figsize=(9,5)); h=factors[~factors.method.str.startswith('P')]
    for i,g in enumerate(GROUPS):
        z=h[h.age_group==g]; ax.scatter(z.multiplier,np.arange(len(z))+.15*i,label=g)
    ax.set_yticks(range(len(z)),z.method); ax.axvline(1,ls='--'); ax.set_xlabel('Hypothetical platelet multiplier'); ax.set_title(primary_label,fontsize=9,wrap=True); ax.legend(); save(fig,'correction_factor_comparison.png')
    for g,label in zip(GROUPS,['adults','children']):
        fig,ax=plt.subplots(); h=d[(d.age_group==g)&(d.metric=='mean')]
        for s in ['none','adult_fraction_50','adult_fraction_100','child_full']:
            z=h[h.scenario==s].sort_values('year'); ax.plot(z.year,z.corrected,marker='o',label=primary_label if s=='adult_fraction_100' else s)
        ax.set_title('Supplementary: alignment by construction'); ax.axvline(2008,ls='--'); ax.set_ylabel('Platelets (10^9/L)'); ax.legend(); save(fig,f'supplementary/observed_vs_corrected_{label}.png')
        fig,ax=plt.subplots(); h=d[(d.age_group==g)&(d.metric!='mean')&(d.scenario=='adult_fraction_100')]
        for m,z in h.groupby('metric'):
            z=z.sort_values('year'); baseline=z.loc[z.year<2009,'observed'].mean(); ax.plot(z.year,z.corrected/baseline,marker='o',label=m)
        ax.axhline(1,ls='--'); ax.axvline(2008,ls=':'); ax.set_title(primary_label,fontsize=9,wrap=True); ax.set_ylabel('Corrected percentile / pre-period mean'); ax.legend(); save(fig,f'supplementary/corrected_percentile_trends_{label}.png')
    (OUT/'notebook_entry.md').write_text(
        '# Step 8: Hypothetical measurement-bias scenarios\n\n'+primary_label+'. Adult age-sex adjusted geometric mean ratio from Step 5. Partial scenarios attribute a fraction of the proportional decline to bias. Fixed 5/8/15% values are illustrative, not prespecified. Regression confidence limits are conditional on model, breakpoint and full-bias assumption; they are not calibration uncertainty bounds. Step 5 weighting convention inherited.\n\n'
        'Age-specific scenario uses adult age-band regressions from Step 6. Percentile scenario uses equal-cycle average post-period quantiles as observed anchors and pre-period quantiles as target anchors, not pooled quantiles. For a post-2009 adult platelet value, linearly interpolate target values between observed anchors; outside P5-P95 multiply by the nearest endpoint multiplier. This monotone mapping avoids rank reversals; do not interpolate multipliers directly. Pediatric anchors are retained for exploratory use. No uncertainty intervals are available for the percentile lookup.\n\n'
        'Cycle-specific scenario uses the pediatric mean in each cycle relative to the equal-cycle pre-2009 pediatric mean; apply the reciprocal to adult platelets in the same cycle. This assumes pediatric secular variation is non-biological and transferable to adults; neither assumption is established. Factors are not clipped to one.\n\n'
        'Supplementary constant-scaling plots illustrate arithmetic consequences, not independent validation. No raw measurements modified. Residual discontinuity output discontinued. Existing outputs from older runs may remain on disk.\n\n'
        +sc.to_string(index=False)+'\n\n'+manifest.to_string(index=False)+'\n\n'+ages[['age_band','platelet_multiplier','multiplier_ci_lower','multiplier_ci_upper']].to_string(index=False)+'\n',encoding='utf-8')
    print(sc.to_string(index=False)); print('Results:',OUT)
if __name__=='__main__': main()
