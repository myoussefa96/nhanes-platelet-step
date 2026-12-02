# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas>=2.2", "numpy>=1.26", "matplotlib>=3.8"]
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
    main=factors[(factors.age_group=='age20plus')&(factors.method=='age_sex')].iloc[0]
    child=factors[(factors.age_group=='age6to19')&(factors.method=='age_sex')].iloc[0]
    if not 0<main.observed_ratio<1: raise ValueError('Primary estimate is not a decline; review before defining scenarios')
    scenarios=[]
    def scenario(name,r,source):
        if not np.isfinite(r) or r<=0: return
        scenarios.append(dict(scenario=name,assumed_artificial_decline_pct=100*(1-r),platelet_multiplier=1/r,fib4_multiplier=r,first_post_year=2009,source=source))
    scenario('none',1,'No bias assumed')
    for p in [.25,.5,.75,1]: scenario(f'adult_fraction_{int(p*100)}',1-p*(1-main.observed_ratio),'Fraction of adult estimated proportional decline attributed to bias')
    for p in [.05,.08,.15]: scenario(f'fixed_{int(p*100)}pct',1-p,'Prespecified sensitivity assumption')
    scenario('child_full',child.observed_ratio,'Pediatric age-sex contrast')
    scenario('adult_ci_lower_decline',main.ratio_ci_upper,'Adult regression upper ratio confidence limit; conditional on full bias')
    scenario('adult_ci_upper_decline',main.ratio_ci_lower,'Adult regression lower ratio confidence limit; conditional on full bias')
    sc=pd.DataFrame(scenarios); sc.to_csv(OUT/'sensitivity_scenarios.csv',index=False)
    # Positive multiplicative scaling commutes with weighted means and inverse-CDF quantiles.
    # No participant data need to be rewritten; the same multiplier applies to both groups.
    d=cycle[cycle.age_group.isin(GROUPS)].merge(sc[['scenario','platelet_multiplier']],how='cross')
    d['observed']=d.value; d['corrected']=d.value*np.where(d.year>=2009,d.platelet_multiplier,1)
    d[d.metric=='mean'].to_csv(OUT/'corrected_cycle_means.csv',index=False)
    d[d.metric!='mean'].to_csv(OUT/'corrected_percentiles.csv',index=False)
    residual=[]
    for (g,m,s),h in d.groupby(['age_group','metric','scenario']):
        a,b=ratio(h[['year','corrected']].rename(columns={'corrected':'value'})); residual.append(dict(age_group=g,metric=m,scenario=s,immediate_pct=100*(a-1),pre_post_pct=100*(b-1)))
    pd.DataFrame(residual).to_csv(OUT/'residual_discontinuity.csv',index=False)
    fig,ax=plt.subplots(figsize=(9,5)); h=factors[~factors.method.str.startswith('P')]
    for i,g in enumerate(GROUPS):
        z=h[h.age_group==g]; ax.scatter(z.multiplier,np.arange(len(z))+.15*i,label=g)
    ax.set_yticks(range(len(z)),z.method); ax.axvline(1,ls='--'); ax.set_xlabel('Hypothetical platelet multiplier'); ax.legend(); save(fig,'correction_factor_comparison.png')
    for g,label in zip(GROUPS,['adults','children']):
        fig,ax=plt.subplots(); h=d[(d.age_group==g)&(d.metric=='mean')]
        for s in ['none','adult_fraction_50','adult_fraction_100','child_full']:
            z=h[h.scenario==s].sort_values('year'); ax.plot(z.year,z.corrected,marker='o',label=s)
        ax.axvline(2008,ls='--'); ax.set_ylabel('Platelets (10^9/L)'); ax.legend(); save(fig,f'observed_vs_corrected_{label}.png')
        fig,ax=plt.subplots(); h=d[(d.age_group==g)&(d.metric!='mean')&(d.scenario=='adult_fraction_100')]
        for m,z in h.groupby('metric'):
            z=z.sort_values('year'); baseline=z.loc[z.year<2009,'observed'].mean(); ax.plot(z.year,z.corrected/baseline,marker='o',label=m)
        ax.axhline(1,ls='--'); ax.axvline(2008,ls=':'); ax.set_ylabel('Corrected percentile / pre-period mean'); ax.legend(); save(fig,f'corrected_percentile_trends_{label}.png')
    (OUT/'notebook_entry.md').write_text('# Step 8: Hypothetical correction scenarios\n\nPrimary scenario: adult age-sex adjusted geometric mean ratio from Step 5; same multiplier for adults and children. Partial scenarios attribute a fraction of the proportional decline to bias. Regression confidence limits are conditional on model, breakpoint and full-bias assumption; they are not calibration uncertainty bounds. Descriptive mean and percentile ratios use equal cycle averages, not pooled quantiles. Step 5 weighting convention inherited. Percentile-specific factors are diagnostics only, not individual correction rules. Scaling summaries is exact for positive constant multipliers; apparent alignment is not independent validation. No raw measurements modified.\n\n'+sc.to_string(index=False)+'\n')
    print(sc.to_string(index=False)); print('Results:',OUT)
if __name__=='__main__': main()

