# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas", "numpy"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""Explicit candidate cohort for the Lee et al. reproduction; approval required.
Lee et al. state "without viral hepatitis" and the NCEP ATP III cut-offs but not how untested participants
or missing metabolic-syndrome components were handled. Two rules were therefore chosen because they
reproduce the published group sizes in a search over plausible choices (2026-12-07): exclude only
confirmed hepatitis (HBsAg positive or HCV positive), keeping participants without a result; and classify
metabolic syndrome only when all five components are measured. They are inferred, not stated by the authors."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'results/09_reproduce_fib4'
def main():
    p=argparse.ArgumentParser(); p.add_argument('--approve-candidate-rules',action='store_true'); p.add_argument('--scenario',choices=['mec','fasting'],default='mec'); a=p.parse_args()
    if not a.approve_candidate_rules: raise SystemExit('Review mappings and candidate rules in this script first; then use --approve-candidate-rules. Author protocol not confirmed.')
    d=pd.read_csv(OUT/'participants_harmonised.csv'); n=len(d); male=d.RIAGENDR.eq(1); sexok=d.RIAGENDR.isin([1,2]); d['age45']=np.where(d.RIDAGEYR.notna(),(d.RIDAGEYR>=45).astype(int),np.nan); d['sex']=d.RIAGENDR
    def flag(x,yes): return pd.Series(np.where(x.notna(),yes(x).astype(float),np.nan),index=d.index)
    def med(x,history):
        return x.map({1:1,2:0}).mask(x.isna() & history.eq(2),0)
    # BPQ050A (taking BP medicine now) is skipped when BPQ040A = 2 (never told to take it): not on treatment.
    # DIQ070/DIQ050 (diabetes pills/insulin now) not asked although DIQ010 was answered (1-3): not on treatment.
    def either(*xs):
        z=pd.concat(xs,axis=1); return pd.Series(np.where(z.eq(1).any(axis=1),1,np.where(z.eq(0).all(axis=1),0,np.nan)),index=d.index)
    freq=d.alc_freq.where(d.alc_freq.between(0,365))*d.alc_unit.map({1:52,2:12,3:1}); qty=d.alc_qty.where(d.alc_qty.between(1,95)); grams=freq*qty*14/365
    grams=grams.mask(d.alc_freq.eq(0),0)
    grams=grams.mask(d.alc_year.eq(2)&d.alc_lifetime.eq(2)&grams.isna(),0)
    # 2017 frequency categories approximate annual occasions, explicitly a candidate rule.
    recent=d.year.eq(2017); annual=d.alc_category.map({0:0,1:365,2:286,3:182,4:104,5:52,6:30,7:12,8:9,9:4.5,10:1.5}); grams.loc[recent]=(annual*qty*14/365).mask(annual.eq(0)|d.alc_ever2017.eq(2),0).loc[recent]
    d['alcohol']=np.select([grams.eq(0),grams.gt(np.where(male,42,28))&sexok,grams.gt(0)&sexok],['none','heavy','nonheavy'],default='unknown')
    d['smoking']=np.where(d.smoke100.eq(2),0,np.where(d.smoke100.eq(1)&d.smokenow.isin([1,2]),1,np.where(d.smoke100.eq(1)&d.smokenow.eq(3),0,np.nan)))
    d.assign(freq_missing=d.alc_freq.isna()).groupby(['year','alc_year','alc_lifetime','freq_missing'],dropna=False).size().rename('n').reset_index().to_csv(OUT/'alcohol_skip_diagnostics.csv',index=False)
    # MEC candidate uses routine chemistry when fasting measurements are absent; not confirmed author method.
    trig=d.trig.combine_first(d.trig_serum) if a.scenario=='mec' else d.trig
    glucose=d.glucose.combine_first(d.glucose_serum) if a.scenario=='mec' else d.glucose
    components=pd.DataFrame({'waist':flag(d.waist,lambda x:x>np.where(male,102,88)).where(sexok),'hdl':flag(d.hdl,lambda x:x<np.where(male,40,50)).where(sexok),'trig':flag(trig,lambda x:x>=150),'bp':either(flag(d.bpsy,lambda x:x>=130),flag(d.bpdi,lambda x:x>=85),med(d.bpmed,d.bp_history).mask(d.bpmed.isna()&d.bp_rx_told.eq(2),0)),'glucose':either(flag(glucose,lambda x:x>=100),med(d.diabpill,d.diabetes_history).mask(d.diabpill.isna()&d.diabetes_history.isin([1,2,3]),0),med(d.insulin,d.diabetes_history).mask(d.insulin.isna()&d.diabetes_history.isin([1,2,3]),0))})
    # Complete case: metabolic syndrome is classified only when all five components are measured (inferred rule).
    complete=components.notna().all(axis=1)
    d['mets']=np.select([complete&components.eq(1).sum(axis=1).ge(3),complete],['yes','no'],default='unknown')
    # Candidate RNA-first rule; antibody fallback when RNA absent. Codes require cycle-specific review.
    hcv=np.select([d.hcv_rna.eq(1),d.hcv_rna.isin([2,3]),d.hcv_rna.isna()&d.hcv_antibody.eq(2),d.year.eq(2003)&d.hcv_antibody.eq(1)],['positive','negative','negative','positive'],default='unknown')
    # In later cycles RNA code 3 denotes a negative antibody screen (not RNA-positive).
    d['hcv_status']=hcv
    # Exclude only confirmed hepatitis B or C; participants without a result are kept (inferred rule).
    hepatitis_free=~(d.hbv.eq(1)|d.hcv_status.eq('positive'))
    d.assign(hepatitis_free=hepatitis_free).groupby(['year','hbv','hcv_rna','hcv_antibody','hcv_status','hepatitis_free'],dropna=False).size().rename('n').reset_index().to_csv(OUT/'hepatitis_diagnostics.csv',index=False)
    d['period']=(1999+4*((d.year-1999)//4)).astype(str)+'-'+(2002+4*((d.year-1999)//4)).astype(str)
    d['weight']=np.where(d.year<2003,d.WTMEC4YR,d.WTMEC2YR/2) if a.scenario=='mec' else np.where(d.year<2003,d.fastw4,d.fastw2/2); d['stratum']=d.SDMVSTRA; d['psu']=d.SDMVPSU
    valid=d[['RIDAGEYR','ast','alt','platelets']].notna().all(axis=1)&d.alt.gt(0)&d.platelets.gt(0)&d.ast.ge(0)
    d['fib4']=(d.RIDAGEYR*d.ast/(d.platelets*np.sqrt(d.alt.where(d.alt>0)))).where(valid); d['high']=np.where(valid,d.fib4.gt(2.67).astype(int),np.nan)
    design=d.RIDSTATR.eq(2)&d.weight.ge(1e-70)&d.stratum.notna()&d.psu.notna(); eligible=design.copy(); flow=[]
    for label,rule in [('design',design),('adult',d.RIDAGEYR.ge(20)&sexok),('hepatitis_free',hepatitis_free),('alcohol_known',d.alcohol.ne('unknown')),('mets_known',d.mets.ne('unknown')),('smoking_known',d.smoking.notna()),('fib4_valid',valid)]:
        eligible &= rule
        for y,s in d.groupby('year'): flow.append(dict(year=y,stage=label,n=int(eligible.loc[s.index].sum())))
    d['eligible']=eligible.astype(int); d['scenario']=a.scenario; pd.DataFrame(flow).to_csv(OUT/('sample_flow.csv' if a.scenario=='mec' else f'sample_flow_{a.scenario}.csv'),index=False); components.assign(year=d.year).groupby('year').agg(lambda x:x.isna().sum()).to_csv(OUT/('component_missingness.csv' if a.scenario=='mec' else f'component_missingness_{a.scenario}.csv'))
    diagnostics=[]
    mec=d.RIDSTATR.eq(2)&d.WTMEC2YR.ge(1e-70)&d.RIDAGEYR.ge(20)
    fasting=pd.Series(np.where(d.year<2003,d.fastw4,d.fastw2),index=d.index).ge(1e-70)
    for label,mask in [('all',pd.Series(True,index=d.index)),('mec_adult',mec),('valid_fib4_adult',mec&valid),('fasting_adult',mec&fasting),('nonfasting_adult',mec&~fasting)]:
        for y in sorted(d.year.unique()):
            z=components.loc[mask&d.year.eq(y)]
            for col in z:
                diagnostics.append(dict(year=y,population=label,component=col,n=len(z),missing=int(z[col].isna().sum()),available=int(z[col].notna().sum()),missing_pct=100*z[col].isna().mean()))
    pd.DataFrame(diagnostics).to_csv(OUT/f'component_missingness_detailed_{a.scenario}.csv',index=False)
    d.loc[design].to_csv(OUT/f'participants_analysis_population_{a.scenario}.csv',index=False);
    if a.scenario=='mec': d.loc[design].to_csv(OUT/'participants_analysis_population.csv',index=False)
    print('Eligible:',eligible.sum(), 'of',n,'; '+a.scenario+' candidate, not confirmed author cohort')
    empty=sorted(set(d.year)-set(d.loc[eligible,'year']))
    if empty: raise SystemExit(f'Empty eligible cycles: {empty}; inspect diagnostics before modelling.')
if __name__=='__main__': main()
