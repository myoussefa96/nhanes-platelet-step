# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas", "numpy"]
# ///
"""Explicit candidate cohort; approval required. No outcome-driven tuning."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'results/09_reproduce_fib4'
def main():
    p=argparse.ArgumentParser(); p.add_argument('--approve-candidate-rules',action='store_true'); a=p.parse_args()
    if not a.approve_candidate_rules: raise SystemExit('Review mappings and candidate rules in this script first; then use --approve-candidate-rules. Author protocol not confirmed.')
    d=pd.read_csv(OUT/'participants_harmonised.csv'); n=len(d); male=d.RIAGENDR.eq(1); sexok=d.RIAGENDR.isin([1,2]); d['age45']=np.where(d.RIDAGEYR.notna(),(d.RIDAGEYR>=45).astype(int),np.nan); d['sex']=d.RIAGENDR
    def flag(x,yes): return pd.Series(np.where(x.notna(),yes(x).astype(float),np.nan),index=d.index)
    def med(x,history):
        return x.map({1:1,2:0}).mask(x.isna() & history.eq(2),0)
    def either(*xs):
        z=pd.concat(xs,axis=1); return pd.Series(np.where(z.eq(1).any(axis=1),1,np.where(z.eq(0).all(axis=1),0,np.nan)),index=d.index)
    freq=d.alc_freq.where(d.alc_freq.between(0,365))*d.alc_unit.map({1:52,2:12,3:1}); qty=d.alc_qty.where(d.alc_qty.between(1,95)); grams=freq*qty*14/365
    grams=grams.mask(d.alc_freq.eq(0),0)
    grams=grams.mask(d.alc_year.eq(2)&d.alc_lifetime.eq(2)&grams.isna(),0)
    # 2017 frequency categories approximate annual occasions, explicitly a candidate rule.
    recent=d.year.eq(2017); annual=d.alc_category.map({0:0,1:365,2:286,3:182,4:104,5:52,6:30,7:12,8:9,9:4.5,10:1.5}); grams.loc[recent]=(annual*qty*14/365).mask(annual.eq(0)|d.alc_ever2017.eq(2),0).loc[recent]
    d['alcohol']=np.select([grams.eq(0),grams.gt(np.where(male,42,28))&sexok,grams.gt(0)&sexok],['none','heavy','nonheavy'],default='unknown')
    d['smoking']=np.where(d.smoke100.eq(2),0,np.where(d.smoke100.eq(1)&d.smokenow.isin([1,2]),1,np.where(d.smoke100.eq(1)&d.smokenow.eq(3),0,np.nan)))
    # Fasting glucose/triglycerides exist only in the fasting subsample; otherwise use the non-fasting
    # serum values from the standard biochemistry panel (LBXSGL, LBXSTR). Lee et al.'s MetS share
    # (~40%, n = 16,740 of 42,224) requires values for nearly everyone. Thresholds are fasting ones.
    d['glucose_fasting_source']=d.glucose.notna()
    d['glucose']=d.glucose.fillna(d.glucose_serum); d['trig']=d.trig.fillna(d.trig_serum)
    components=pd.DataFrame({'waist':flag(d.waist,lambda x:x>np.where(male,102,88)).where(sexok),'hdl':flag(d.hdl,lambda x:x<np.where(male,40,50)).where(sexok),'trig':flag(d.trig,lambda x:x>=150),'bp':either(flag(d.bpsy,lambda x:x>=130),flag(d.bpdi,lambda x:x>=85),med(d.bpmed,d.bp_history)),'glucose':either(flag(d.glucose,lambda x:x>=100),med(d.diabpill,d.diabetes_history),med(d.insulin,d.diabetes_history))})
    # NCEP ATP III: yes if >= 3 components met; no if >= 3 known not met (cannot reach 3);
    # otherwise undeterminable and excluded at the mets_known stage.
    d['mets']=np.select([components.eq(1).sum(axis=1)>=3,components.eq(0).sum(axis=1)>=3],['yes','no'],default='unknown')
    # Candidate hepatitis rule: negative HBsAg and no current HCV infection. HCV RNA is used where
    # measured (1999-2012: only in antibody-positive people; 2013-2018: code 3 = negative antibody
    # screen, so RNA not tested); where RNA is missing, a negative HCV antibody counts.
    hcv_free=d.hcv_rna.isin([2,3])|(d.hcv_rna.isna()&d.hcv_antibody.eq(2))
    hepatitis_free=d.hbv.eq(2)&hcv_free
    d['period']=(1999+4*((d.year-1999)//4)).astype(str)+'-'+(2002+4*((d.year-1999)//4)).astype(str)
    # Exam (MEC) weights, no fasting restriction: Lee et al. report n = 42,224, which only the full
    # examined sample can give (fasting subsample: ~19,400). 1999-2002 pooled with WTMEC4YR (CDC rule).
    d['weight']=np.where(d.year<2003,d.WTMEC4YR,d.WTMEC2YR/2); d['stratum']=d.SDMVSTRA; d['psu']=d.SDMVPSU
    valid=d[['RIDAGEYR','ast','alt','platelets']].notna().all(axis=1)&d.alt.gt(0)&d.platelets.gt(0)&d.ast.ge(0)
    d['fib4']=(d.RIDAGEYR*d.ast/(d.platelets*np.sqrt(d.alt.where(d.alt>0)))).where(valid); d['high']=np.where(valid,d.fib4.gt(2.67).astype(int),np.nan)
    design=d.RIDSTATR.eq(2)&d.weight.ge(1e-70)&d.stratum.notna()&d.psu.notna(); eligible=design.copy(); flow=[]
    for label,rule in [('design',design),('adult',d.RIDAGEYR.ge(20)&sexok),('hepatitis_free',hepatitis_free),('alcohol_known',d.alcohol.ne('unknown')),('mets_known',d.mets.ne('unknown')),('smoking_known',d.smoking.notna()),('fib4_valid',valid)]:
        eligible &= rule
        for y,s in d.groupby('year'): flow.append(dict(year=y,stage=label,n=int(eligible.loc[s.index].sum())))
    d['eligible']=eligible.astype(int); pd.DataFrame(flow).to_csv(OUT/'sample_flow.csv',index=False); components.assign(year=d.year).groupby('year').agg(lambda x:x.isna().sum()).to_csv(OUT/'component_missingness.csv')
    d.loc[design].to_csv(OUT/'participants_analysis_population.csv',index=False); print('Eligible:',eligible.sum(), 'of',n,'; MEC-weight candidate, not confirmed author cohort')
if __name__=='__main__': main()

