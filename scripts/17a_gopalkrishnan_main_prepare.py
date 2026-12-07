# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas>=2.2", "numpy>=1.26"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""Step 17a: main-analysis cohort, replacing 2017-18 with CDC P_ release."""
from pathlib import Path
import importlib.util
import pandas as pd
import numpy as np
R=Path(__file__).resolve().parents[1]
O=R/'results/17_gopalkrishnan_main'
RAW=R/'nhanes_data/raw/2017P'
BASE=R/'results/09_reproduce_fib4/participants_harmonised.csv'

def read_p_xpt(path):
    """Normalize SAS transport's subnormal near-zero numeric values to zero."""
    frame = pd.read_sas(path, format='xport').rename(columns=str.upper)
    for col in frame.select_dtypes(include=['floating']).columns:
        values = frame[col]
        frame[col] = values.mask(values.notna() & (values.abs() < 1e-30), 0.0)
    return frame


def main():
    if not BASE.exists(): raise SystemExit('Run Step 09b first')
    if not RAW.exists(): raise SystemExit('Missing CDC P_ files in '+str(RAW))
    files={f.stem.upper():read_p_xpt(f)
           for f in RAW.glob('*.xpt') if f.stem.upper().startswith('P_')}
    for key in ('P_DEMO','P_CBC','P_BIOPRO','P_ALQ'):
        if key not in files: raise SystemExit('Missing '+key+'.xpt in '+str(RAW))
    p=files['P_DEMO'].set_index('SEQN').copy()
    if p.index.has_duplicates: raise SystemExit('Duplicate P_DEMO SEQN')
    p['year']=2017
    mapping={'platelets':['LBXPLTSI'],'ast':['LBXSASSI','LBXAST'],
      'alt':['LBXSATSI','LBXALT'],'hbv':['LBDHBG','LBXHBG'],
      'hcv_rna':['LBXHCR'],'hcv_antibody':['LBDHCI','LBDHCV','LBXHCA'],
      'alc_lifetime':['ALQ110'],'alc_year':['ALQ101'],
      'alc_freq':['ALQ120Q'],'alc_unit':['ALQ120U'],
      'alc_qty':['ALQ130'],'alc_category':['ALQ121'],
      'alc_ever2017':['ALQ111'],'waist':['BMXWAIST'],'bp_rx_told':['BPQ040A'],
      **{f'bpsy{i}':[f'BPXOSY{i}'] for i in (1,2,3)},**{f'bpdi{i}':[f'BPXODI{i}'] for i in (1,2,3)}}
    audit=[]
    for field,aliases in mapping.items():
        matches=[(name,col,t) for col in aliases for name,t in files.items() if col in t]
        if matches:
            name,col,t=matches[0]
            if t.SEQN.duplicated().any(): raise SystemExit('Duplicate SEQN in '+name)
            p[field]=t.set_index('SEQN')[col].reindex(p.index)
            audit.append((field,name,col,'review' if len(matches)>1 else 'candidate'))
        else:
            p[field]=np.nan; audit.append((field,'','','missing'))
    for field in ('platelets','ast','alt','hbv'):
        if p[field].notna().sum()==0: raise SystemExit('P_ '+field+' missing; check CDC files and mapping')
    if p['hcv_rna'].notna().sum()==0 and p['hcv_antibody'].notna().sum()==0:
        raise SystemExit('P_ HCV testing missing')
    if p['alc_category'].notna().sum()==0 and p['alc_freq'].notna().sum()==0:
        raise SystemExit('P_ alcohol frequency missing')
    if p['alc_qty'].notna().sum()==0:
        raise SystemExit('P_ alcohol quantity missing; review P_ALQ codebook')
    if 'WTMECPRP' not in p: raise SystemExit('Missing WTMECPRP')
    # Mean of the oscillometric readings, as Step 09b does for 1999-2018 (diastolic 0 treated as missing).
    p['bpsy']=p[['bpsy1','bpsy2','bpsy3']].mean(axis=1); p['bpdi']=p[['bpdi1','bpdi2','bpdi3']].mask(p[['bpdi1','bpdi2','bpdi3']].eq(0)).mean(axis=1)
    p['WTMEC4YR']=np.nan
    # Temporary valid weight for shared Step16a cohort code; replace below.
    p['WTMEC2YR']=p['WTMECPRP']
    p=p.reset_index()
    old=pd.read_csv(BASE,low_memory=False)
    old=old[old.year<2017].copy()
    if set(old.SEQN)&set(p.SEQN): raise SystemExit('Overlapping identifiers')
    combined=pd.concat([old,p],ignore_index=True,sort=False)
    O.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(audit,columns=['field','file','variable','status']).to_csv(O/'p_variable_mapping_REVIEW.csv',index=False)
    combined.to_csv(O/'main_harmonised.csv',index=False)
    spec=importlib.util.spec_from_file_location('step16a',R/'scripts/16a_gopalkrishnan_prepare.py')
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    m.SRC=O/'main_harmonised.csv';m.OUT=O
    m.PERIODS={'1999-2004':[1999,2001,2003],
               '2005-2012':[2005,2007,2009,2011],
               '2013-2020':[2013,2015,2017]}
    m.main()
    d=pd.read_csv(O/'participants.csv')
    # The first two eras retain Step16a's correct equal-duration weights.
    # Last era is 2 + 2 + 3.2 = 7.2 years, per CDC guidance.
    for year in (2013,2015):
        mask=d.year.eq(year)
        d.loc[mask,'weight']*=3*(2/7.2)
    mask=d.year.eq(2017)
    d.loc[mask,'weight']=d.loc[mask,'SEQN'].map(p.set_index('SEQN')['WTMECPRP'])*(3.2/7.2)
    d.to_csv(O/'participants.csv',index=False)
    # Final, independently calculated audit after 2013-2020 weights are corrected.
    checks=[]
    for variant in ('exclude_unknown','exclude_positive_only'):
        eligible=d[d['eligible_'+variant].eq(1)]
        for period in ('1999-2004','2005-2012','2013-2020'):
            for group in ('increased','not_increased'):
                sub=eligible[eligible.period.eq(period)&eligible.alcohol_group.eq(group)]
                checks.append({'variant':variant,'period':period,'alcohol_group':group,
                    'n':len(sub),'high_fib4_cases':int(sub.high_fib4.eq(1).sum()),
                    'sum_survey_weights':sub.weight.sum()})
    pd.DataFrame(checks).to_csv(O/'main_cohort_audit.csv',index=False)
    (O/'methods_notes.txt').write_text(
      'CDC P_ combined 2017-March 2020 replaces 2017-18 J data.\n'
      '2013-16 weights 2/7.2; P_ weights 3.2/7.2.\n'
      'P_ALQ (ALQ121, ALQ130, ALQ111) and hepatitis codes (LBDHBG, LBXHCR) checked against CDC codebooks on 2026-12-05.\n'
      'Alcohol ALQ121 category upper ends (assumed rule); participants whose metabolic syndrome cannot be classified excluded (inferred rule), Step16a.\n'
      'Step16a flow.csv is preliminary; use final participants.csv for cohort counts.\n')
    print('Created',O/'participants.csv')
if __name__=='__main__':main()
