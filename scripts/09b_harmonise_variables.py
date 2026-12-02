# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas", "numpy"]
# ///
"""Build auditable candidate harmonisation. Requires investigator review before modelling."""
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'results/09_reproduce_fib4'; RAW=ROOT/'nhanes_data/raw'
def main():
    OUT.mkdir(parents=True,exist_ok=True); frames=[]; audit=[]
    for y in range(1999,2018,2):
        files={p.stem.upper():pd.read_sas(p,format='xport').rename(columns=str.upper) for p in (RAW/str(y)).glob('*.xpt')}
        demo=[d for n,d in files.items() if n.startswith('DEMO')]
        if len(demo)!=1: raise ValueError(f'{y}: expected one DEMO')
        d=demo[0].copy().set_index('SEQN'); d['year']=y
        def get(name,*aliases):
            candidates=[(n,c,t) for c in aliases for n,t in files.items() if c in t and not t.SEQN.duplicated().any()]
            if not candidates:
                audit.append(dict(year=y,field=name,file='',variable='',status='missing')); return pd.Series(np.nan,index=d.index)
            n,c,t=candidates[0]; audit.append(dict(year=y,field=name,file=n,variable=c,status='review_required' if len(candidates)>1 else 'candidate'))
            return t.set_index('SEQN')[c].reindex(d.index)
        mapping={'platelets':['LBXPLTSI'],'ast':['LBXSASSI','LBXAST'],'alt':['LBXSATSI','LBXALT'],'waist':['BMXWAIST'],'hdl':['LBDHDD','LBDHDL','LBXHDD','LBXHDL'],'trig':['LBXTR'],'glucose':['LBXGLU'],'smoke100':['SMQ020'],'smokenow':['SMQ040'],'alc_lifetime':['ALQ110'],'alc_year':['ALQ100' if y<=2003 else 'ALQ101'],'alc_freq':['ALQ120Q'],'alc_unit':['ALQ120U'],'alc_qty':['ALQ130'],'alc_category':['ALQ121'],'alc_ever2017':['ALQ111'],'bpmed':['BPQ050A'],'bp_history':['BPQ020'],'diabetes_history':['DIQ010'],'diabpill':['DIQ070'],'insulin':['DIQ050'],'hbv':['LBDHBG','LBXHBG'],'hcv_rna':['LBXHCR','LBDHCI'],'hcv_antibody':['LBXHCA','LBDHCV','LBXHCV'],'fastw2':['WTSAF2YR'],'fastw4':['WTSAF4YR']}
        for k,v in mapping.items(): d[k]=get(k,*v)
        for kind in ['SY','DI']:
            cols=[get(f'bp{kind.lower()}{i}',f'BPX{kind}{i}') for i in range(1,5)]
            readings=pd.concat(cols,axis=1)
            if kind=='DI': readings=readings.mask(readings.eq(0))
            d['bp'+kind.lower()]=readings.mean(axis=1)
        frames.append(d.reset_index())
    pd.DataFrame(audit).to_csv(OUT/'variable_mapping.csv',index=False); pd.concat(frames,ignore_index=True).to_csv(OUT/'participants_harmonised.csv',index=False)
    print('Review variable_mapping.csv against CDC codebooks, especially hepatitis and early-cycle HDL. Candidate mappings are not verified.')
if __name__=='__main__': main()

