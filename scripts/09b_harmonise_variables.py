# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas", "numpy"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""Build auditable candidate harmonisation. Requires investigator review before modelling."""
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'results/09_reproduce_fib4'; RAW=ROOT/'nhanes_data/raw'
def main():
    OUT.mkdir(parents=True,exist_ok=True); frames=[]; audit=[]
    for y in range(1999,2018,2):
        def load(p):
            t=pd.read_sas(p,format='xport').rename(columns=str.upper); num=t.select_dtypes('number').columns
            t[num]=t[num].mask(t[num].abs().lt(1e-70),0.0)  # SAS zero is decoded as ~5.4e-79
            return t
        files={p.stem.upper():load(p) for p in sorted((RAW/str(y)).glob('*.xpt'))}
        demo=[d for n,d in files.items() if n.startswith('DEMO')]
        if len(demo)!=1: raise ValueError(f'{y}: expected one DEMO')
        d=demo[0].copy().set_index('SEQN'); d['year']=y
        def get(name,*aliases,prefer=None):
            candidates=[(n,c,t) for c in aliases for n,t in files.items() if c in t and not t.SEQN.duplicated().any()]
            if prefer: candidates=[x for x in candidates if prefer in x[2]]  # e.g. weights from the glucose file
            if not candidates:
                audit.append(dict(year=y,field=name,file='',variable='',status='missing')); return pd.Series(np.nan,index=d.index)
            if len({c for _,c,_ in candidates})==1 and len(candidates)>1:
                ref=candidates[0][2].set_index('SEQN')[candidates[0][1]]
                for _,c2,t2 in candidates[1:]:
                    other=t2.set_index('SEQN')[c2]; common=ref.index.intersection(other.index)
                    if not np.allclose(ref.loc[common],other.loc[common],equal_nan=True): raise ValueError(f'{y} {name}: copies of {c2} differ between files')
            n,c,t=candidates[0]; audit.append(dict(year=y,field=name,file=n,variable=c,status='review_required' if len(candidates)>1 else 'candidate'))
            return t.set_index('SEQN')[c].reindex(d.index)
        mapping={'platelets':['LBXPLTSI'],'ast':['LBXSASSI','LBXAST'],'alt':['LBXSATSI','LBXALT'],'waist':['BMXWAIST'],'hdl':['LBDHDD','LBDHDL','LBXHDD','LBXHDL'],'trig':['LBXTR'],'glucose':['LBXGLU'],'glucose_serum':['LBXSGL'],'trig_serum':['LBXSTR'],'smoke100':['SMQ020'],'smokenow':['SMQ040'],'alc_lifetime':['ALQ110'],'alc_year':['ALQ100','ALD100','ALQ101'],'alc_freq':['ALQ120Q'],'alc_unit':['ALQ120U'],'alc_qty':['ALQ130'],'alc_category':['ALQ121'],'alc_ever2017':['ALQ111'],'bpmed':['BPQ050A'],'bp_rx_told':['BPQ040A'],'bp_history':['BPQ020'],'diabetes_history':['DIQ010'],'diabpill':['DIQ070','DID070'],'insulin':['DIQ050'],'hbv':['LBDHBG','LBXHBG'],'hcv_rna':['LBXHCR','SSHCVRNA'],'hcv_antibody':['LBDHCV','LBDHCI'],'fastw2':['WTSAF2YR'],'fastw4':['WTSAF4YR']}
        # Fasting subsamples differ between glucose and triglyceride files in 2001-2004; MetS needs
        # glucose, so fasting weights are taken from the glucose file (smallest required subsample).
        for k,v in mapping.items(): d[k]=get(k,*v,prefer='LBXGLU' if k in ('fastw2','fastw4') else None)
        for kind in ['SY','DI']:
            cols=[get(f'bp{kind.lower()}{i}',f'BPX{kind}{i}') for i in range(1,5)]
            readings=pd.concat(cols,axis=1)
            if kind=='DI': readings=readings.mask(readings.eq(0))
            d['bp'+kind.lower()]=readings.mean(axis=1)
            d['bp'+kind.lower()+'_first']=readings.bfill(axis=1).iloc[:,0]  # first available reading (Lee et al. reproduction, assumed)
        frames.append(d.reset_index())
    pd.DataFrame(audit).to_csv(OUT/'variable_mapping.csv',index=False); pd.concat(frames,ignore_index=True).to_csv(OUT/'participants_harmonised.csv',index=False)
    print('Review variable_mapping.csv against CDC codebooks, especially hepatitis and early-cycle HDL. Candidate mappings are not verified.')
if __name__=='__main__': main()

