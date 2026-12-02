# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas", "numpy", "matplotlib"]
# ///
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'results/09_reproduce_fib4'
def main():
    keys=['metric','alcohol','mets','period']; t=pd.read_csv(OUT/'published_targets.csv'); r=pd.read_csv(OUT/'reproduced_estimates.csv'); d=t.merge(r,on=keys,how='left',suffixes=('_published','_reproduced'),validate='one_to_one')
    for c in ['estimate','ci_lower','ci_upper']:
        x=d[c+'_published']; y=d[c+'_reproduced']; diff=y-x; d[c+'_difference']=diff; d[c+'_status']=np.select([x.isna(),y.isna(),d.tolerance.isna(),diff.abs().le(d.tolerance+1e-10)],['no_target','unavailable','descriptive','pass'],default='fail')
    d.to_csv(OUT/'published_comparison.csv',index=False); d[d[[c+'_status' for c in ['estimate','ci_lower','ci_upper']]].isin(['fail','unavailable']).any(axis=1)].to_csv(OUT/'replication_discrepancies.csv',index=False)
    for metric in ['figure1','figure2']:
        fig,axes=plt.subplots(2,3,figsize=(12,7),sharex=True)
        for ax,(a,m) in zip(axes.flat,[(a,m) for m in ['no','yes'] for a in ['none','nonheavy','heavy']]):
            v=d[(d.metric==metric)&(d.alcohol==a)&(d.mets==m)].sort_values('period'); x=np.arange(len(v)); ax.plot(x,v.estimate_reproduced,'o-',label='Candidate reproduction'); ax.plot(x,v.estimate_published,'s',label='Published text'); ax.set_xticks(x,v.period,rotation=45,ha='right'); ax.set_title(f'{a}, MetS {m}'); ax.set_ylabel('%'); ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(OUT/f'reproduction_{metric}.png',dpi=180); plt.close(fig)
    print(d.estimate_status.value_counts().to_string()); print('Candidate replication only; inspect discrepancies and model errors. No target tuning.')
if __name__=='__main__': main()

