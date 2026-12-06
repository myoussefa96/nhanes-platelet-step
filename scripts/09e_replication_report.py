# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas", "numpy", "matplotlib"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
from pathlib import Path
import pandas as pd
import numpy as np
import argparse
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'results/09_reproduce_fib4'
def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--scenario',choices=['mec','fasting'],default='mec'); parser.add_argument('--model',choices=['period','pooled'],default='period'); a=parser.parse_args(); suffix=f'{a.scenario}_{a.model}'
    keys=['metric','alcohol','mets','period']; t=pd.read_csv(OUT/'published_targets.csv'); rpath=OUT/f'reproduced_estimates_{suffix}.csv';
    if not rpath.exists() and suffix=='mec_period' and (OUT/'reproduced_estimates.csv').exists():
        rpath=OUT/'reproduced_estimates.csv'; print('Using legacy estimates filename; verify it represents MEC/period analysis.')
    r=pd.read_csv(rpath); d=t.merge(r,on=keys,how='left',suffixes=('_published','_reproduced'),validate='one_to_one')
    for c in ['estimate','ci_lower','ci_upper']:
        d[c+'_difference']=d[c+'_reproduced']-d[c+'_published']
    x=d.estimate_published; y=d.estimate_reproduced
    lo=d.ci_lower_reproduced; hi=d.ci_upper_reproduced
    valid=np.isfinite(lo)&np.isfinite(hi)&lo.le(hi)
    inside=x.ge(lo-1e-10)&x.le(hi+1e-10)
    d['absolute_difference']=d.estimate_difference.abs()
    d['estimate_status']=np.select([x.isna(),y.isna(),d.metric.eq('count'),~valid,inside],['no_target','unavailable','descriptive','ci_unavailable','inside_ci'],default='outside_ci')
    d['ci_boundary_distance']=np.minimum(x-lo,hi-x).where(valid & ~d.metric.eq('count'))
    d['count_difference_pct']=(100*d.estimate_difference/x).where(d.metric.eq('count') & x.ne(0))
    d.to_csv(OUT/f'published_comparison_{suffix}.csv',index=False)
    d[d.estimate_status.isin(['outside_ci','unavailable','ci_unavailable'])].to_csv(OUT/f'replication_discrepancies_{suffix}.csv',index=False)
    d[d.metric.eq('count')].to_csv(OUT/f'count_comparison_{suffix}.csv',index=False)
    for metric in ['figure1','figure2']:
        fig,axes=plt.subplots(2,3,figsize=(12,7),sharex=True)
        for ax,(a,m) in zip(axes.flat,[(a,m) for m in ['no','yes'] for a in ['none','nonheavy','heavy']]):
            v=d[(d.metric==metric)&(d.alcohol==a)&(d.mets==m)].sort_values('period'); x=np.arange(len(v)); ax.plot(x,v.estimate_reproduced,'o-',label='Candidate reproduction'); ax.plot(x,v.estimate_published,'s',label='Published estimate'); ax.set_xticks(x,v.period,rotation=45,ha='right'); ax.set_title(f'{a}, MetS {m}'); ax.set_ylabel('%'); ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(OUT/f'reproduction_{metric}_{suffix}.png',dpi=180); plt.close(fig)
    print(d.estimate_status.value_counts().to_string()); print('CI inclusion is descriptive statistical compatibility, not equivalence. Counts are descriptive. No target tuning.')
if __name__=='__main__': main()

