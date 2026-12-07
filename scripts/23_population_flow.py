# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas>=2.2"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""Four-population NHANES flow summary (Table S4); calculated counts and paper references kept distinct.
Run: uv run scripts/23_population_flow.py
"""
from pathlib import Path
from html import escape
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / 'results'
OUT = BASE / '23_population_flow'
STAGES = ['design','adult','hepatitis_free','alcohol_known','mets_known','smoking_known','fib4_valid']
LABELS = {'design':'MEC-examined, valid survey weight and design','adult':'Age ≥ 20 years, sex recorded',
          'hepatitis_free':'Not hepatitis-positive (unknown status retained)','alcohol_known':'Alcohol group classifiable',
          'mets_known':'All five metabolic syndrome components measured','smoking_known':'Smoking status (unknown counted as non-smoker)',
          'fib4_valid':'AST, ALT, platelets valid = analytic sample'}
# Display labels for the Step 16a/17 flow stage names.
GOP_LABELS = {'MEC examined, positive pooled weight and design identifiers':'MEC-examined, valid survey weight and design',
              'age >=20 and known sex':'Age ≥ 20 years, sex recorded',
              'hepatitis: exclude_positive_only':'Not hepatitis-positive',
              'alcohol group known':'Alcohol group classifiable',
              'metabolic syndrome classifiable':'Metabolic syndrome classifiable (inferred rule)',
              'FIB-4 complete':'AST, ALT, platelets valid = analytic sample'}
def gop_label(stage):
    if stage not in GOP_LABELS: raise ValueError(f'No display label for Gopalkrishnan stage: {stage!r}')
    return GOP_LABELS[stage]

def lee_counts():
    p = BASE / '09_reproduce_fib4/sample_flow.csv'
    if not p.exists(): raise FileNotFoundError('Missing Step 09c sample flow: run 09c')
    d = pd.read_csv(p)
    if not {'year','stage','n'}.issubset(d): raise ValueError(f'Bad Lee flow file: {p}')
    if d.duplicated(['year','stage']).any(): raise ValueError('Duplicate Lee year/stage')
    t = d.groupby('stage').n.sum().reindex(STAGES)
    if t.isna().any() or (t.diff().dropna()>0).any(): raise ValueError('Incomplete/nonmonotonic Lee flow')
    return [(LABELS[s],int(t[s])) for s in STAGES]

def all_adults():
    """Sequential flow: raw DEMO denominator, then harmonised MEC/age/lab filters."""
    raw = ROOT / 'nhanes_data/raw'
    years = range(1999, 2018, 2)
    demo_total = 0
    for year in years:
        candidates = sorted((raw / str(year)).glob('DEMO*.xpt'))
        candidates += sorted((raw / str(year)).glob('DEMO*.XPT'))
        if len(candidates) != 1:
            raise FileNotFoundError(
                f'Expected exactly one full DEMO XPT for {year} in {raw/year}; '
                f'found {len(candidates)}. Cannot substitute harmonised/interview counts.'
            )
        demo = pd.read_sas(candidates[0], format='xport')
        if 'SEQN' not in demo or demo.SEQN.duplicated().any():
            raise ValueError(f'Invalid DEMO participant identifiers: {candidates[0]}')
        demo_total += len(demo)

    p = BASE / '09_reproduce_fib4/participants_harmonised.csv'
    if not p.exists():
        raise FileNotFoundError(f'Missing {p}; run 09b')
    d = pd.read_csv(p)
    required = {'SEQN','RIDAGEYR','RIDSTATR','ast','alt','platelets'}
    if not required.issubset(d):
        raise ValueError(f'Missing columns in harmonised data: {required-set(d)}')
    if d.SEQN.duplicated().any():
        raise ValueError('Harmonised SEQN values are not unique')
    if len(d) != demo_total:
        raise ValueError(f'DEMO has {demo_total:,} records but harmonised has {len(d):,}; '
                         'cannot interpret sequential exclusions reliably')
    keep = pd.Series(True, index=d.index)
    rows = [('All NHANES participants 1999–2018', demo_total)]
    for label, condition in [
        ('MEC-examined (RIDSTATR = 2)', d.RIDSTATR.eq(2)),
        ('Age ≥ 20 years', d.RIDAGEYR.ge(20)),
        ('AST available', d.ast.notna()),
        ('ALT available (> 0)', d.alt.gt(0)),
        ('Platelet count available (> 0) = analytic sample', d.platelets.gt(0)),
    ]:
        keep &= condition.fillna(False)
        rows.append((label, int(keep.sum())))
    expected = [101316, 96766, 52398, 48909, 48909, 48820]
    actual = [n for _, n in rows]
    if actual != expected:
        raise ValueError(f'All-adults flow does not reconcile: calculated {actual}; '
                         f'expected {expected}. Check DEMO files and harmonisation. '
                         'No reference counts were substituted.')
    return rows

def gopalkrishnan():
    # Option B: label Step 16a explicitly as a 1999-2018 sensitivity cohort.
    # Step 17 replaces 2017-18 with 2017-March 2020
    # and is a distinct population; do not silently mix the two.
    p = BASE / '16_gopalkrishnan/flow.csv'
    if not p.exists(): return None
    d = pd.read_csv(p)
    req={'variant','period','alcohol_group','stage','n_remaining'}
    if not req.issubset(d): raise ValueError(f'Unexpected Gop flow columns: {p}')
    z=d[(d.variant=='exclude_positive_only') & (d.alcohol_group=='all')]
    if z.empty: raise ValueError('No Gop exclude_positive_only flow rows; rerun Step 16a')
    # Stage order follows first appearance in the file; sum disjoint periods.
    t=z.groupby('stage',sort=False).n_remaining.sum()
    if (t.diff().dropna()>0).any(): raise ValueError('Gop counts increase between stages')
    return [(gop_label(str(stage)),int(n)) for stage,n in t.items()]

def gopalkrishnan_main():
    """Step 17 main 1999–March 2020 flow; independently check final audit."""
    base = BASE / '17_gopalkrishnan_main'
    flow_path = base / 'flow.csv'
    audit_path = base / 'main_cohort_audit.csv'
    harmonised_path = base / 'main_harmonised.csv'
    for path in (flow_path, audit_path, harmonised_path):
        if not path.exists():
            raise FileNotFoundError(f'Missing {path}; run Step 17a first')
    flow = pd.read_csv(flow_path)
    needed = {'variant', 'period', 'alcohol_group', 'stage', 'n_remaining'}
    if not needed.issubset(flow):
        raise ValueError(f'Unexpected Step 17 flow columns: {needed - set(flow)}')
    subset = flow.loc[(flow.variant == 'exclude_positive_only') &
                      (flow.alcohol_group == 'all')]
    if subset.empty or subset.duplicated(['period', 'stage']).any():
        raise ValueError('Missing or duplicated Step 17 exclude_positive_only flow')
    stage_names = list(dict.fromkeys(subset.stage.tolist()))
    counts = subset.groupby('stage').n_remaining.sum().reindex(stage_names)
    if counts.isna().any():
        raise ValueError('Incomplete Step 17 flow')
    raw_n = len(pd.read_csv(harmonised_path, usecols=['SEQN']))
    rows = [('All NHANES participants 1999–March 2020', raw_n)]
    rows.extend((gop_label(str(stage)), int(counts[stage])) for stage in stage_names)
    if any(b > a for (_, a), (_, b) in zip(rows, rows[1:])):
        raise ValueError(f'Nonmonotonic Step 17 flow: {rows}')
    audit = pd.read_csv(audit_path)
    required_audit = {'variant', 'period', 'alcohol_group', 'n'}
    if not required_audit.issubset(audit):
        raise ValueError(f'Unexpected Step 17 audit columns: {required_audit - set(audit)}')
    audited = audit.loc[audit.variant.eq('exclude_positive_only'), 'n'].sum()
    if int(audited) != rows[-1][1]:
        raise ValueError(f'Step 17 final flow {rows[-1][1]:,} differs from main cohort audit {int(audited):,}')
    expected = [107622, 102362, 55677, 54749, 49784, 47210, 44717]
    observed = [n for _, n in rows]
    if observed != expected:
        raise ValueError(f'Step 17 main cohort does not reconcile: calculated {observed}; '
                         f'expected {expected}. No counts substituted.')
    return rows

PERIODS = ['1999-2002','2003-2006','2007-2010','2011-2014','2015-2018']
ERAS = ['1999-2004','2005-2012','2013-2018']
def period_of(y): return PERIODS[(int(y)-1999)//4]
def era_of(y): return ERAS[0] if y < 2005 else ERAS[1] if y < 2013 else ERAS[2]

def s4_period_counts():
    """Table S4 counts at each step, by 4-year period (all adults, Lee) or era (Gopalkrishnan sensitivity)."""
    raw = ROOT / 'nhanes_data/raw'
    demo_n = {}
    for y in range(1999, 2018, 2):
        f = sorted((raw/str(y)).glob('DEMO*.xpt')) + sorted((raw/str(y)).glob('DEMO*.XPT'))
        if len(f) != 1: raise FileNotFoundError(f'Expected one DEMO file for {y}')
        demo_n[y] = len(pd.read_sas(f[0], format='xport'))
    d = pd.read_csv(BASE/'09_reproduce_fib4/participants_harmonised.csv',
                    usecols=['year','RIDAGEYR','RIDSTATR','WTMEC2YR','WTMEC4YR','SDMVSTRA','SDMVPSU','ast','alt','platelets'])
    mec = d.RIDSTATR.eq(2)
    # MEC weight as in Step 09c; SAS stores zero as about 5e-79, so require >= 1e-70.
    w = d.WTMEC4YR.where(d.year < 2003, d.WTMEC2YR)
    design = mec & w.ge(1e-70) & d.SDMVSTRA.notna() & d.SDMVPSU.notna()
    rows = []
    def add(cohort, order, stage, group, n): rows.append(dict(cohort=cohort, stage_order=order, stage=stage, period=group, n=int(n)))
    def common(cohort, grp):
        """Steps shared by every cohort: interviewed, MEC-examined, positive weight and design identifiers."""
        for y, n in demo_n.items(): add(cohort, 0, 'All NHANES participants (interviewed)', grp(y), n)
        for k, (label, keep) in enumerate([('MEC-examined', mec), ('Positive MEC weight and design identifiers', design)], 1):
            for y, n in d[keep].groupby('year').size().items(): add(cohort, k, label, grp(y), n)
    # All adults: then the same sequential age/lab filters as all_adults().
    common('all_adults', period_of)
    keep = design.copy()
    for k, (label, cond) in enumerate([('Age ≥ 20 years', d.RIDAGEYR.ge(20)), ('AST available', d.ast.notna()),
                                       ('ALT available (> 0)', d.alt.gt(0)),
                                       ('Platelet count available (> 0) = analytic sample', d.platelets.gt(0))], 3):
        keep &= cond.fillna(False)
        for y, n in d[keep].groupby('year').size().items(): add('all_adults', k, label, period_of(y), n)
    # Lee et al.: Step 09c flow by cycle, after its combined MEC/design stage.
    common('lee', period_of)
    f = pd.read_csv(BASE/'09_reproduce_fib4/sample_flow.csv')
    if f.duplicated(['year','stage']).any() or set(f.stage) != set(STAGES): raise ValueError('Bad Lee flow file')
    if dict(zip(f[f.stage == 'design'].year, f[f.stage == 'design'].n)) != d[design].groupby('year').size().to_dict():
        raise ValueError('Lee design stage differs from the S4 weight/design count')
    for r in f[f.stage != 'design'].itertuples(): add('lee', STAGES.index(r.stage)+2, LABELS[r.stage], period_of(r.year), r.n)
    # Gopalkrishnan 1999-2018 sensitivity cohort: Step 16a flow by era (exclude-positive-only variant).
    common('gopalkrishnan', era_of)
    g = pd.read_csv(BASE/'16_gopalkrishnan/flow.csv')
    g = g[(g.variant == 'exclude_positive_only') & (g.alcohol_group == 'all')]
    if g.empty or g.duplicated(['period','stage']).any() or set(g.period) != set(ERAS): raise ValueError('Bad Step 16a flow')
    stages = list(dict.fromkeys(g.stage))
    first = g[g.stage == stages[0]]
    if dict(zip(first.period, first.n_remaining)) != d[design].groupby(d.year.map(era_of)).size().to_dict():
        raise ValueError('Step 16a first stage differs from the S4 weight/design count')
    for r in g[g.stage != stages[0]].itertuples(): add('gopalkrishnan', stages.index(r.stage)+2, gop_label(str(r.stage)), str(r.period), r.n_remaining)
    long = pd.DataFrame(rows).groupby(['cohort','stage_order','stage','period'], as_index=False, sort=False).n.sum()
    if long.duplicated(['cohort','stage_order','period']).any(): raise ValueError('Duplicate S4 cohort/stage/period rows')
    # Within each cohort and period, counts can only fall from one step to the next.
    for (c, p), z in long.groupby(['cohort','period']):
        if (z.sort_values('stage_order').n.diff().dropna() > 0).any(): raise ValueError(f'S4 count increases: {c} {p}')
    # Final totals must agree with the single-column flow used for the diagram.
    last = long.loc[long.groupby('cohort').stage_order.transform('max').eq(long.stage_order)].groupby('cohort').n.sum()
    if [last['all_adults'], last['lee'], last['gopalkrishnan']] != [all_adults()[-1][1], lee_counts()[-1][1], gopalkrishnan()[-1][1]]:
        raise ValueError('S4 analytic totals disagree with the flow diagram')
    return long

def svg_column(x,y,title,rows,footnote):
    items=[f'<text x="{x+205}" y="{y}" text-anchor="middle" font-size="21" font-weight="bold">{escape(title)}</text>']
    for i,(label,n) in enumerate(rows):
        yy=y+30+i*92
        items += [f'<rect x="{x}" y="{yy}" width="410" height="72" rx="9" fill="#eef4fa" stroke="#587a96"/>',
                  f'<text x="{x+205}" y="{yy+26}" text-anchor="middle" font-size="13">{escape(label)}</text>',
                  f'<text x="{x+205}" y="{yy+52}" text-anchor="middle" font-size="19" font-weight="bold">n = {n:,}</text>']
        if i and rows[i-1][1] > 0 and n > 0:
            loss=rows[i-1][1]-n
            items.append(f'<text x="{x+205}" y="{yy-6}" text-anchor="middle" font-size="11">Excluded since prior stage: {loss:,}</text>')
    fy=y+38+len(rows)*92
    items.append(f'<text x="{x+205}" y="{fy}" text-anchor="middle" font-size="11">{escape(footnote)}</text>')
    return items,fy

def main():
    a=all_adults(); l=lee_counts(); g=gopalkrishnan(); main_g=gopalkrishnan_main()
    if g is None: g=[('Run Step 16a to calculate',0)]
    # Same starting box for every 1999-2018 column: all NHANES participants (DEMO).
    l=[a[0]]+l
    if g[0][1]>0: g=[a[0]]+g
    columns=[('All adults (1999–2018)',a,'Primary analysis population'),
             ('Lee et al. cohort (1999–2018)',l,'Exclusion rules inferred where not reported by Lee et al.'),
             ('Gopalkrishnan (1999–2018 sensitivity cohort)',g,'Hepatitis-positive excluded; unknown status retained'),
             ('Gopalkrishnan main (1999–March 2020)',main_g,'Hepatitis-positive excluded; unknown status retained')]
    width=1880; height=max(430,165+92*max(len(r) for _,r,_ in columns))
    svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
         '<rect width="100%" height="100%" fill="white"/>',
         '<g font-family="Arial,Helvetica,sans-serif" fill="#17324b">',
         '<text x="940" y="42" text-anchor="middle" font-size="25" font-weight="bold">NHANES analytic population flow</text>',
         '<text x="940" y="70" text-anchor="middle" font-size="13">Unweighted counts; four distinct analysis populations</text>']
    rows=[]
    for i,(title,stages,note) in enumerate(columns):
        elements,_=svg_column(30+i*465,110,title,stages,note); svg.extend(elements)
        for k,(label,n) in enumerate(stages): rows.append({'population':title,'stage_order':k,'stage':label,'n_remaining':n,'count_source':('unavailable' if title.startswith('Gopalkrishnan') and g==[('Run Step 16a to calculate',0)] else 'calculated')})
    svg += ['</g></svg>']
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/'population_flow.svg').write_text('\n'.join(svg),encoding='utf-8')
    pd.DataFrame(rows).to_csv(OUT/'population_flow_counts.csv',index=False)
    # Totals quoted in the manuscript (Results and Table S4), to check against the calculated counts; not used to overwrite them.
    pd.DataFrame([{'population':'All adults','manuscript_n':48820},
                  {'population':'Lee','manuscript_n':42225},
                  {'population':'Gopalkrishnan sensitivity','manuscript_n':44109},
                  {'population':'Gopalkrishnan main','manuscript_n':44717}]).to_csv(OUT/'manuscript_totals_to_verify.csv',index=False)
    s4 = s4_period_counts(); s4.to_csv(OUT/'s4_period_counts_long.csv', index=False)
    wide = s4.pivot_table(index=['cohort','stage_order','stage'], columns='period', values='n', aggfunc='sum', sort=False)
    wide = wide[[p for p in PERIODS+ERAS if p in wide.columns]].astype('Int64'); wide['total'] = wide.sum(axis=1)
    wide.reset_index().to_csv(OUT/'s4_period_counts_wide.csv', index=False)
    print('Wrote',OUT/'population_flow.svg')
    print('All-adults counts reconciled to six expected stages; other published reference totals remain separate.')
    if len(g)==1 and g[0][1]==0: print('Gop Step 16a flow missing; placeholder shown explicitly.')
if __name__=='__main__': main()
