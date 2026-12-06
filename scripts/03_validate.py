# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas>=2.2", "numpy>=1.26", "requests>=2.31", "lxml>=5"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""Validate raw NHANES files; never modify or exclude laboratory values."""
from pathlib import Path
from io import StringIO
import argparse
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
FILES = {
    1999: ('DEMO', 'LAB25', 'LAB18'),
    2001: ('DEMO_B', 'L25_B', 'L40_B'),
    2003: ('DEMO_C', 'L25_C', 'L40_C'),
    **{y: (f'DEMO_{s}', f'CBC_{s}', f'BIOPRO_{s}')
       for y, s in zip(range(2005, 2018, 2), 'DEFGHIJ')},
}
PLT = 'LBXPLTSI'
AST = 'LBXSASSI'
ALT = 'LBXSATSI'
RULES = ['no_duplicates', 'all_cbc_in_demo', 'no_cbc_from_nonexamined',
         'no_seqn_overlap', 'codebook_counts_equal']

def read_file(data, year, name):
    df = pd.read_sas(data / str(year) / f'{name}.xpt', format='xport')
    df.columns = df.columns.str.upper()
    return df

def codebook_counts(year, name):
    url = f'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{name}.htm'
    response = requests.get(url, timeout=60)
    response.raise_for_status()
    # Find the variable's own codebook section, not another CBC variable.
    from lxml import html
    root = html.fromstring(response.content)
    sections = root.xpath('//*[@id="LBXPLTSI"]')
    if not sections:
        raise ValueError('Platelet codebook section not found')
    node = sections[0]
    while node is not None and not node.xpath('.//table'):
        node = node.getparent()
    if node is None:
        raise ValueError('Platelet codebook table not found')
    tables = node.xpath('.//table')
    for table in tables:
        t = pd.read_html(StringIO(html.tostring(table, encoding='unicode')),
                         keep_default_na=False)[0]
        t.columns = [str(c).strip().lower() for c in t.columns]
        if 'count' not in t or 'value description' not in t:
            continue
        desc = t['value description'].astype(str).str.strip().str.lower()
        missing = desc.eq('missing')
        if missing.sum() != 1:
            continue
        counts = pd.to_numeric(t['count'].astype(str).str.replace(',', ''), errors='raise')
        valid = ~(missing | desc.isin(['total', '']))
        return int(counts[valid].sum()), int(counts[missing].sum()), url
    raise ValueError('Could not identify platelet frequency table')

def validate(data, year, names):
    demo, cbc, chem = [read_file(data, year, n) for n in names]
    r = {'year': year, 'cycle': f'{year}-{year+1}'}
    for label, df in [('demo', demo), ('cbc', cbc), ('chem', chem)]:
        r[f'{label}_rows'] = len(df)
        r[f'{label}_duplicate_seqn'] = int(df.SEQN.duplicated().sum())
        r[f'{label}_missing_seqn'] = int(df.SEQN.isna().sum())
        r[f'{label}_seqn_min'] = df.SEQN.min()
        r[f'{label}_seqn_max'] = df.SEQN.max()
    r['seqn_min'] = min(r[f'{x}_seqn_min'] for x in ('demo','cbc','chem'))
    r['seqn_max'] = max(r[f'{x}_seqn_max'] for x in ('demo','cbc','chem'))
    examined = demo.RIDSTATR.eq(2)
    r['examined'] = int(examined.sum())
    r['examined_weight_millions'] = demo.loc[examined, 'WTMEC2YR'].sum() / 1e6
    r['examined_missing_weights'] = int(demo.loc[examined, 'WTMEC2YR'].isna().sum())
    r['cbc_not_in_demo'] = int((~cbc.SEQN.isin(demo.SEQN)).sum())
    r['cbc_from_nonexamined'] = int(cbc.SEQN.isin(demo.loc[~examined, 'SEQN']).sum())
    r['chem_not_in_demo'] = int((~chem.SEQN.isin(demo.SEQN)).sum())
    p = cbc[PLT].dropna()
    r['platelet_valid'] = len(p)
    r['platelet_missing'] = int(cbc[PLT].isna().sum())
    fractional = p[~np.isclose(p, np.rint(p), atol=1e-6, rtol=0)]
    r['platelet_noninteger'] = len(fractional)
    r['platelet_noninteger_values'] = '; '.join(map(str, sorted(fractional.round(6).unique())))
    r['platelet_noninteger_not_999_9'] = int((~np.isclose(fractional, 999.9, atol=1e-6, rtol=0)).sum())
    r['platelet_lt50'] = int((p < 50).sum())
    r['platelet_ge900'] = int((p >= 900).sum())
    r['platelet_min'], r['platelet_max'] = p.min(), p.max()
    for label, col in [('ast', AST), ('alt', ALT)]:
        r[f'{label}_min'] = chem[col].min()
        r[f'{label}_max'] = chem[col].max()
        r[f'{label}_missing'] = int(chem[col].isna().sum())
    r['no_duplicates'] = all(r[f'{x}_duplicate_seqn'] == 0 and r[f'{x}_missing_seqn'] == 0 for x in ('demo','cbc','chem'))
    r['all_cbc_in_demo'] = r['cbc_not_in_demo'] == 0
    r['no_cbc_from_nonexamined'] = r['cbc_from_nonexamined'] == 0
    r['codebook_url'] = f'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{names[1]}.htm'
    try:
        v, m, url = codebook_counts(year, names[1])
        r.update(codebook_valid=v, codebook_missing=m, codebook_url=url,
                 codebook_counts_equal=(v == len(p) and m == r['platelet_missing']))
    except Exception as exc:
        r.update(codebook_valid=None, codebook_missing=None, codebook_counts_equal=None, codebook_error=str(exc))
    return r, set(pd.concat([demo.SEQN, cbc.SEQN, chem.SEQN]).dropna())

def status(value):
    return 'NOT VERIFIED' if pd.isna(value) else ('PASS' if value else 'FAIL')

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data', type=Path, default=ROOT/'nhanes_data/raw')
    parser.add_argument('--output', type=Path, default=ROOT/'results'/'03_validate')
    parser.add_argument('--reference', type=Path, help='Reference CSV keyed by year; use matching column names')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    rows, ids = [], {}
    for year, names in FILES.items():
        r, ids[year] = validate(args.data, year, names)
        rows.append(r)
    for r in rows:
        year = r['year']
        others = [s for s in rows if s['year'] != year]
        r['seqn_overlap_count'] = len(ids[year].intersection(set().union(*(ids[s['year']] for s in others))))
        r['seqn_range_overlap'] = any(r['seqn_min'] <= s['seqn_max'] and s['seqn_min'] <= r['seqn_max'] for s in others)
        r['no_seqn_overlap'] = r['seqn_overlap_count'] == 0 and not r['seqn_range_overlap']
    df = pd.DataFrame(rows)
    df.to_csv(args.output/'validation_by_cycle.csv', index=False)
    lines = ['# Step 3 — Raw data validation', '', 'All ten cycles; no age restriction. Examination status is RIDSTATR == 2. Missing platelet counts use CBC rows, not DEMO rows.', '', '## Rule results', '', '| Cycle | ' + ' | '.join(RULES) + ' |', '|---|' + '---|'*len(RULES)]
    for r in rows:
        states = [status(r[k]) for k in RULES]
        print(r['cycle'], ' | '.join(f'{k}: {v}' for k,v in zip(RULES,states)))
        lines.append('| '+r['cycle']+' | '+' | '.join(states)+' |')
    lines += ['', '## Quality-control observations', '', '| Cycle | Platelet min | Max | <50 | >=900 | Non-integer values | AST min/max/missing | ALT min/max/missing | Exam weights (millions) |', '|---|---:|---:|---:|---:|---|---|---|---:|']
    for r in rows:
        lines.append(f"| {r['cycle']} | {r['platelet_min']} | {r['platelet_max']} | {r['platelet_lt50']} | {r['platelet_ge900']} | {r['platelet_noninteger_values'] or 'None'} | {r['ast_min']}/{r['ast_max']}/{r['ast_missing']} | {r['alt_min']}/{r['alt_max']}/{r['alt_missing']} | {r['examined_weight_millions']:.3f} |")
    lines += ['', 'All extreme values are retained: severe thrombocytopenia and thrombocytosis can be genuine; 999.9 and 1000 may reflect reporting limits but this is not established by maxima alone. No laboratory values were changed. Non-integer values other than 999.9 require investigation, not automatic deletion.', '', '## Reference comparison', '']
    if args.reference:
        ref = pd.read_csv(args.reference)
        if ref.year.duplicated().any():
            raise ValueError('Duplicate years in reference table')
        common = [c for c in ref if c in df and c != 'year' and c not in RULES and pd.api.types.is_numeric_dtype(ref[c]) and pd.api.types.is_numeric_dtype(df[c])]
        comparisons = []
        for _, row in ref.iterrows():
            actual = df.loc[df.year.eq(row.year)]
            for col in common:
                a = actual[col].iloc[0] if len(actual) else np.nan
                b = row[col]
                # Rounded reference weights are compared within 0.5 million.
                tol = 0.5 if col == 'examined_weight_millions' else 1e-6
                comparisons.append(dict(year=row.year, metric=col, actual=a, reference=b, difference=a-b, status='NOT VERIFIED' if pd.isna(a) or pd.isna(b) else ('PASS' if abs(a-b)<=tol else 'FAIL')))
        comp = pd.DataFrame(comparisons, columns=['year','metric','actual','reference','difference','status'])
        comp.to_csv(args.output/'reference_comparison.csv', index=False)
        lines.append(f"Compared {len(comp)} cells; {(comp.status == 'FAIL').sum()} mismatches. See reference_comparison.csv. Weight tolerance: 0.5 million; other numeric tolerance: 1e-6. Unmatched reference columns: {', '.join(c for c in ref if c != 'year' and c not in common) or 'none'}.")
    else:
        lines.append('NOT VERIFIED: user reference table not supplied. Expected endpoint examination weight sums are approximately 272 and 321 million; inspect actual values above. These are approximate checks, not exact reference matches.')
    lines += ['', '## Codebook sources and retrieval issues', '']
    for r in rows:
        lines.append(f"- {r['cycle']}: {r['codebook_url']} — {status(r['codebook_counts_equal'])}. {r.get('codebook_error','')}")
    (args.output/'notebook_entry.md').write_text('\n'.join(lines)+'\n', encoding='utf-8')
    overall = [status(r[k]) for r in rows for k in RULES]
    print('OVERALL:', 'FAIL' if 'FAIL' in overall else ('NOT VERIFIED' if 'NOT VERIFIED' in overall else 'PASS'))
    return 1 if 'FAIL' in overall else (2 if 'NOT VERIFIED' in overall else 0)

if __name__ == '__main__':
    raise SystemExit(main())

