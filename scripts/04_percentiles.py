# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas>=2.2", "numpy>=1.26", "matplotlib>=3.8"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / 'nhanes_data' / 'raw'
OUTPUT_DIR = ROOT / 'results' / '04_percentiles'
FILES = {
    1999: ('DEMO', 'LAB25'),
    2001: ('DEMO_B', 'L25_B'),
    2003: ('DEMO_C', 'L25_C'),
    2005: ('DEMO_D', 'CBC_D'),
    2007: ('DEMO_E', 'CBC_E'),
    2009: ('DEMO_F', 'CBC_F'),
    2011: ('DEMO_G', 'CBC_G'),
    2013: ('DEMO_H', 'CBC_H'),
    2015: ('DEMO_I', 'CBC_I'),
    2017: ('DEMO_J', 'CBC_J'),
}
GROUPS = {'age20plus': (20, np.inf), 'age6to19': (6, 19)}
LABELS = {'age20plus': 'Adults (20+)', 'age6to19': 'Children (6-19)'}
PERCENTILES = [5, 10, 25, 50, 75, 90, 95]
PLATELET = 'LBXPLTSI'
WEIGHT = 'WTMEC2YR'
# pandas.read_sas may decode SAS zero weights as 5.4e-79; extra safeguard after RIDSTATR == 2.
ZERO_WEIGHT_TOLERANCE = 1e-70


def read_xpt(year, name):
    path = DATA_DIR / str(year) / f'{name}.xpt'
    if not path.is_file():
        raise FileNotFoundError(f'Missing input: {path}')
    df = pd.read_sas(path, format='xport')
    df.columns = df.columns.str.upper()
    return df


def load_cycle(year):
    demo_name, cbc_name = FILES[year]
    demo = read_xpt(year, demo_name)
    cbc = read_xpt(year, cbc_name)
    df = demo[['SEQN', 'RIDAGEYR', 'RIDSTATR', WEIGHT]].merge(
        cbc[['SEQN', PLATELET]], on='SEQN', how='left', validate='one_to_one'
    )
    return df.loc[(df.RIDSTATR == 2) & np.isfinite(df[PLATELET])
                  & np.isfinite(df[WEIGHT])
                  & (df[WEIGHT] >= ZERO_WEIGHT_TOLERANCE)].copy()


def weighted_ecdf(x, w):
    x, w = np.asarray(x, dtype=float), np.asarray(w, dtype=float)
    if len(x) == 0 or len(x) != len(w):
        raise ValueError('Empty sample or mismatched weights')
    if not (np.isfinite(x).all() and np.isfinite(w).all() and (w > 0).all()):
        raise ValueError('Invalid values or weights')
    order = np.argsort(x, kind='stable')
    x, w = x[order], w[order]
    values, starts = np.unique(x, return_index=True)
    cumulative = np.cumsum(np.add.reduceat(w, starts))
    return values, cumulative / cumulative[-1]


def weighted_percentiles(x, w):
    values, cdf = weighted_ecdf(x, w)
    indices = np.searchsorted(cdf, np.array(PERCENTILES) / 100, side='left')
    return values[indices]


def calculate_ratios(summary):
    rows = []
    for (group, percentile), df in summary.groupby(['age_group', 'percentile']):
        s = df.set_index('year')['weighted_percentile']
        before = s.loc[[1999, 2001, 2003, 2005, 2007]].mean()
        after = s.loc[[2009, 2011, 2013, 2015, 2017]].mean()
        immediate = s.loc[2009] / s.loc[2007] if s.loc[2007] else np.nan
        long_term = after / before if before else np.nan
        rows.append(dict(age_group=group, percentile=percentile,
                         value_2007=s.loc[2007], value_2009=s.loc[2009],
                         ratio_2009_2007=immediate,
                         pct_change_2009_2007=100*(immediate-1),
                         absolute_change_2009_2007=s.loc[2009]-s.loc[2007],
                         mean_before=before, mean_after=after,
                         ratio_after_before=long_term,
                         pct_change_after_before=100*(long_term-1),
                         absolute_change_after_before=after-before))
    return pd.DataFrame(rows)


def save(fig, name):
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / name, dpi=300, bbox_inches='tight')
    plt.close(fig)


def plot_trends(summary, group):
    fig, ax = plt.subplots(figsize=(12, 7))
    df = summary[summary.age_group == group]
    for p in PERCENTILES:
        d = df[df.percentile == p].sort_values('year')
        ax.plot(d.year, d.weighted_percentile, marker='o', label=f'P{p}')
    ax.axvspan(2007, 2009, alpha=.12, color='gray')
    ax.set_xticks(list(FILES), [f'{y}-{y+1}' for y in FILES], rotation=45, ha='right')
    ax.set(xlabel='NHANES cycle', ylabel='Platelet count (10^9/L)',
           title=f'Weighted platelet percentiles: {LABELS[group]}')
    ax.grid(alpha=.25)
    ax.legend(ncol=2)
    save(fig, f'percentile_trends_{group}.png')


def normalize_percentiles(summary, ratios):
    normalized = summary.merge(
        ratios[['age_group', 'percentile', 'mean_before']],
        on=['age_group', 'percentile'], how='left', validate='many_to_one'
    )
    if not (np.isfinite(normalized.mean_before).all() and (normalized.mean_before > 0).all()):
        raise ValueError('Invalid pre-2009 percentile baseline')
    normalized['normalized_percentile'] = (
        normalized.weighted_percentile / normalized.mean_before
    )
    return normalized


def plot_normalized(normalized, group):
    fig, ax = plt.subplots(figsize=(12, 7))
    df = normalized[normalized.age_group == group]
    for p, marker in zip(PERCENTILES, ['o', 's', '^', 'D', 'v', 'P', 'X']):
        d = df[df.percentile == p].sort_values('year')
        ax.plot(d.year, d.normalized_percentile, marker=marker, label=f'P{p}')
    ax.axhline(1.0, linestyle='--', color='gray', linewidth=1)
    ax.axvspan(2007, 2009, alpha=.12, color='gray')
    ax.set_xticks(list(FILES), [f'{y}-{y+1}' for y in FILES], rotation=45, ha='right')
    ax.set(xlabel='NHANES cycle', ylabel='Ratio to own 1999-2007 mean',
           title=f'Normalized weighted platelet percentiles: {LABELS[group]}')
    ax.grid(alpha=.25)
    ax.legend(ncol=2)
    save(fig, f'percentile_trends_normalized_{group}.png')


def plot_ecdf(samples, group):
    fig, ax = plt.subplots(figsize=(10, 6))
    for year in (2007, 2009):
        df = samples[(group, year)]
        x, cdf = weighted_ecdf(df[PLATELET], df[WEIGHT])
        ax.step(np.r_[x[0], x], np.r_[0, cdf], where='post', label=f'{year}-{year+1}')
    ax.set(xlabel='Platelet count (10^9/L)', ylabel='Weighted cumulative proportion',
           title=f'Platelet distributions: {LABELS[group]}', ylim=(0, 1.02))
    # Display zoom only: the ECDF still includes every eligible observation.
    ax.set_xlim(0, 600)
    ax.grid(alpha=.25)
    ax.legend()
    save(fig, f'ecdf_2007_vs_2009_{group}.png')


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    rows, samples = [], {}
    for year in FILES:
        df = load_cycle(year)
        for group, (lo, hi) in GROUPS.items():
            sample = df[df.RIDAGEYR.between(lo, hi)]
            if sample.empty:
                raise ValueError(f'No eligible participants: {year}, {group}')
            values = weighted_percentiles(sample[PLATELET], sample[WEIGHT])
            for p, value in zip(PERCENTILES, values):
                rows.append(dict(year=year, cycle=f'{year}-{year+1}', age_group=group,
                                 n_valid=len(sample), sum_weights=sample[WEIGHT].sum(),
                                 percentile=p, weighted_percentile=value))
            if year in (2007, 2009):
                samples[(group, year)] = sample
            print(f'{year} {group}: N={len(sample):,}, P50={values[3]:.2f}')
    summary = pd.DataFrame(rows)
    ratios = calculate_ratios(summary)
    summary.to_csv(OUTPUT_DIR / 'weighted_percentiles_by_cycle.csv', index=False)
    ratios.to_csv(OUTPUT_DIR / 'percentile_ratios.csv', index=False)
    normalized = normalize_percentiles(summary, ratios)
    normalized.to_csv(OUTPUT_DIR / 'normalized_percentiles_by_cycle.csv', index=False)
    for group in GROUPS:
        plot_trends(summary, group)
        plot_normalized(normalized, group)
        plot_ecdf(samples, group)
    print('\nPercentile ratios:')
    print(ratios.round(4).to_string(index=False))
    print(f'\nResults saved to {OUTPUT_DIR}')


if __name__ == '__main__':
    main()
