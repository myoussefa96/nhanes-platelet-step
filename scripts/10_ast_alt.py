# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas>=2.2", "numpy>=1.26", "matplotlib>=3.8", "scipy>=1.11"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""Step 10: survey-weighted NHANES AST/ALT cycle diagnostics and FIB-4 decomposition.

Run from project root: uv run scripts/10_ast_alt.py
Raw inputs: nhanes_data/raw/<start_year>/{DEMO*,LAB18,L40_B,L40_C,BIOPRO_*}.xpt
MEC-weighted means and stratified PSU Taylor-linearized 95% CIs for contrasts.
"""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "nhanes_data" / "raw"
OUT = ROOT / "results" / "10_ast_alt"
YEARS = list(range(1999, 2018, 2))
CHEM = ["LAB18", "L40_B", "L40_C"] + [f"BIOPRO_{x}" for x in "DEFGHIJ"]
DEMO = ["DEMO"] + [f"DEMO_{x}" for x in "BCDEFGHIJ"]
CBC = ["LAB25", "L25_B", "L25_C"] + [f"CBC_{x}" for x in "DEFGHIJ"]
BRIDGE = {
    "ast": (1.018, 3.762),
    "alt": (1.013, 2.688),
}  # CDC BIOPRO_J backward equations
ALIASES = {
    "ast": ["LBXSASSI", "LBXAST"],
    "alt": ["LBXSATSI", "LBXALT"],
    "platelets": ["LBXPLTSI"],
}


def read(year, filename):
    p = RAW / str(year) / (filename + ".xpt")
    if not p.exists():
        raise FileNotFoundError(
            f"Missing {p}. Download source NHANES XPTs before Step 10."
        )
    d = pd.read_sas(p, format="xport")
    d.columns = d.columns.str.upper()
    # SAS XPORT sometimes encodes numerical zero as a tiny positive number.
    for col in d.select_dtypes(include="number").columns:
        v = d[col]
        d[col] = v.mask((v > 0) & (v < 1e-70), 0)
    if d.SEQN.duplicated().any():
        raise ValueError(f"Duplicate SEQN: {p}")
    return d


def pick(d, year, filename, field, audit):
    present = [v for v in ALIASES[field] if v in d.columns]
    if len(present) != 1:
        raise ValueError(
            f"{year} {filename}: expected exactly one {field} variable; found {present}"
        )
    v = present[0]
    audit.append(
        dict(
            year=year,
            source_file=filename,
            field=field,
            variable=v,
            n_nonmissing=int(d[v].notna().sum()),
            units="U/L" if field != "platelets" else "10^9/L",
        )
    )
    return d[["SEQN", v]].rename(columns={v: field})


def load():
    frames, audit = [], []
    for i, year in enumerate(YEARS):
        demo, chem, cbc = read(year, DEMO[i]), read(year, CHEM[i]), read(year, CBC[i])
        required = [
            "SEQN",
            "RIDAGEYR",
            "RIAGENDR",
            "RIDSTATR",
            "WTMEC2YR",
            "SDMVSTRA",
            "SDMVPSU",
        ]
        missing = [v for v in required if v not in demo]
        if missing:
            raise ValueError(f"{year} DEMO missing {missing}")
        if "RIDEXPRG" not in demo:
            raise ValueError(f"{year} DEMO missing RIDEXPRG (pregnancy exclusion)")
        d = demo[required + ["RIDEXPRG"]].copy()
        for field, src, filename in [
            ("ast", chem, CHEM[i]),
            ("alt", chem, CHEM[i]),
            ("platelets", cbc, CBC[i]),
        ]:
            d = d.merge(
                pick(src, year, filename, field, audit),
                on="SEQN",
                how="left",
                validate="one_to_one",
            )
        d = d[
            (d.RIDSTATR == 2)
            & (d.RIDAGEYR >= 20)
            & (d.RIDEXPRG != 1)
            & np.isfinite(d.WTMEC2YR)
            & (d.WTMEC2YR > 0)
        ].copy()
        d["age_fib4"] = d.RIDAGEYR.clip(upper=80)
        d["ast_bridged"] = np.where(
            year == 2017, BRIDGE["ast"][0] * d.ast + BRIDGE["ast"][1], d.ast
        )
        d["alt_bridged"] = np.where(
            year == 2017, BRIDGE["alt"][0] * d.alt + BRIDGE["alt"][1], d.alt
        )
        d["year"] = year
        d["period"] = "pre2009" if year < 2009 else "post2009"
        d["age_band"] = pd.cut(
            d.RIDAGEYR,
            [19, 39, 59, 79, np.inf],
            labels=["20-39", "40-59", "60-79", "80+"],
        )
        frames.append(d)
    return pd.concat(frames, ignore_index=True), pd.DataFrame(audit)


def wmean(x, w):
    return float(np.average(x, weights=w))


def wquantile(x, w, q):
    order = np.argsort(x)
    x = x[order]
    w = w[order]
    return float(np.interp(q, (np.cumsum(w) - w / 2) / w.sum(), x))


def describe(d, field):
    s = d[np.isfinite(d[field]) & (d[field] > 0)]
    if s.empty:
        return dict(
            n_valid=0,
            mean=np.nan,
            geo_mean=np.nan,
            median=np.nan,
            p10=np.nan,
            p90=np.nan,
        )
    x = s[field].to_numpy(dtype=float)
    w = s.WTMEC2YR.to_numpy(dtype=float)
    return dict(
        n_valid=len(s),
        mean=wmean(x, w),
        geo_mean=np.exp(wmean(np.log(x), w)),
        median=wquantile(x, w, 0.5),
        p10=wquantile(x, w, 0.1),
        p90=wquantile(x, w, 0.9),
    )


def taylor_mean(d, col):
    """Design-based mean and SE: stratified PSU Taylor linearization.

    Linearized PSU totals are sums of w*(y-mu)/sum(w). With 2 PSUs
    per stratum, stratum variance is n/(n-1)*sum((total-mean_total)^2).
    Strata/PSUs are survey-cycle-specific and never pooled by numeric ID.
    """
    v = d[np.isfinite(d[col]) & (d[col] > 0)].copy()
    if v.empty:
        raise ValueError(f"No valid observations for {col}")
    mu = np.average(v[col], weights=v.WTMEC2YR)
    v["lin"] = v.WTMEC2YR * (v[col] - mu) / v.WTMEC2YR.sum()
    psu = v.groupby(["SDMVSTRA", "SDMVPSU"], observed=True)["lin"].sum().reset_index()
    variance, df = 0.0, 0
    for _, g in psu.groupby("SDMVSTRA"):
        n = len(g)
        if n < 2:
            raise ValueError(
                f"Lonely PSU for {col}; check survey design or use R survey lonely-PSU policy"
            )
        variance += n / (n - 1) * np.square(g["lin"] - g["lin"].mean()).sum()
        df += n - 1
    return float(mu), float(variance), int(df), len(v)


def contrasts_with_ci(data):
    out = []
    for a, b in [(2007, 2009), (2015, 2017)]:
        for col in ["ast", "alt", "platelets", "ast_bridged", "alt_bridged"]:
            if col.endswith("_bridged") and a != 2015:
                continue
            ma, va, dfa, na = taylor_mean(data[data.year == a], col)
            mb, vb, dfb, nb = taylor_mean(data[data.year == b], col)
            delta = mb - ma
            se = np.sqrt(va + vb)
            # Independent NHANES cycles: design degrees of freedom of the two cycles are added.
            df = dfa + dfb
            critical = student_t.ppf(0.975, df)
            out.append(
                dict(
                    from_year=a,
                    to_year=b,
                    marker=col,
                    n_from=na,
                    n_to=nb,
                    mean_from=ma,
                    mean_to=mb,
                    difference=delta,
                    se=se,
                    ci_low=delta - critical * se,
                    ci_high=delta + critical * se,
                    design_df=df,
                )
            )
    return pd.DataFrame(out)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    data, audit = load()
    audit.to_csv(OUT / "variable_audit.csv", index=False)
    rows = []
    for year in YEARS:
        d = data[data.year == year]
        for field in ["ast", "alt", "platelets"]:
            rows.append(
                dict(year=year, marker=field, n_examined=len(d), **describe(d, field))
            )
    means = pd.DataFrame(rows)
    means.to_csv(OUT / "cycle_summary.csv", index=False)
    contrasts_with_ci(data).to_csv(OUT / "survey_taylor_contrasts.csv", index=False)
    bridge_rows = []
    for year in YEARS:
        d = data[data.year == year]
        for field in ["ast", "alt"]:
            for scale, col in [
                ("measured", field),
                ("cdc_2017_to_2015", field + "_bridged"),
            ]:
                bridge_rows.append(
                    dict(year=year, marker=field, scale=scale, **describe(d, col))
                )
    pd.DataFrame(bridge_rows).to_csv(OUT / "cycle_summary_bridged.csv", index=False)

    # Fixed reference population: weighted age-band x sex shares in 1999-2008.
    # Standardization is descriptive, not a survey-design regression.
    ref = data[data.year < 2009].copy()
    ref["cell"] = ref.age_band.astype(str) + "_" + ref.RIAGENDR.astype(int).astype(str)
    shares = ref.groupby("cell", observed=True).WTMEC2YR.sum()
    shares = shares / shares.sum()
    std = []
    for year in YEARS:
        d = data[data.year == year].copy()
        d["cell"] = d.age_band.astype(str) + "_" + d.RIAGENDR.astype(int).astype(str)
        for field in ["ast", "alt", "platelets"]:
            cell_stats = {cell: describe(g, field) for cell, g in d.groupby("cell")}
            if any(
                cell not in cell_stats or cell_stats[cell]["n_valid"] == 0
                for cell in shares.index
            ):
                raise ValueError(
                    f"Cannot standardize {year} {field}: missing reference cell"
                )
            std.append(
                dict(
                    year=year,
                    marker=field,
                    standardized_mean=sum(
                        shares[cell] * cell_stats[cell]["mean"] for cell in shares.index
                    ),
                    standardized_geo_mean=np.exp(
                        sum(
                            shares[cell] * np.log(cell_stats[cell]["geo_mean"])
                            for cell in shares.index
                        )
                    ),
                )
            )
    std = pd.DataFrame(std)
    std.to_csv(OUT / "age_sex_standardized.csv", index=False)

    # Algebraic decomposition: delta(log FIB4) = delta(log age) + delta(log AST)
    # - delta(log platelets) - 0.5 delta(log ALT).
    # Cycle-level log geometric means are illustrative and NOT individual-level
    # high-FIB4 prevalence or a causal decomposition.
    complete = data[
        np.isfinite(data[["ast", "alt", "platelets", "RIDAGEYR"]]).all(axis=1)
    ].copy()
    complete = complete[
        (complete[["ast", "alt", "platelets", "RIDAGEYR"]] > 0).all(axis=1)
    ]
    complete["fib4"] = (
        complete.age_fib4 * complete.ast / (complete.platelets * np.sqrt(complete.alt))
    )
    components = []
    for year, d in complete.groupby("year"):
        w = d.WTMEC2YR.to_numpy()
        rec = dict(
            year=year,
            n_complete=len(d),
            fib4_high_267_pct=100 * wmean((d.fib4 > 2.67).astype(float), w),
        )
        for k, col in [
            ("age", "age_fib4"),
            ("ast", "ast"),
            ("alt", "alt"),
            ("platelets", "platelets"),
            ("fib4", "fib4"),
        ]:
            rec["mean_log_" + k] = wmean(np.log(d[col].to_numpy()), w)
        components.append(rec)
    comp = pd.DataFrame(components).sort_values("year")
    comp.to_csv(OUT / "complete_case_components.csv", index=False)
    contrasts = []
    for a, b in [
        (2005, 2007),
        (2007, 2009),
        (2009, 2011),
        (2013, 2015),
        (2015, 2017),
        (1999, 2017),
    ]:
        r0 = comp[comp.year == a].iloc[0]
        r1 = comp[comp.year == b].iloc[0]
        contributions = {
            "age": r1.mean_log_age - r0.mean_log_age,
            "ast": r1.mean_log_ast - r0.mean_log_ast,
            "platelets": -(r1.mean_log_platelets - r0.mean_log_platelets),
            "alt": -0.5 * (r1.mean_log_alt - r0.mean_log_alt),
        }
        total = sum(contributions.values())
        contrasts.append(
            dict(
                from_year=a,
                to_year=b,
                **{f"log_contribution_{k}": v for k, v in contributions.items()},
                total_log_fib4_change=total,
                implied_fib4_geometric_change_pct=100 * np.expm1(total),
                observed_high_fib4_change_pp=r1.fib4_high_267_pct
                - r0.fib4_high_267_pct,
            )
        )
    pd.DataFrame(contrasts).to_csv(OUT / "fib4_log_decomposition.csv", index=False)

    fig, axes = plt.subplots(3, 1, figsize=(10, 11), sharex=True)
    for ax, field in zip(axes, ["ast", "alt", "platelets"]):
        d = means[means.marker == field]
        ax.plot(d.year, d["mean"], marker="o", label="MEC-weighted mean")
        s = std[std.marker == field]
        ax.plot(
            s.year,
            s.standardized_mean,
            marker="s",
            linestyle="--",
            label="Age/sex-standardized mean",
        )
        ax.axvline(
            2008, color="gray", linestyle=":", label="2007-08 / 2009-10 boundary"
        )
        ax.axvline(
            2016, color="black", linestyle=":", label="2017 chemistry platform boundary"
        )
        ax.set_ylabel(
            field.upper() + (" (U/L)" if field != "platelets" else " (10^9/L)")
        )
        ax.grid(alpha=0.2)
    axes[0].legend(fontsize=8)
    axes[-1].set_xticks(YEARS)
    axes[-1].set_xlabel("NHANES cycle starting year")
    fig.suptitle("NHANES adults 20+: AST, ALT, platelets (descriptive)")
    fig.tight_layout()
    fig.savefig(OUT / "ast_alt_platelets_trends.png", dpi=180)
    plt.close(fig)
    print(f"Step 10 outputs: {OUT}")
    print(
        "CDC BIOPRO_J 2017 bridging applied in cycle_summary_bridged.csv (raw retained)."
    )
    print(
        "Taylor design-based CIs for cycle mean differences: survey_taylor_contrasts.csv."
    )
    print(
        "Bridged enzymes not used in raw FIB-4 decomposition; Step 11 must compare both."
    )
    print(pd.DataFrame(contrasts).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
