# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas>=2.2", "numpy>=1.26", "matplotlib>=3.8", "statsmodels>=0.14", "scipy>=1.11"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""Descriptive structural-break search on ten NHANES cycle estimates."""

from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import t as student_t
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "nhanes_data" / "raw"
OUTPUT_DIR = ROOT / "results" / "05_breakpoint"
FILES = {
    1999: ("DEMO", "LAB25"),
    2001: ("DEMO_B", "L25_B"),
    2003: ("DEMO_C", "L25_C"),
    2005: ("DEMO_D", "CBC_D"),
    2007: ("DEMO_E", "CBC_E"),
    2009: ("DEMO_F", "CBC_F"),
    2011: ("DEMO_G", "CBC_G"),
    2013: ("DEMO_H", "CBC_H"),
    2015: ("DEMO_I", "CBC_I"),
    2017: ("DEMO_J", "CBC_J"),
}
GROUPS = {"age20plus": (20, np.inf), "age6to19": (6, 19)}
LABELS = {"age20plus": "Adults (20+)", "age6to19": "Children (6-19)"}
PERCENTILES = [5, 10, 25, 50, 75, 90, 95]
YEARS = np.array(list(FILES))
# pandas may decode SAS zero weights as 5.4e-79; safeguard after RIDSTATR == 2.
ZERO_WEIGHT_TOLERANCE = 1e-70


def read_xpt(year, name):
    path = DATA_DIR / str(year) / f"{name}.xpt"
    if not path.is_file():
        raise FileNotFoundError(path)
    df = pd.read_sas(path, format="xport")
    df.columns = df.columns.str.upper()
    return df


def summarize():
    samples = []
    rows = []
    for year, (demo, cbc) in FILES.items():
        d = read_xpt(year, demo)[
            [
                "SEQN",
                "RIDAGEYR",
                "RIDSTATR",
                "WTMEC2YR",
                "RIAGENDR",
                "SDMVSTRA",
                "SDMVPSU",
            ]
        ]
        c = read_xpt(year, cbc)[["SEQN", "LBXPLTSI"]]
        d = d.merge(c, on="SEQN", how="left", validate="one_to_one")
        d = d[
            (d.RIDSTATR == 2)
            & np.isfinite(d.LBXPLTSI)
            & np.isfinite(d.WTMEC2YR)
            & (d.WTMEC2YR >= ZERO_WEIGHT_TOLERANCE)
        ]
        d = d.assign(year=year)
        samples.append(d)
        for group, (lo, hi) in GROUPS.items():
            s = d[d.RIDAGEYR.between(lo, hi)]
            if s.empty:
                raise ValueError(f"Empty sample: {year}, {group}")
            x, w = s.LBXPLTSI.to_numpy(), s.WTMEC2YR.to_numpy()
            order = np.argsort(x, kind="stable")
            xs, ws = x[order], w[order]
            values, starts = np.unique(xs, return_index=True)
            cum = np.cumsum(np.add.reduceat(ws, starts))
            q = values[np.searchsorted(cum / cum[-1], np.array(PERCENTILES) / 100)]
            for metric, value in zip(
                ["mean"] + [f"P{p}" for p in PERCENTILES],
                [np.average(x, weights=w), *q],
            ):
                rows.append(
                    dict(
                        year=year,
                        age_group=group,
                        metric=metric,
                        value=value,
                        n_valid=len(s),
                        sum_weights=w.sum(),
                    )
                )
    return pd.DataFrame(rows), pd.concat(samples, ignore_index=True)


def fit_models(y):
    """Equal cycle weights; BIC counts searched breakpoint as one parameter.
    This is a descriptive BIC approximation, not a calibrated change-point test.
    """
    n = len(y)
    t = (YEARS - YEARS[0]) / 2
    ones = np.ones(n)
    rows = []
    predictions = {}

    def fit(model, design, split=None):
        beta = np.linalg.lstsq(design, y, rcond=None)[0]
        pred = design @ beta
        rss = float(np.sum((y - pred) ** 2))
        k = design.shape[1] + int(split is not None)
        # Common residual variance parameter omitted from every BIC equally.
        bic = n * np.log(max(rss / n, np.finfo(float).eps)) + k * np.log(n)
        first = int(YEARS[split]) if split is not None else None
        step = float(beta[-1]) if split is not None else np.nan
        row = dict(
            model=model,
            first_post_year=first,
            last_pre_year=int(YEARS[split - 1]) if split is not None else None,
            n_pre=split,
            n_post=n - split if split is not None else None,
            rss=rss,
            bic=bic,
            k=k,
            step_change=step,
            step_pct=100 * step / (pred[split] - step)
            if split is not None and pred[split] - step != 0
            else np.nan,
        )
        rows.append(row)
        predictions[(model, first)] = pred

    fit("constant", ones[:, None])
    fit("linear", np.column_stack([ones, t]))
    for split in range(2, n - 1):
        post = (np.arange(n) >= split).astype(float)
        fit("step", np.column_stack([ones, post]), split)
        fit("linear_plus_step", np.column_stack([ones, t, post]), split)
    return pd.DataFrame(rows), predictions


def save(fig, name):
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / name, dpi=300, bbox_inches="tight")
    plt.close(fig)


def axis(ax):
    ax.set_xticks(YEARS, [f"{y}-{y + 1}" for y in YEARS], rotation=45, ha="right")
    ax.grid(alpha=0.25)
    ax.set_xlabel("NHANES cycle")


def adjusted_step(people):
    """Fixed 2009 contrast; cluster sandwich and stratified Taylor variance."""
    rows, counts = [], []
    for group, (lo, hi) in GROUPS.items():
        base = people[people["RIDAGEYR"].between(lo, hi)].copy()
        # Common complete-case sample for all models; log requires positive counts.
        d = base[
            (base["LBXPLTSI"] > 0)
            & base["RIAGENDR"].isin([1, 2])
            & np.isfinite(base["RIDAGEYR"])
            & np.isfinite(base["SDMVSTRA"])
            & np.isfinite(base["SDMVPSU"])
        ].copy()
        if d.empty or d["year"].nunique() != len(YEARS):
            raise ValueError(f"Incomplete regression sample: {group}")
        d["post"] = (d["year"] >= 2009).astype(float)
        d["age"] = d["RIDAGEYR"] - d["RIDAGEYR"].mean()
        d["female"] = (d["RIAGENDR"] == 2).astype(float)
        d["time"] = (d["year"] - 1999) / 2
        d["stratum"] = d["year"].astype(str) + "_" + d["SDMVSTRA"].astype(str)
        d["cluster"] = d["stratum"] + "_" + d["SDMVPSU"].astype(str)
        # Normalize globally, preserving relative MEC weights across cycles.
        w = (d["WTMEC2YR"] / d["WTMEC2YR"].mean()).to_numpy()
        y = np.log(d["LBXPLTSI"].to_numpy())
        for year in YEARS:
            a = base[base["year"] == year]
            b = d[d["year"] == year]
            counts.append(
                dict(
                    age_group=group,
                    year=year,
                    n_eligible=len(a),
                    n_regression=len(b),
                    n_excluded=len(a) - len(b),
                    n_nonpositive=int((a["LBXPLTSI"] <= 0).sum()),
                )
            )
        designs = {
            "unadjusted": ["post"],
            "age_sex": ["post", "age", "female"],
            "age_sex_nonlinear": ["post", "age", "age_squared", "female"],
            "age_sex_time": ["post", "age", "female", "time"],
        }
        d["age_squared"] = d["age"] ** 2
        for model, cols in designs.items():
            X = sm.add_constant(d[cols], has_constant="add").to_numpy()
            fit = sm.WLS(y, X, weights=w).fit()
            robust = fit.get_robustcov_results(
                cov_type="cluster", groups=d["cluster"].to_numpy(), use_t=True
            )
            beta = float(fit.params[1])
            # Taylor linearization: center PSU score totals within each stratum.
            scores = X * (w * fit.resid)[:, None]
            score_df = pd.DataFrame(scores)
            score_df["stratum"] = d["stratum"].to_numpy()
            score_df["cluster"] = d["cluster"].to_numpy()
            psu = score_df.groupby(["stratum", "cluster"]).sum()
            meat = np.zeros((X.shape[1], X.shape[1]))
            df_design = 0
            lonely = 0
            for _, block in psu.groupby(level=0):
                z = block.to_numpy()
                m = len(z)
                if m < 2:
                    lonely += 1
                    continue
                z = z - z.mean(axis=0)
                meat += m / (m - 1) * (z.T @ z)
                df_design += m - 1
            bread = np.linalg.inv(X.T @ (w[:, None] * X))
            # Do not silently drop singleton strata from a reported Taylor CI.
            se_taylor = (
                np.sqrt(max(0, (bread @ meat @ bread)[1, 1]))
                if not lonely and df_design > 0
                else np.nan
            )
            for method, se, df_ci in [
                ("cluster_robust", float(robust.bse[1]), d["cluster"].nunique() - 1),
                ("stratified_taylor", se_taylor, df_design),
            ]:
                margin = student_t.ppf(0.975, df_ci) * se if df_ci > 0 else np.nan
                rows.append(
                    dict(
                        age_group=group,
                        model=model,
                        variance_method=method,
                        n=len(d),
                        n_clusters=d["cluster"].nunique(),
                        n_strata=d["stratum"].nunique(),
                        singleton_strata=lonely,
                        df=df_ci,
                        log_step=beta,
                        se=se,
                        change_pct=100 * np.expm1(beta),
                        ci_lower=100 * np.expm1(beta - margin),
                        ci_upper=100 * np.expm1(beta + margin),
                    )
                )
    result = pd.DataFrame(rows)
    result.to_csv(OUTPUT_DIR / "regression_results.csv", index=False)
    pd.DataFrame(counts).to_csv(
        OUTPUT_DIR / "regression_sample_summary.csv", index=False
    )
    plot = result[
        (result["variance_method"] == "cluster_robust")
        & result["model"].isin(["unadjusted", "age_sex"])
    ]
    fig, ax = plt.subplots(figsize=(9, 5))
    for i, (_, r) in enumerate(plot.iterrows()):
        ax.errorbar(
            r["change_pct"],
            i,
            xerr=[[r["change_pct"] - r["ci_lower"]], [r["ci_upper"] - r["change_pct"]]],
            fmt="o",
            capsize=4,
        )
    ax.set_yticks(
        range(len(plot)),
        [f"{LABELS[r.age_group]}: {r.model}" for r in plot.itertuples()],
    )
    ax.axvline(0, linestyle=":")
    ax.set_xlabel("Geometric mean change (%) and 95% CI")
    ax.grid(alpha=0.25)
    save(fig, "adjusted_step_comparison.png")
    return result


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    summary, people = summarize()
    summary.to_csv(OUTPUT_DIR / "cycle_estimates.csv", index=False)
    candidates, comparisons, winners, changes = [], [], [], []
    for (group, metric), d in summary.groupby(["age_group", "metric"], sort=False):
        d = d.sort_values("year")
        y = d.value.to_numpy()
        if not np.array_equal(d.year.to_numpy(), YEARS) or not np.isfinite(y).all():
            raise ValueError(f"Incomplete series: {group}, {metric}")
        fits, predictions = fit_models(y)
        fits.insert(0, "metric", metric)
        fits.insert(0, "age_group", group)
        fits["delta_bic"] = fits.bic - fits.bic.min()
        candidates.append(fits)
        best = fits.loc[fits.groupby("model").bic.idxmin()].copy()
        comparisons.append(best)
        overall = best.loc[best.bic.idxmin()].copy()
        best_step = (
            best[best.model.isin(["step", "linear_plus_step"])]
            .sort_values("bic")
            .iloc[0]
        )
        overall["best_break_model"] = best_step.model
        overall["best_break_first_post_year"] = best_step.first_post_year
        overall["break_bic_minus_best_no_break"] = (
            best_step.bic - best[best.model.isin(["constant", "linear"])].bic.min()
        )
        winners.append(overall)
        for i in range(1, len(y)):
            changes.append(
                dict(
                    age_group=group,
                    metric=metric,
                    previous_year=YEARS[i - 1],
                    year=YEARS[i],
                    absolute_change=y[i] - y[i - 1],
                    pct_change=100 * (y[i] / y[i - 1] - 1),
                )
            )
        if metric == "mean":
            fig, ax = plt.subplots(figsize=(11, 6))
            ax.plot(YEARS, y, "o-", label="Observed weighted mean")
            for _, r in best.iterrows():
                first = None if pd.isna(r.first_post_year) else int(r.first_post_year)
                pred = predictions[(r.model, first)]
                ax.plot(YEARS, pred, "--", label=f"{r.model} (BIC {r.bic:.1f})")
            if pd.notna(overall.first_post_year):
                ax.axvline(
                    overall.first_post_year - 1, linestyle=":", label="Selected break"
                )
            axis(ax)
            ax.set_ylabel("Platelets (10^9/L)")
            ax.set_title(LABELS[group])
            ax.legend()
            save(fig, f"breakpoint_model_{group}.png")
    fits = pd.concat(candidates, ignore_index=True)
    models = pd.concat(comparisons, ignore_index=True)
    wins = pd.DataFrame(winners)
    changes = pd.DataFrame(changes)
    fits.to_csv(OUTPUT_DIR / "breakpoint_candidates.csv", index=False)
    models.to_csv(OUTPUT_DIR / "model_comparison.csv", index=False)
    wins.to_csv(OUTPUT_DIR / "best_breakpoints.csv", index=False)
    wins[wins.metric != "mean"].to_csv(
        OUTPUT_DIR / "breakpoint_by_percentile.csv", index=False
    )
    changes.to_csv(OUTPUT_DIR / "cycle_to_cycle_changes.csv", index=False)
    fig, ax = plt.subplots(figsize=(11, 6))
    for group in GROUPS:
        d = changes[(changes.age_group == group) & (changes.metric == "mean")]
        ax.plot(d["year"], d["pct_change"], "o-", label=LABELS[group])
    ax.axhline(0, linestyle=":")
    axis(ax)
    ax.set_ylabel("Change from previous cycle (%)")
    ax.legend()
    save(fig, "cycle_to_cycle_changes.png")
    fig, ax = plt.subplots(figsize=(11, 6))
    for (group, model), d in fits[
        (fits.metric == "mean") & fits.first_post_year.notna()
    ].groupby(["age_group", "model"]):
        ax.plot(d.first_post_year, d.delta_bic, "o-", label=f"{LABELS[group]}: {model}")
    axis(ax)
    ax.set_xlabel("First post-break cycle")
    ax.set_ylabel("BIC minus best overall BIC")
    ax.legend()
    save(fig, "breakpoint_bic_comparison.png")
    fig, ax = plt.subplots(figsize=(11, 6))
    for group in GROUPS:
        d = (
            wins[(wins.age_group == group) & (wins.metric != "mean")]
            .set_index("metric")
            .loc[[f"P{p}" for p in PERCENTILES]]
        )
        ax.plot(
            PERCENTILES,
            d.best_break_first_post_year,
            "o--",
            label=f"{LABELS[group]}: best break candidate",
        )
        selected = d.first_post_year.notna()
        ax.scatter(
            np.array(PERCENTILES)[selected],
            d.loc[selected, "first_post_year"],
            marker="x",
            s=100,
            label=f"{LABELS[group]}: break wins overall",
        )
    ax.set_xticks(PERCENTILES)
    ax.set_yticks(YEARS)
    ax.set_xlabel("Percentile")
    ax.set_ylabel("First post-break cycle")
    ax.grid(alpha=0.25)
    ax.legend()
    save(fig, "breakpoint_by_percentile.png")
    regression = adjusted_step(people)
    cols = [
        "age_group",
        "metric",
        "model",
        "first_post_year",
        "best_break_first_post_year",
        "break_bic_minus_best_no_break",
    ]
    report = wins[cols].to_string(index=False)
    print(report)
    (OUTPUT_DIR / "notebook_entry.md").write_text(
        "# Step 5: Structural breakpoint search\n\n"
        "Ten cycle estimates per series; equal cycle weights in regression. Survey weights used within cycles. "
        "All seven eligible splits searched with at least two cycles per side. Four models compared by approximate BIC; "
        "the searched breakpoint counts as one additional parameter. Negative break-minus-no-break BIC favors a break. "
        "No-break winners have no selected break year; best candidate is reported separately.\n\n```text\n"
        + report
        + "\n```\n\n"
        "Cycle-level search is descriptive: no formal change-point significance or causal attribution. "
        "The first post-break cycle does not identify an exact calendar date. Percentiles are correlated.\n",
        encoding="utf-8",
    )

    with (OUTPUT_DIR / "notebook_entry.md").open("a", encoding="utf-8") as f:
        f.write(
            "\n## Fixed 2009 person-level regression\n\n"
            "Weighted log platelet regression, globally normalized MEC weights; age and sex adjustment, "
            "quadratic age and common time-trend sensitivity models. Cluster IDs nest PSU within cycle and stratum. "
            "Cluster-robust and stratified Taylor intervals are reported; Taylor intervals are withheld for singleton strata. "
            "Taylor variance uses observed eligible PSUs (not a full survey-domain implementation). "
            "Intervals are conditional on the selected breakpoint and do not account for breakpoint selection or cycle-level shocks. "
            "Effects concern geometric means, not arithmetic means. No causal inference.\n\n```text\n"
            + regression[
                [
                    "age_group",
                    "model",
                    "variance_method",
                    "change_pct",
                    "ci_lower",
                    "ci_upper",
                ]
            ]
            .round(3)
            .to_string(index=False)
            + "\n```\n"
        )


if __name__ == "__main__":
    main()
