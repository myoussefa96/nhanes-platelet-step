# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "pandas>=2.2",
#     "numpy>=1.26",
#     "matplotlib>=3.8",
# ]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "nhanes_data" / "raw"
OUTPUT_DIR = ROOT / "results" / "02_platelet_means"

PLATELET = "LBXPLTSI"
WEIGHT = "WTMEC2YR"

AGE_GROUPS = {
    "age1plus": (1, None),
    "age20plus": (20, None),
    "age6to19": (6, 19),
}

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


def read_xpt(year, filename):
    path = DATA_DIR / str(year) / f"{filename}.xpt"

    df = pd.read_sas(path, format="xport")
    df.columns = df.columns.str.upper()

    return df


def load_cycle(year, demo_file, cbc_file):
    demo = read_xpt(year, demo_file)
    cbc = read_xpt(year, cbc_file)

    df = demo[
        [
            "SEQN",
            "RIDAGEYR",
            "RIAGENDR",
            "RIDRETH1",
            "RIDSTATR",
            "SDMVSTRA",
            "SDMVPSU",
            WEIGHT,
        ]
    ].merge(
        cbc[["SEQN", PLATELET]],
        on="SEQN",
        how="left",
        validate="one_to_one",
    )

    df["year"] = year
    df["cycle"] = f"{year}-{year + 1}"

    return df


def filter_age_group(df, min_age, max_age):
    mask = (df["RIDAGEYR"] >= min_age) & (df["RIDSTATR"] == 2) & (df[WEIGHT] > 1)

    if max_age is not None:
        mask &= df["RIDAGEYR"] <= max_age

    return df.loc[mask].copy()


def summarize(df, year, group, min_age, max_age):
    valid = df.dropna(subset=[PLATELET, WEIGHT])

    x = valid[PLATELET]
    w = valid[WEIGHT]

    weighted_mean = np.average(x, weights=w)

    weighted_sd = np.sqrt(
        np.average(
            (x - weighted_mean) ** 2,
            weights=w,
        )
    )

    return {
        "year": year,
        "cycle": f"{year}-{year + 1}",
        "age_group": group,
        "min_age": min_age,
        "max_age": max_age,
        "n_total": len(df),
        "n_valid": len(valid),
        "n_missing": len(df) - len(valid),
        "missing_pct": 100 * (len(df) - len(valid)) / len(df),
        "mean": x.mean(),
        "weighted_mean": weighted_mean,
        "sd": x.std(),
        "weighted_sd": weighted_sd,
        "median": x.median(),
        "min": x.min(),
        "max": x.max(),
        # Quality-control indicators.
        # Flag extreme values but do not exclude them.
        "n_below_20": int((x < 20).sum()),
        "n_above_900": int((x > 900).sum()),
        "n_at_or_above_999_9": int((x >= 999.9 - 1e-8).sum()),
    }


def plot_group(results, group):
    fig, ax = plt.subplots(figsize=(12, 6))

    ax.plot(
        results["cycle"],
        results["mean"],
        marker="o",
        linestyle="--",
        label="Unweighted mean",
    )

    ax.plot(
        results["cycle"],
        results["weighted_mean"],
        marker="o",
        linewidth=2,
        label="Survey-weighted mean",
    )

    ax.set_title(f"NHANES platelet trends: {group}")
    ax.set_xlabel("NHANES cycle")
    ax.set_ylabel("Platelet count (10⁹/L)")
    ax.tick_params(axis="x", rotation=45)
    ax.grid(alpha=0.25)
    ax.legend()

    fig.tight_layout()

    fig.savefig(
        OUTPUT_DIR / f"platelet_trend_{group}.png",
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)


def plot_comparison(all_results, relative=False):
    fig, ax = plt.subplots(figsize=(12, 6))

    labels = {
        "age1plus": "All ages (1+)",
        "age20plus": "Adults (20+)",
        "age6to19": "Children (6–19)",
    }

    column = "pct_change_from_baseline" if relative else "weighted_mean"

    for group, results in all_results.items():
        ax.plot(
            results["cycle"],
            results[column],
            marker="o",
            linewidth=2,
            label=labels[group],
        )

    if relative:
        ax.axhline(0, linestyle="--", alpha=0.5)
        ax.set_ylabel("Change from 1999–2000 (%)")
        filename = "platelet_comparison_relative.png"
    else:
        ax.set_ylabel("Weighted platelet count (10⁹/L)")
        filename = "platelet_comparison_absolute.png"

    ax.set_title("NHANES platelet trends by age group")
    ax.set_xlabel("NHANES cycle")
    ax.tick_params(axis="x", rotation=45)
    ax.grid(alpha=0.25)
    ax.legend()

    fig.tight_layout()

    fig.savefig(
        OUTPUT_DIR / filename,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)


def main():
    OUTPUT_DIR.mkdir(exist_ok=True)

    # Load each cycle only once.
    cycles = {
        year: load_cycle(year, demo_file, cbc_file)
        for year, (demo_file, cbc_file) in FILES.items()
    }

    all_results = {}

    for group, (min_age, max_age) in AGE_GROUPS.items():
        print(f"\n{'=' * 60}")
        print(f"AGE GROUP: {group}")
        print(f"{'=' * 60}")

        summaries = []
        datasets = []

        for year, raw_df in cycles.items():
            df = filter_age_group(raw_df, min_age, max_age)

            df["age_group"] = group

            summary = summarize(
                df,
                year,
                group,
                min_age,
                max_age,
            )

            summaries.append(summary)
            datasets.append(df)

            print(
                f"[{summary['cycle']}] "
                f"N={summary['n_valid']:,} | "
                f"Mean={summary['mean']:.2f} | "
                f"Weighted={summary['weighted_mean']:.2f} | "
                f"Min={summary['min']:.1f} | "
                f"Max={summary['max']:.1f}"
            )

        results = pd.DataFrame(summaries)

        baseline = results["weighted_mean"].iloc[0]

        results["change_from_baseline"] = results["weighted_mean"] - baseline

        results["pct_change_from_baseline"] = 100 * (
            results["weighted_mean"] / baseline - 1
        )

        results.to_csv(
            OUTPUT_DIR / f"platelet_summary_{group}.csv",
            index=False,
        )

        pd.concat(datasets, ignore_index=True).to_csv(
            OUTPUT_DIR / f"platelet_participants_{group}.csv",
            index=False,
        )

        all_results[group] = results

        plot_group(results, group)

        print("\nSUMMARY")
        print(results.round(2).to_string(index=False))

    # Combined summary for all age groups.
    pd.concat(
        all_results.values(),
        ignore_index=True,
    ).to_csv(
        OUTPUT_DIR / "platelet_summary_all_groups.csv",
        index=False,
    )

    plot_comparison(all_results, relative=False)
    plot_comparison(all_results, relative=True)

    print(f"\nResults saved to {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
