# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas>=2.2", "numpy>=1.26"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""Prepare Gopalkrishnan et al. 1999-2018 sensitivity cohort.

Run: uv run scripts/16a_gopalkrishnan_prepare.py
Input: results/09_reproduce_fib4/participants_harmonised.csv (Step 09b).
Outputs: results/16_gopalkrishnan/{participants.csv,flow.csv,diagnostics.csv}.

The source codebooks establish the ALQ unit/category and HCV RNA codes.
The published paper does not specify whether missing hepatitis results were
excluded; both exclusion conventions are therefore retained for comparison. This is a raw (not platelet-corrected) replication.
"""

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "results/09_reproduce_fib4/participants_harmonised.csv"
OUT = ROOT / "results/16_gopalkrishnan"
YEARS = list(range(1999, 2018, 2))
PERIODS = {
    "1999-2004": [1999, 2001, 2003],
    "2005-2012": [2005, 2007, 2009, 2011],
    "2013-2018": [2013, 2015, 2017],
}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if not SRC.exists():
        raise SystemExit(
            f"Missing {SRC}. First run: uv run scripts/09b_harmonise_variables.py"
        )
    d = pd.read_csv(SRC, low_memory=False)
    required = [
        "SEQN",
        "year",
        "RIDAGEYR",
        "RIAGENDR",
        "RIDSTATR",
        "WTMEC4YR",
        "WTMEC2YR",
        "SDMVSTRA",
        "SDMVPSU",
        "ast",
        "alt",
        "platelets",
        "hbv",
        "hcv_rna",
        "hcv_antibody",
        "alc_freq",
        "alc_unit",
        "alc_qty",
        "alc_year",
        "alc_lifetime",
        "alc_category",
        "alc_ever2017",
        "waist",
        "bpsy",
        "bpdi",
        "bp_rx_told",
    ]
    missing = sorted(set(required) - set(d))
    if missing:
        raise SystemExit(f"Missing columns in harmonised input: {missing}")
    if d.SEQN.duplicated().any():
        raise SystemExit("Duplicate SEQN in input")
    if sorted(d.year.dropna().unique().tolist()) != YEARS:
        raise SystemExit("Unexpected NHANES cycle years in input")
    for col in required:
        d[col] = pd.to_numeric(d[col], errors="coerce")
    # NHANES XPT SAS special missing codes sometimes decode as tiny values.
    for col in ["ast", "alt", "platelets", "WTMEC4YR", "WTMEC2YR"]:
        d[col] = d[col].mask(d[col].abs().between(0, 1e-70, inclusive="neither"))
    d["period"] = pd.NA
    for p, yrs in PERIODS.items():
        d.loc[d.year.isin(yrs), "period"] = p

    # CDC pooled-era MEC weighting: each 2-year cycle contributes 1/k of era.
    # 1999-2002 provides a 4-year MEC weight; its two cycles together must
    # contribute 2/k, so multiply WTMEC4YR by 2/k for each of those records.
    d["weight"] = np.nan
    for p, yrs in PERIODS.items():
        k = len(yrs)
        idx = d.year.isin(yrs)
        early = idx & d.year.isin([1999, 2001])
        later = idx & ~d.year.isin([1999, 2001])
        d.loc[early, "weight"] = d.loc[early, "WTMEC4YR"] * 2 / k
        d.loc[later, "weight"] = d.loc[later, "WTMEC2YR"] / k
    d["stratum"] = d.SDMVSTRA
    d["psu"] = d.SDMVPSU
    d["cycle_stratum"] = (
        d.year.astype(str) + "_" + d.stratum.astype("Int64").astype(str)
    )

    male = d.RIAGENDR.eq(1)
    female = d.RIAGENDR.eq(2)
    # CDC ALQ120Q frequency with ALQ120U unit (1=week, 2=month, 3=year).
    # ALQ130: usual number of drinks on drinking days. Standard drink = 14g.
    # ALQ120U codes verified in CDC 1999, 2005, 2011 and 2015 codebooks.
    annual = d.alc_freq.where(d.alc_freq.between(0, 365)) * d.alc_unit.map(
        {1: 52, 2: 12, 3: 1}
    )
    # 77/99 (early cycles) and 777/999 (later cycles) are nonresponse.
    # 2017-18 top-code 15 represents 15+ drinks.
    drinks = d.alc_qty.where(d.alc_qty.between(1, 95) & ~d.alc_qty.isin([77, 99]))
    grams = annual * drinks * 14 / 365
    grams = grams.mask(d.alc_freq.eq(0), 0)
    # Treat explicit no-alcohol responses as zero, not missing.
    grams = grams.mask(d.alc_year.eq(2) & d.alc_lifetime.eq(2) & grams.isna(), 0)
    # 2017-2020 ALQ121 categorical frequency (occasions/year). Assumed rule: the
    # upper end of each CDC response interval, used by the closest fits to the
    # published Table 1 in searches over plausible choices (2026-12-07); the
    # paper does not state the mapping. Midpoints are a sensitivity analysis (Step 17c).
    freq2017 = d.alc_category.map(
        {
            0: 0,
            1: 365,
            2: 312,
            3: 208,
            4: 104,
            5: 52,
            6: 36,
            7: 12,
            8: 11,
            9: 6,
            10: 2,
        }
    )
    recent = d.year.eq(2017)
    g2017 = freq2017 * drinks * 14 / 365
    g2017 = g2017.mask(freq2017.eq(0) | d.alc_ever2017.eq(2), 0)
    grams.loc[recent] = g2017.loc[recent]
    d["alcohol_g_day"] = grams
    # Paper: increased drinking >=30 g/day men, >=20 g/day women.
    d["alcohol_group"] = np.select(
        [male & grams.ge(30), female & grams.ge(20), (male | female) & grams.ge(0)],
        ["increased", "increased", "not_increased"],
        default="unknown",
    )
    # HBV surface antigen positive=1, negative=2. CDC HEPC_H/HEPC_I:
    # LBXHCR 1=RNA positive, 2=RNA negative, 3=screening antibody negative.
    # Earlier cycles: antibody negative=2 can establish HCV negative when
    # reflex RNA is absent. Other missing/indeterminate tests stay unknown.
    hbv_negative = d.hbv.eq(2)
    hbv_positive = d.hbv.eq(1)
    hcv_positive = d.hcv_rna.eq(1)
    hcv_negative = d.hcv_rna.isin([2, 3]) | (d.hcv_rna.isna() & d.hcv_antibody.eq(2))
    d["hepatitis_status"] = np.select(
        [hbv_positive | hcv_positive, hbv_negative & hcv_negative],
        ["positive", "negative"],
        default="unknown",
    )

    valid_fib4 = d.RIDAGEYR.ge(20) & d.ast.ge(0) & d.alt.gt(0) & d.platelets.gt(0)
    d["fib4"] = np.where(
        valid_fib4, d.RIDAGEYR * d.ast / (d.platelets * np.sqrt(d.alt)), np.nan
    )
    threshold = np.where(d.RIDAGEYR.gt(65), 3.25, 2.67)
    d["fib4_threshold"] = threshold
    d["high_fib4"] = np.where(valid_fib4, (d.fib4 > threshold).astype(float), np.nan)
    # Do not impose smoking, metabolic syndrome, or fasting eligibility:
    # those are not stated requirements for the reported sensitivity outcome.
    base_rules = [
        (
            "MEC examined, positive pooled weight and design identifiers",
            d.RIDSTATR.eq(2) & d.weight.gt(0) & d.stratum.notna() & d.psu.notna(),
        ),
        ("age >=20 and known sex", d.RIDAGEYR.ge(20) & (male | female)),
    ]
    # Inferred rule, not stated by Gopalkrishnan et al.: metabolic syndrome must be
    # classifiable (their Table 1 reports metabolic syndrome and BMI for every
    # participant; this rule gave the closest fit across all 80 published Table 1 counts in a search over
    # plausible choices, 2026-12-07). In practice: waist measured, and blood pressure
    # known (both mean readings, or a high reading, or told to take medicine, BPQ040A).
    high_bp = d.bpsy.ge(130) | d.bpdi.ge(85) | d.bp_rx_told.eq(1)
    mets_classifiable = d.waist.notna() & (high_bp | (d.bpsy.notna() & d.bpdi.notna()))
    final_rules = [
        ("alcohol group known", d.alcohol_group.ne("unknown")),
        ("metabolic syndrome classifiable", mets_classifiable),
        ("FIB-4 complete", d.high_fib4.notna()),
    ]
    # Strict: exclude positive and unknown; permissive: exclude positive only.
    # Both are run without selecting whichever agrees better with the paper.
    variants = {
        "exclude_unknown": d.hepatitis_status.eq("negative"),
        "exclude_positive_only": d.hepatitis_status.ne("positive"),
    }
    flow = []
    for variant, hepatitis_rule in variants.items():
        retained = pd.Series(True, index=d.index)
        rules = base_rules + [("hepatitis: " + variant, hepatitis_rule)] + final_rules
        for stage, rule in rules:
            retained &= rule.fillna(False)
            for period in PERIODS:
                ix = d.period.eq(period)
                for group in ["all", "increased", "not_increased"]:
                    gx = (
                        pd.Series(True, index=d.index)
                        if group == "all"
                        else d.alcohol_group.eq(group)
                    )
                    flow.append(
                        {
                            "variant": variant,
                            "period": period,
                            "alcohol_group": group,
                            "stage": stage,
                            "n_remaining": int((retained & ix & gx).sum()),
                        }
                    )
        d["eligible_" + variant] = retained.astype(int)
    # Backward-compatible eligibility indicator for primary strict specification.
    d["eligible"] = d["eligible_exclude_unknown"]
    outcols = [
        "SEQN",
        "year",
        "period",
        "RIAGENDR",
        "RIDAGEYR",
        "weight",
        "stratum",
        "psu",
        "cycle_stratum",
        "alcohol_g_day",
        "alcohol_group",
        "hepatitis_status",
        "ast",
        "alt",
        "platelets",
        "fib4",
        "fib4_threshold",
        "high_fib4",
        "eligible",
        "eligible_exclude_unknown",
        "eligible_exclude_positive_only",
    ]
    d[outcols].to_csv(OUT / "participants.csv", index=False)
    pd.DataFrame(flow).to_csv(OUT / "flow.csv", index=False)
    diagnostics = (
        d.groupby(["year", "alcohol_group", "hepatitis_status"], dropna=False)
        .agg(
            n=("SEQN", "size"),
            eligible_strict=("eligible_exclude_unknown", "sum"),
            eligible_positive_only=("eligible_exclude_positive_only", "sum"),
        )
        .reset_index()
    )
    diagnostics.to_csv(OUT / "diagnostics.csv", index=False)
    print("Saved", OUT / "participants.csv")
    for variant in variants:
        eligible = d["eligible_" + variant].eq(1)
        print(
            variant,
            "eligible N:",
            int(eligible.sum()),
            "alcohol groups:",
            d.loc[eligible, "alcohol_group"].value_counts().to_dict(),
        )
    print("Published sensitivity totals: increased=2275, not_increased=39944")
    print(
        "CDC ALQ and HEPC codes verified; ALQ121 upper ends, metabolic syndrome classifiability and hepatitis missingness remain analytic choices."
    )


if __name__ == "__main__":
    main()
