# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas>=2.2", "numpy>=1.26"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""Step 12: publication summaries, not copies of Step 11 outputs.

Primary estimand: Lee et al. Figure 2 adjusted six-group endpoint changes.
Whole-population age-standardized estimate is a separate secondary estimand;
this script does not silently substitute Step 11b's unadjusted estimates.

Run: uv run scripts/12_summarize_fib4_impact.py
Optional covariance-aware CIs from Step 12b are merged when available.
"""

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
IN = ROOT / "results" / "11_fib4_sensitivity"
OUT = ROOT / "results" / "12_fib4_impact"
TOL = 1e-8


def load(name):
    p = IN / name
    if not p.is_file():
        raise SystemExit(f"Missing {p}. Run corrected Step 11c first.")
    return pd.read_csv(p)


def main():
    check = load("adjusted_identity_check_mec.csv")
    if len(check) != 30 or not {"estimate_pp", "estimate"}.issubset(check):
        raise SystemExit(
            "Step 9 identity check is absent or incomplete (30 rows required)."
        )
    discrepancy = (check.estimate_pp - check.estimate).abs()
    if discrepancy.isna().any() or discrepancy.max() > TOL:
        raise SystemExit(
            f"Step 9 identity FAILED: max difference {discrepancy.max()} pp"
        )

    changes = load("adjusted_margins_mec.csv")
    changes = changes[changes.metric.eq("figure2_change")].copy()
    dims = ["chemistry", "age_rule", "pregnancy", "alcohol", "mets"]
    key = ["platelet_scenario"] + dims
    if changes.duplicated(key).any():
        raise SystemExit("Duplicate adjusted endpoint change rows.")
    raw = changes[changes.platelet_scenario.eq("none")][
        dims + ["estimate_pp", "ci_lower_pp", "ci_upper_pp"]
    ]
    raw = raw.rename(
        columns={
            "estimate_pp": "raw_change_pp",
            "ci_lower_pp": "raw_ci_lower_pp",
            "ci_upper_pp": "raw_ci_upper_pp",
        }
    )
    if raw.duplicated(dims).any():
        raise SystemExit("Ambiguous uncorrected endpoint changes.")
    endpoint = changes.merge(raw, on=dims, validate="many_to_one")
    if endpoint.raw_change_pp.isna().any():
        raise SystemExit("Missing baseline comparison for some scenarios.")
    endpoint["removed_pp"] = endpoint.raw_change_pp - endpoint.estimate_pp
    # Guard from Step 11c: ratio is not interpretable if raw trend CI includes 0.
    valid = (endpoint.raw_ci_lower_pp > 0) | (endpoint.raw_ci_upper_pp < 0)
    valid &= endpoint.raw_change_pp.abs() > 1e-10
    endpoint["share_removed_pct"] = np.where(
        valid, 100 * endpoint.removed_pp / endpoint.raw_change_pp, np.nan
    )
    endpoint["share_status"] = np.where(
        valid, "raw_change_CI_excludes_zero", "suppressed_raw_change_CI_includes_zero"
    )
    endpoint["removed_ci_lower_pp"] = np.nan
    endpoint["removed_ci_upper_pp"] = np.nan
    endpoint["share_removed_ci_lower_pct"] = np.nan
    endpoint["share_removed_ci_upper_pct"] = np.nan
    endpoint["paired_ci_status"] = "not_estimated"

    # Step 12b estimates the paired cross-scenario covariance with a common
    # replicate-weight design; do not derive it from independent marginal CIs.
    repfile = OUT / "adjusted_paired_replicate_ci.csv"
    if repfile.exists():
        rep = pd.read_csv(repfile)
        repkeys = ["platelet_scenario", "chemistry", "alcohol", "mets"]
        ci_cols = [
            "removed_ci_lower_pp",
            "removed_ci_upper_pp",
            "share_removed_ci_lower_pct",
            "share_removed_ci_upper_pct",
        ]
        required = repkeys + ci_cols
        if not set(required).issubset(rep):
            raise SystemExit(
                f"Invalid Step 12b CI file: missing {set(required) - set(rep)}"
            )
        if rep.duplicated(repkeys).any():
            raise SystemExit("Duplicate Step 12b replicate CI keys")
        # Replicate inference applies only to the primary uncapped, pregnancy-retained estimand.
        primary_mask = endpoint.age_rule.eq("uncapped") & endpoint.pregnancy.eq(
            "retained"
        )
        primary = (
            endpoint.loc[primary_mask]
            .drop(columns=ci_cols)
            .merge(rep[required], on=repkeys, how="left", validate="one_to_one")
        )
        primary["paired_ci_status"] = np.where(
            primary.removed_ci_lower_pp.notna(), "paired_replicate_JKn", "not_estimated"
        )
        endpoint = pd.concat([endpoint.loc[~primary_mask], primary], ignore_index=True)
        # A ratio must remain suppressed whenever the raw trend CI spans zero.
        suppressed = endpoint.share_status.eq("suppressed_raw_change_CI_includes_zero")
        endpoint.loc[
            suppressed,
            [
                "share_removed_pct",
                "share_removed_ci_lower_pct",
                "share_removed_ci_upper_pct",
            ],
        ] = np.nan

    OUT.mkdir(parents=True, exist_ok=True)
    endpoint.to_csv(OUT / "adjusted_endpoint_impact.csv", index=False)
    primary = endpoint[
        endpoint.age_rule.eq("uncapped") & endpoint.pregnancy.eq("retained")
    ]
    primary.to_csv(OUT / "primary_endpoint_impact.csv", index=False)

    notes = [
        "PRIMARY ESTIMAND: Lee et al. Figure 2, six alcohol x MetS groups; period-specific",
        "joint survey logistic regression, age45 + sex + smoking, full-period predictive margins.",
        "Endpoint change: 2015-2018 minus 1999-2002, percentage points.",
        "Share removed is reported only when the uncorrected endpoint-change 95% CI excludes zero.",
        "A share above 100% is not mathematically impossible: it indicates a reversal of the",
        "estimated trend under the sensitivity scenario. Such values are NOT capped at 100%.",
        "Paired CIs are available only if Step 12b produced adjusted_paired_replicate_ci.csv.",
        "SECONDARY ESTIMAND (not yet implemented here): whole-population adults 20+,",
        "age-standardized FIB-4 prevalence. Step 11b unadjusted results are NOT that estimand.",
        "Platelet adjustments are hypothetical, not CDC-calibrated laboratory corrections.",
        "2017-2018 AST/ALT backward conversion follows CDC BIOPRO_J equations.",
        "2007-2008 vs 2009-2010 breakpoint remains the unadjusted Step 11b analysis.",
        "No duplicated Step 11 margin or breakpoint data are written by Step 12.",
    ]
    (OUT / "12_methods_and_limitations.txt").write_text("\n".join(notes) + "\n")
    print(
        f"PASS: Step 9 identity; wrote {len(primary)} primary scenario/group comparisons."
    )
    print("Suppressed unstable shares:", int(primary.share_removed_pct.isna().sum()))
    print(
        "Paired replicate CIs present:", int(primary.removed_ci_lower_pp.notna().sum())
    )
    print("Output:", OUT)


if __name__ == "__main__":
    main()
