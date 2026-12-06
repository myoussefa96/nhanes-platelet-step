# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas>=2.2", "numpy>=1.26"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""Step 11a: MEC cohort, all Step 8 platelet scenarios, two chemistry scales.
Run: uv run scripts/11a_prepare_fib4_scenarios.py
Long output: one eligible person x platelet scenario x enzyme scale x age rule.
"""

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
R09 = ROOT / "results/09_reproduce_fib4"
R08 = ROOT / "results/08_correction_factors"
OUT = ROOT / "results/11_fib4_sensitivity"


def read(name):
    p = R08 / name
    if not p.exists():
        raise SystemExit(f"Missing Step 8 file: {p}")
    return pd.read_csv(p)


def main():
    inp = R09 / "participants_analysis_population_mec.csv"
    if not inp.exists():
        inp = R09 / "participants_analysis_population.csv"
    if not inp.exists():
        raise SystemExit("Missing Step 09 participant population; run 09c")
    d = pd.read_csv(inp, low_memory=False)
    needed = [
        "SEQN",
        "year",
        "eligible",
        "RIDAGEYR",
        "ast",
        "alt",
        "platelets",
        "high",
        "weight",
        "stratum",
        "psu",
        "period",
        "alcohol",
        "mets",
        "age45",
        "sex",
        "smoking",
    ]
    absent = set(needed) - set(d.columns)
    if absent:
        raise SystemExit(f"Missing Step 09 columns: {sorted(absent)}")
    d = d.loc[d.eligible.eq(1)].copy().reset_index(drop=True)
    if d.empty:
        raise SystemExit("No eligible participants")
    if d.duplicated(["year", "SEQN"]).any():
        raise SystemExit("Duplicate participant IDs")
    for c in ["RIDAGEYR", "ast", "alt", "platelets", "high", "weight"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    if d[needed].isna().any().any():
        raise SystemExit("Eligible records contain missing required values")
    if not (d[["ast", "alt", "platelets", "weight"]] > 0).all().all():
        raise SystemExit("Nonpositive required values")
    age = d.RIDAGEYR.to_numpy(float)
    ast = d.ast.to_numpy(float)
    alt = d.alt.to_numpy(float)
    plate = d.platelets.to_numpy(float)
    raw = age * ast / (plate * np.sqrt(alt))
    high = (raw > 2.67).astype(int)
    if not np.array_equal(high, d.high.to_numpy(int)):
        bad = int((high != d.high.to_numpy(int)).sum())
        raise SystemExit(
            f"FAIL: raw/measured FIB-4 differs from Step 09 high for {bad} eligible participants"
        )
    if "fib4" in d and not np.allclose(
        raw, pd.to_numeric(d.fib4).to_numpy(float), rtol=1e-10, atol=1e-10
    ):
        raise SystemExit("FAIL: raw/measured FIB-4 numeric values differ from Step 09")
    preg = np.zeros(len(d), dtype=bool)
    for c in ["RIDEXPRG", "RIDPREG"]:
        if c in d:
            preg |= pd.to_numeric(d[c], errors="coerce").eq(1).to_numpy()
    d["pregnant_flag"] = preg.astype(int)
    year = d.year.to_numpy(int)
    post = year >= 2009
    bridge = year == 2017
    sc = read("sensitivity_scenarios.csv")
    ages = read("age_specific_factors.csv")
    pct = read("percentile_factors.csv")
    cyc = read("cycle_specific_factors.csv")
    if sc.scenario.duplicated().any():
        raise SystemExit("Duplicate scalar scenario names")
    factors = {}
    for row in sc.itertuples():
        m = float(row.platelet_multiplier)
        if not np.isfinite(m) or m <= 0:
            raise SystemExit(f"Invalid multiplier {row.scenario}")
        factors[row.scenario] = np.where(post, m, 1.0)
    # Age-specific correction by the age-band labels from Step 8.
    a = np.ones(len(d))
    matched = np.zeros(len(d), dtype=bool)
    for row in ages.itertuples():
        mask = (age >= float(row.age_min)) & (age <= float(row.age_max))
        if (matched & mask).any():
            raise SystemExit("Overlapping age bands")
        a[mask] = float(row.platelet_multiplier)
        matched |= mask
    if not matched.all():
        raise SystemExit("Age-specific factors do not cover all ages")
    factors["adult_age_specific"] = np.where(post, a, 1.0)
    # Step 8 percentile rule: interpolate target platelet anchors, NOT multipliers.
    q = pct.loc[pct.age_group.eq("age20plus")].sort_values("observed_platelet_anchor")
    if len(q) < 2:
        raise SystemExit("Missing adult percentile anchors")
    xp = q.observed_platelet_anchor.to_numpy(float)
    fp = q.target_platelet_anchor.to_numpy(float)
    if not (np.diff(xp) > 0).all() or not (np.diff(fp) > 0).all():
        raise SystemExit("Non-monotone percentile anchors")
    mapped = np.interp(plate, xp, fp)
    mapped = np.where(plate < xp[0], plate * fp[0] / xp[0], mapped)
    mapped = np.where(plate > xp[-1], plate * fp[-1] / xp[-1], mapped)
    factors["percentile_age20plus"] = np.where(post, mapped / plate, 1.0)
    cy = cyc.set_index("year").platelet_multiplier
    if not set(year).issubset(set(cy.index)):
        raise SystemExit("Missing cycle-specific factors")
    factors["child_cycle_specific"] = np.array(
        [float(cy.loc[y]) if y >= 2009 else 1.0 for y in year]
    )
    if "none" not in factors or not np.array_equal(factors["none"], np.ones(len(d))):
        raise SystemExit("Step 8 none scenario is not identity")
    ast_bridge = np.where(bridge, 1.018 * ast + 3.762, ast)
    alt_bridge = np.where(bridge, 1.013 * alt + 2.688, alt)
    cols = [
        "SEQN",
        "year",
        "period",
        "alcohol",
        "mets",
        "age45",
        "sex",
        "smoking",
        "weight",
        "stratum",
        "psu",
        "pregnant_flag",
    ]
    base = d[cols].copy()
    OUT.mkdir(parents=True, exist_ok=True)
    dest = OUT / "participants_scenarios_mec.csv"
    manifest = []
    first = True
    for name, mult in factors.items():
        if not np.isfinite(mult).all() or not (mult > 0).all():
            raise SystemExit(f"Invalid factors: {name}")
        for chem, aa, al in [
            ("measured", ast, alt),
            ("bridged", ast_bridge, alt_bridge),
        ]:
            for age_rule, ag in [("uncapped", age), ("cap80", np.minimum(age, 80))]:
                out = base.copy()
                out["platelet_scenario"] = name
                out["chemistry"] = chem
                out["age_rule"] = age_rule
                out["high"] = (ag * aa / (plate * mult * np.sqrt(al)) > 2.67).astype(
                    "int8"
                )
                if (
                    name == "none"
                    and chem == "measured"
                    and age_rule == "uncapped"
                    and not np.array_equal(out.high.to_numpy(), high)
                ):
                    raise SystemExit("FAIL: identity scenario differs from Step 09")
                out.to_csv(dest, mode="w" if first else "a", header=first, index=False)
                first = False
                manifest.append(
                    dict(
                        platelet_scenario=name,
                        chemistry=chem,
                        age_rule=age_rule,
                        n=len(out),
                        n_pregnant=int(preg.sum()),
                        input=str(inp),
                        platelet_correction="hypothetical; not CDC calibrated",
                        chemistry_conversion="CDC BIOPRO_J backward equations for 2017 only"
                        if chem == "bridged"
                        else "none",
                    )
                )
    pd.DataFrame(manifest).to_csv(OUT / "scenario_manifest_mec.csv", index=False)
    print(
        f"Wrote {dest}: {len(d)} eligible people, {len(factors)} platelet scenarios, 2 chemistry scales, 2 age rules"
    )
    print(
        f"Identity check against Step 09: PASS; pregnant eligible: {preg.sum()} (retained; sensitivity flag available)"
    )


if __name__ == "__main__":
    main()
