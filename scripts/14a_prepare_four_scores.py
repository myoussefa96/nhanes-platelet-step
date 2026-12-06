# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas>=2.2", "numpy>=1.26"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""Step 14a. Add albumin, BMI, diabetes, GGT and reference cholesterol to Step 13 adults.
Run: uv run scripts/14a_prepare_four_scores.py
Reads existing local NHANES XPTs. Never silently substitutes BIOPRO cholesterol for TCHOL.
"""

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "nhanes_data/raw"
OUT = ROOT / "results/14_four_scores"
OUT.mkdir(parents=True, exist_ok=True)
SRC = ROOT / "results/09_reproduce_fib4/participants_analysis_population_mec.csv"
if not SRC.exists():
    SRC = ROOT / "results/09_reproduce_fib4/participants_analysis_population.csv"
YEARS = range(1999, 2018, 2)
SUFFIX = {
    1999: "",
    2001: "_B",
    2003: "_C",
    2005: "_D",
    2007: "_E",
    2009: "_F",
    2011: "_G",
    2013: "_H",
    2015: "_I",
    2017: "_J",
}
# Exact historical cholesterol map: L13_2_B is a second-exam subsample,
# never an interchangeable source for the MEC reference cholesterol.
CHOLESTEROL_FILES = {
    1999: "LAB13.xpt",
    2001: "L13_B.xpt",
    2003: "L13_C.xpt",
    2005: "TCHOL_D.xpt",
    2007: "TCHOL_E.xpt",
    2009: "TCHOL_F.xpt",
    2011: "TCHOL_G.xpt",
    2013: "TCHOL_H.xpt",
    2015: "TCHOL_I.xpt",
    2017: "TCHOL_J.xpt",
}
# Other component names are checked against the required variable, not assumed.
# Never match a generic L13 prefix (which includes second-exam files).
FIELDS = {
    "albumin": ["LBXSAL"],
    "ggt": ["LBXSGTSI", "LBXSGT"],
    "bmi": ["BMXBMI"],
    "cholesterol": ["LBXTC"],
    "diabetes": ["DIQ010"],
}


def find_file(year, field):
    folder = RAW / str(year)
    if not folder.exists():
        raise SystemExit(
            f"Missing raw directory {folder}; download NHANES XPT files first"
        )
    names = {
        "albumin": ["BIOPRO", "LAB18", "L40", "L43"],
        "ggt": ["BIOPRO", "LAB18", "L40", "L43"],
        "bmi": ["BMX"],
        "diabetes": ["DIQ"],
    }
    matches = []
    if field == "cholesterol":
        expected = CHOLESTEROL_FILES[year]
        candidates = [
            q
            for q in folder.iterdir()
            if q.is_file() and q.name.upper() == expected.upper()
        ]
        if len(candidates) != 1:
            raise SystemExit(
                f"{year} cholesterol: missing exact {expected} in {folder}; "
                "do not use L13_2_B or BIOPRO cholesterol"
            )
    else:
        candidates = [
            q
            for q in folder.iterdir()
            if q.is_file()
            and q.suffix.lower() == ".xpt"
            and any(q.stem.upper().startswith(n) for n in names[field])
        ]
    for path in candidates:
        try:
            frame = pd.read_sas(path, format="xport")
            frame.columns = frame.columns.str.upper()
        except Exception as exc:
            raise SystemExit(f"Cannot read {path}: {exc}")
        col = next((v for v in FIELDS[field] if v in frame.columns), None)
        if col:
            matches.append((path, frame[["SEQN", col]].rename(columns={col: field})))
    if len(matches) != 1:
        raise SystemExit(
            f"{year} {field}: expected one matching XPT, found {[str(m[0]) for m in matches]}. "
            "Download the relevant CDC files or inspect historical variable naming."
        )
    path, frame = matches[0]
    if frame.SEQN.duplicated().any():
        raise SystemExit(f"Duplicate SEQN in {path}")
    return path.name, frame


def main():
    if not SRC.exists():
        raise SystemExit(f"Missing Step 13 source {SRC}")
    base = pd.read_csv(SRC, low_memory=False)
    required = [
        "SEQN",
        "RIDAGEYR",
        "year",
        "period",
        "ast",
        "alt",
        "platelets",
        "weight",
        "stratum",
        "psu",
    ]
    if set(required) - set(base):
        raise SystemExit(f"Missing Step 13 columns: {set(required) - set(base)}")
    base = base.loc[
        (base.RIDAGEYR >= 20)
        & base.ast.ge(0)
        & base.alt.gt(0)
        & base.platelets.gt(0)
        & base.weight.gt(0)
        & base.stratum.notna()
        & base.psu.notna()
    ].copy()
    if "RIDSTATR" in base:
        base = base[base.RIDSTATR.eq(2)].copy()
    if base.SEQN.duplicated().any():
        raise SystemExit("Duplicate base SEQN")
    manifest = []
    blocks = []
    for year in YEARS:
        z = base.loc[base.year.eq(year)].copy()
        if z.empty:
            raise SystemExit(f"No Step 13 participants in {year}")
        for field in FIELDS:
            filename, frame = find_file(year, field)
            manifest.append(
                dict(
                    year=year,
                    field=field,
                    file=filename,
                    n_available=frame[field].notna().sum(),
                )
            )
            z = z.merge(frame, on="SEQN", how="left", validate="one_to_one")
        blocks.append(z)
    d = pd.concat(blocks, ignore_index=True)
    # SAS transport missing-value placeholders sometimes decode as tiny numbers.
    # Match the prior pipeline's convention before completeness and score calculations.
    numeric_measurements = ["albumin", "ggt", "bmi", "cholesterol", "diabetes"]
    for col in numeric_measurements:
        v = pd.to_numeric(d[col], errors="coerce")
        d[col] = v.mask(v.abs() < 1e-70, 0)
    # Forns contains log(GGT), so zero/nonpositive GGT cannot yield a valid score.
    d["ggt"] = d["ggt"].where(d["ggt"] > 0, np.nan)
    # Original NFS uses IFG/diabetes; fasting glucose cannot be applied to all MEC adults
    # without changing the domain/weights. Use self-reported diagnosed diabetes as a
    # deliberately labeled proxy; do not pretend this reproduces the original NFS term.
    d["diabetes_proxy"] = np.where(
        d.diabetes.isin([1, 3]), 1, np.where(d.diabetes.eq(2), 0, np.nan)
    )
    # Borderline (DIQ010=3) treated as proxy-positive; 7/9/missing remain missing.
    d["age_band"] = pd.cut(
        d.RIDAGEYR,
        [20, 40, 60, 80, np.inf],
        right=False,
        labels=["20-39", "40-59", "60-79", "80+"],
    )
    d.to_csv(OUT / "adult_score_inputs.csv", index=False)
    pd.DataFrame(manifest).to_csv(OUT / "source_manifest.csv", index=False)
    summary = []
    for score, fields in {
        "FIB4": ["ast", "alt", "platelets"],
        "APRI": ["ast", "platelets"],
        "NFS_diabetes_proxy": [
            "ast",
            "alt",
            "platelets",
            "albumin",
            "bmi",
            "diabetes_proxy",
        ],
        "Forns": ["platelets", "ggt", "cholesterol"],
    }.items():
        for p, g in d.groupby("period", observed=True):
            valid = g[fields].notna().all(axis=1)
            summary.append(
                dict(
                    score=score,
                    period=p,
                    n_base=len(g),
                    n_complete=int(valid.sum()),
                    complete_pct=100 * valid.mean(),
                )
            )
    pd.DataFrame(summary).to_csv(OUT / "score_completeness.csv", index=False)
    print("Wrote", OUT / "adult_score_inputs.csv", "rows", len(d))
    print(
        "IMPORTANT: NFS uses a diagnosed-diabetes proxy, not the original IFG/diabetes term."
    )
    print("Inspect score_completeness.csv before running Step 14b.")


if __name__ == "__main__":
    main()
