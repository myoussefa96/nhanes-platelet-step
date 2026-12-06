# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas>=2.2", "numpy>=1.26"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""Independent Step 13 comparison to course-project benchmark; never forces agreement.
Run: uv run scripts/13_validate_course_project.py
"""

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "13_whole_population"
TARGET_RAW, TARGET_CORRECTED = 1.20, 0.19


def main():
    f = OUT / "age_standardized_endpoint_impact.csv"
    if not f.exists():
        raise SystemExit(
            "Missing Step 13 endpoint file; run 13_whole_population_age_standardized.R"
        )
    d = pd.read_csv(f)
    required = {
        "platelet_scenario",
        "chemistry",
        "raw_change_pp",
        "corrected_change_pp",
        "removed_pp",
        "share_removed_pct",
        "removed_ci_lower_pp",
        "removed_ci_upper_pp",
    }
    if not required.issubset(d):
        raise SystemExit(f"Missing columns: {sorted(required - set(d))}")
    if d.duplicated(["platelet_scenario", "chemistry"]).any():
        raise SystemExit("Duplicate scenario and chemistry rows")
    rows = []
    for _, r in d[
        d.chemistry.eq("measured") & ~d.platelet_scenario.eq("none")
    ].iterrows():
        rows.append(
            dict(
                platelet_scenario=r.platelet_scenario,
                age_standard=r.age_standard,
                raw_change_pp=r.raw_change_pp,
                corrected_change_pp=r.corrected_change_pp,
                removed_pp=r.removed_pp,
                share_removed_pct=r.share_removed_pct,
                raw_target_pp=TARGET_RAW,
                corrected_target_pp=TARGET_CORRECTED,
                raw_difference_pp=r.raw_change_pp - TARGET_RAW,
                corrected_difference_pp=r.corrected_change_pp - TARGET_CORRECTED,
                close_to_benchmark_0_05pp=(
                    abs(r.raw_change_pp - TARGET_RAW) <= 0.05
                    and abs(r.corrected_change_pp - TARGET_CORRECTED) <= 0.05
                ),
            )
        )
    result = pd.DataFrame(rows)
    if result.empty:
        raise SystemExit("No measured-chemistry platelet correction scenarios")
    OUT.mkdir(parents=True, exist_ok=True)
    result.to_csv(OUT / "course_project_benchmark_comparison.csv", index=False)
    print(
        "Step 13 measured-chemistry comparison to independent course-project benchmark:"
    )
    print(
        result[
            [
                "platelet_scenario",
                "raw_change_pp",
                "corrected_change_pp",
                "share_removed_pct",
                "raw_difference_pp",
                "corrected_difference_pp",
                "close_to_benchmark_0_05pp",
            ]
        ].to_string(index=False)
    )
    print("\nBenchmark is +1.20 to +0.19 pp (84.2%); agreement is NOT a pass/fail")
    print(
        "Differences may reflect cohort, fixed age reference, correction scenario, or survey design."
    )
    print("Output:", OUT / "course_project_benchmark_comparison.csv")


if __name__ == "__main__":
    main()
