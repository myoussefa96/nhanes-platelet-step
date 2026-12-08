"""Build the supplement (supplement.md) from supplement_src.md by filling {{TABLE}} placeholders with
tables read from the result files in results/. No estimation: values are copied and formatted. SHA-256
checksums are computed from the raw data files and compared with the hashes recorded at download
(results/09_reproduce_fib4/download_manifest.csv) and by an independent download (paper/inputs/).
Usage: uv run paper/build_supplement.py [output_dir]     (default: paper/build)"""
# /// script
# requires-python = ">=3.11"
# dependencies = []
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
import csv, hashlib, re, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper"
OUTDIR = Path(sys.argv[1]) if len(sys.argv) > 1 else PAPER / "build"
OUTDIR.mkdir(parents=True, exist_ok=True)
RAW = ROOT / "nhanes_data/raw"
PDIR = RAW / "2017P"                       # 2017-March 2020 prepandemic files
U = ROOT / "results"
INDEPENDENT_SHA = PAPER / "inputs/independent_download_sha256.txt"   # hashes from a separate download
PREPANDEMIC_SHA = PAPER / "inputs/prepandemic_download_sha256.txt"   # hashes recorded at download
PUBLISHED_GOP = ROOT / "literature/gopalkrishnan_published.csv"      # n, cases, % copied from Gopalkrishnan et al.
rd = lambda p: list(csv.DictReader(open(p, newline="")))
m = lambda x: x.replace("-", "−") if isinstance(x, str) else x
def f(x, d=2):
    if x in ("", "NA", None): return "n/a"
    return m(f"{float(x):.{d}f}")
def ci(e, lo, hi, d=2): return f"{f(e,d)} ({f(lo,d)} to {f(hi,d)})"
def table(header, rows, widths=None):
    widths = widths or [1] * len(header)
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("-" * (3 * w) for w in widths) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)
T = {}

# ---------------- Table S1 ----------------
CORE = {"DEMO": "Demographic variables and sample weights", "LAB25": "Complete blood count with 5-part differential",
        "L25": "Complete blood count with 5-part differential", "CBC": "Complete blood count with 5-part differential",
        "LAB18": "Standard biochemistry profile", "L40": "Standard biochemistry profile", "BIOPRO": "Standard biochemistry profile"}
titles, recorded = {}, {}
for r in rd(U / "09_reproduce_fib4/download_manifest.csv"):
    t = re.split(r"\s+" + re.escape(r["file"]) + r"\s+Doc", r["title"])[0].strip()
    titles[r["file"]] = t; recorded[(r["year"], r["file"])] = r["sha256"]
repo = {}
for line in open(INDEPENDENT_SHA):
    h, p = line.split(); repo[p.lstrip("./")] = h
p_sums = dict(reversed(l.split()) for l in open(PREPANDEMIC_SHA))
CYC = {y: f"{y}–{y+1}" for y in range(1999, 2018, 2)}
rows, n_ok, n_chk, mism = [], 0, 0, []
for y in range(1999, 2018, 2):
    for p in sorted((RAW / str(y)).glob("*.xpt"), key=lambda q: (q.stem.split("_")[0] not in CORE, q.stem)):
        h = hashlib.sha256(p.read_bytes()).hexdigest(); stem = p.stem; base = re.sub(r"_[A-J]$", "", stem)
        base = re.sub(r"^(L25|L40)$", r"\1", base)
        content = CORE.get(base) or titles.get(stem, "[not available]")
        checks = []
        if (str(y), stem) in recorded: checks.append(recorded[(str(y), stem)] == h)
        if f"older/{y}/{p.name}" in repo: checks.append(repo[f"older/{y}/{p.name}"] == h)
        if checks:
            n_chk += 1; n_ok += all(checks)
            if not all(checks): mism.append(f"{y}/{p.name}")
        agree = ("yes" if all(checks) else "**no**") if checks else "not recorded"
        note = " (2007–2008 surplus file, copy)" if stem == "SSHCV_E" and y != 2007 else ""
        rows.append([CYC[y], f"`{p.name}`", content + note, f"`{h}`", agree])
for name in sorted(x for x in p_sums if x.endswith(".xpt")):
    h = hashlib.sha256((PDIR / name).read_bytes()).hexdigest(); ok = p_sums[name] == h
    if f"P/{name}" in repo: ok = ok and repo[f"P/{name}"] == h
    n_chk += 1; n_ok += ok
    lab = {"P_DEMO": "Demographic variables and sample weights", "P_CBC": "Complete blood count with 5-part differential",
           "P_BIOPRO": "Standard biochemistry profile", "P_BMX": "Body measures", "P_BPQ": "Blood pressure and cholesterol", "P_BPXO": "Blood pressure, oscillometric measurement", "P_ALQ": "Alcohol use", "P_HEPBD": "Hepatitis B: core antibody, surface antigen; hepatitis D antibody",
           "P_HEPC": "Hepatitis C: RNA, confirmed antibody, genotype"}[name[:-4]]
    rows.append(["2017–March 2020", f"`{name}`", lab, f"`{h}`", "yes" if ok else "**no**"])
T["S1"] = table(["Cycle", "File", "Content (NHANES title)", "SHA-256", "Matches record"], rows, [2, 3, 8, 11, 2])
T["S1_N"] = str(len(rows)); T["S1_CHK"] = f"{n_ok} of {n_chk}"; T["S1_MISM"] = ", ".join(mism) or "none"

# ---------------- Table S3 ----------------
p11 = []  # Step 19: ten CBC indices at all nine boundaries, adults (S3A) and children (S3B)
for fname, grp in (("P11_CBC_all_boundaries_Table_S3A_adults.csv", "age20plus"), ("P11_CBC_all_boundaries_Table_S3B_children.csv", "age6to19")):
    for r in rd(U / "19_platelet_extras" / fname):
        p11.append({"index": {"Hemoglobin": "Hemoglobin", "Hematocrit": "Hematocrit"}.get(r["marker"], r["marker"]), "variable": r["variable"],
                    "age_group": grp, "boundary": f"{r['earlier_year']}->{r['later_year']}", "pct_change": r["change_pct"],
                    "ci_lower": r["lower_pct"], "ci_upper": r["upper_pct"], "df": str(int(float(r["design_df"])))})
BND = ["1999->2001", "2001->2003", "2003->2005", "2005->2007", "2007->2009", "2009->2011", "2011->2013", "2013->2015", "2015->2017"]
BLAB = [f"{b[:4]}→{b[6:]}" for b in BND]  # cycle start years
IDX = ["Platelets", "MPV", "WBC", "RBC", "Hemoglobin", "Hematocrit", "MCV", "MCH", "MCHC", "RDW"]
VAR = {r["index"]: r["variable"] for r in p11}
for grp, key in (("age20plus", "S3A"), ("age6to19", "S3B")):
    d = {(r["index"], r["boundary"]): r for r in p11 if r["age_group"] == grp}
    rows = []
    for i in IDX:
        cells = []
        for b in BND:
            r = d[(i, b)]; c = f"{f(r['pct_change'],1)} ({f(r['ci_lower'],1)}, {f(r['ci_upper'],1)})"
            cells.append(f"**{c}**" if b == "2007->2009" else c)
        rows.append([f"{i} (`{VAR[i]}`)"] + cells)
    T[key] = table(["Index"] + BLAB, rows, [4] + [3] * 9)
T["S3_DF"] = m(f"{min(int(r['df']) for r in p11)}–{max(int(r['df']) for r in p11)}")

# ---------------- Table S4 ----------------
# Counts from Step 23 (results/23_population_flow/s4_period_counts_long.csv); step labels and reasons below.
S4TXT = {
 "all_adults": [("All NHANES participants (interviewed)", ""), ("MEC-examined", "Interview only (RIDSTATR = 1), no examination"),
   ("Positive MEC weight and design identifiers", "Zero/missing MEC weight or missing SDMVSTRA/SDMVPSU"), ("Age >= 20 years", "Age < 20 years"),
   ("AST available", "Missing AST"), ("ALT available (>0)", "Missing ALT"), ("Platelet count available (>0) = analytic sample", "Missing platelet count")],
 "lee": [("All NHANES participants (interviewed)", ""), ("MEC-examined", "Interview only (RIDSTATR = 1), no examination"),
   ("Positive MEC weight and design identifiers", "Zero/missing MEC weight or missing SDMVSTRA/SDMVPSU"), ("Age >= 20 years and sex recorded", "Age < 20 years"),
   ("Not hepatitis-positive", "HBsAg positive or current HCV infection (unknown status retained)"),
   ("Alcohol group classifiable", "Alcohol intake not classifiable (missing ALQ answers)"),
   ("All five metabolic syndrome components measured", "Any metabolic syndrome component missing"), ("Smoking status (unknown counted as non-smoker)", "None excluded"),
   ("AST, ALT, platelets valid = analytic sample", "Missing AST, ALT or platelet count")],
 "gopalkrishnan": [("All NHANES participants (interviewed)", ""), ("MEC-examined", "Interview only (RIDSTATR = 1), no examination"),
   ("Positive era-scaled MEC weight and design identifiers", "Zero/missing MEC weight or missing SDMVSTRA/SDMVPSU"), ("Age >= 20 years and sex recorded", "Age < 20 years"),
   ("Not hepatitis-positive", "HBsAg positive or HCV RNA positive (unknown status retained)"), ("Alcohol group classifiable", "Alcohol intake not classifiable"),
   ("Metabolic syndrome classifiable (inferred rule)", "Waist circumference or blood pressure missing"),
   ("AST, ALT, platelets valid = analytic sample", "Missing AST, ALT or platelet count")]}
s4 = rd(U / "23_population_flow/s4_period_counts_long.csv")
def s4_table(cohort):
    z = [r for r in s4 if r["cohort"] == cohort]
    groups = list(dict.fromkeys(r["period"] for r in z)); orders = sorted({int(r["stage_order"]) for r in z})
    if len(orders) != len(S4TXT[cohort]): raise SystemExit(f"S4 {cohort}: {len(orders)} steps in Step 23, {len(S4TXT[cohort])} labels")
    n = {(int(r["stage_order"]), r["period"]): int(r["n"]) for r in z}
    ls = ["| Step | Reason for exclusion at this step | " + " | ".join(groups) + " | Total |", "|" + "---|" * (len(groups) + 3)]
    for k, (lab, why) in zip(orders, S4TXT[cohort]):
        cells = [n[(k, g)] for g in groups] + [sum(n[(k, g)] for g in groups)]
        if k == orders[0]: txt = [f"{c:,}" for c in cells]
        else:
            pr = [n[(k - 1, g)] for g in groups] + [sum(n[(k - 1, g)] for g in groups)]
            txt = [f"{c:,} (-{p - c:,})" for c, p in zip(cells, pr)]
        ls.append(f"| {lab} | {why} | " + " | ".join(txt) + " |")
    ls[1] = "|" + "-" * 15 + "|" + "-" * 15 + "|" + "|".join("-" * 9 for _ in groups) + "|" + "-" * 9 + "|"
    out = "\n".join(ls).replace(">=", "≥").replace("(-", "(−")
    return re.sub(r"(\d{4})-(\d{4})", r"\1–\2", out)
T["S4_P1"] = s4_table("all_adults"); T["S4_P2"] = s4_table("lee"); T["S4_P3B"] = s4_table("gopalkrishnan")
fl = [r for r in rd(U / "17_gopalkrishnan_main/flow.csv") if r["variant"] == "exclude_positive_only" and r["alcohol_group"] == "all"]
ERA = ["1999-2004", "2005-2012", "2013-2020"]
inter = {}
P1_PART = U / "17_gopalkrishnan_main/participants.csv"
for r in rd(P1_PART): inter[r["period"]] = inter.get(r["period"], 0) + 1
stages = []
for r in fl:
    if r["stage"] not in stages: stages.append(r["stage"])
vals = {(r["stage"], r["period"]): int(r["n_remaining"]) for r in fl}
REASON = {"MEC examined, positive pooled weight and design identifiers": "Interview only, or no positive MEC weight / design identifiers",
          "age >=20 and known sex": "Age < 20 years", "hepatitis: exclude_positive_only": "HBsAg positive or HCV RNA positive (unknown status retained)",
          "alcohol group known": "Alcohol intake not classifiable",
          "metabolic syndrome classifiable": "Waist circumference or blood pressure missing", "FIB-4 complete": "Missing AST, ALT or platelet count"}
LABEL = {"MEC examined, positive pooled weight and design identifiers": "MEC-examined with positive pooled weight and design identifiers",
         "age >=20 and known sex": "Age ≥ 20 years and sex recorded", "hepatitis: exclude_positive_only": "Not hepatitis-positive",
         "alcohol group known": "Alcohol group classifiable",
         "metabolic syndrome classifiable": "Metabolic syndrome classifiable (inferred rule)", "FIB-4 complete": "AST, ALT, platelets valid = analytic sample"}
rows = [["All participants in the files (interviewed)", ""] + [f"{inter[e]:,}" for e in ERA] + [f"{sum(inter.values()):,}"]]
prev = {e: inter[e] for e in ERA}
for s in stages:
    cells = []
    for e in ERA:
        v = vals[(s, e)]; cells.append(f"{v:,} (−{prev[e]-v:,})"); prev[e] = v
    tot = sum(vals[(s, e)] for e in ERA)
    rows.append([LABEL[s], REASON[s]] + cells + [f"{tot:,}"])
T["S4_P3"] = table(["Step", "Reason for exclusion at this step", "1999–2004", "2005–2012", "2013–March 2020", "Total"], rows, [5, 6, 3, 3, 3, 3])
grp = {(r["alcohol_group"], r["period"]): int(r["n_remaining"]) for r in rd(U / "17_gopalkrishnan_main/flow.csv")
       if r["variant"] == "exclude_positive_only" and r["stage"] == "FIB-4 complete"}
T["S4_P3_GROUPS"] = (f"increased alcohol use {sum(grp[('increased', e)] for e in ERA):,}, other adults {sum(grp[('not_increased', e)] for e in ERA):,}")

pubn = {}
for r in rd(PUBLISHED_GOP):
    if r["variant"] == "exclude_positive_only" and r["age_domain"] == "all_adults":
        pubn[r["alcohol_group"]] = pubn.get(r["alcohol_group"], 0) + int(r["published_n"])
T["S4_P3_PUB"] = f"{pubn['increased']:,} and {pubn['not_increased']:,}; total {sum(pubn.values()):,}"

# ---------------- Table S5 ----------------
rows = []
for r in rd(U / "19_platelet_extras/P7_age_band_geometric_contrasts.csv"):
    rows.append([r["age_band"], f"{int(r['n_2007']):,}", f"{int(r['n_2009']):,}", str(int(float(r["design_df"]))), ci(r["change_pct"], r["lower_pct"], r["upper_pct"], 1)])
T["S5A"] = table(["Age band, years", "n 2007–2008", "n 2009–2010", "Design df", "Change, % (95% CI)"], rows, [3, 2, 2, 2, 4])
HETB = {"adults_4_bands": "20-39,40-59,60-79,80+", "all_5_bands": "6-19,20-39,40-59,60-79,80+"}
het = rd(U / "19_platelet_extras/P7_age_band_equal_steps_Wald.csv")
T["S5A_HET"] = "; ".join(f"{HETB[h['bands']].replace('-', '–').replace(',', ', ')}: F({int(float(h['numerator_df']))}, {int(float(h['denominator_df']))}) = {float(h['F']):.2f}, p = {float(h['p']):.2f}" for h in het)
bs = rd(U / "15_cycle_boundaries/boundary_steps.csv")
rows = []
for i in range(9):
    e = [r for r in bs if int(r["earlier_year"]) == 1999 + 2 * i]
    g = lambda grp, mod: [r for r in e if r["age_group"] == grp and r["model"] == mod][0]
    lab = f"{e[0]['earlier_cycle']} → {e[0]['later_cycle']}".replace("-", "–")
    cells = [ci(g(a, mo)["pct_change"], g(a, mo)["ci_lower_pct"], g(a, mo)["ci_upper_pct"], 1) for a in ("age20plus", "age6to19") for mo in ("unadjusted", "age_sex")]
    if e[0]["earlier_year"] == "2007": cells = [f"**{c}**" for c in cells]
    rows.append([lab] + cells)
T["S5B"] = table(["Boundary", "Adults, unadjusted", "Adults, age/sex adjusted", "Children, unadjusted", "Children, age/sex adjusted"], rows, [4, 3, 3, 3, 3])
GA = {"adults": "age20plus", "children": "age6to19"}
pi = {GA[r["group"]]: {"mean_other8": r["reference_mean_pct"], "sd_other8": r["reference_sd_pct"], "PI_lower_pct": r["lower_prediction_pct"],
                       "PI_upper_pct": r["upper_prediction_pct"], "step_2009_pct": r["observed_2009_pct"], "p_two_sided_t7": r["p_value"]}
      for r in rd(U / "19_platelet_extras/P14_non2009_prediction_interval.csv")}
re_ = {(GA[r["group"]], {"adjusted": "adj", "crude": "crude"}[r["version"]], {"step_only": "step only", "step_plus_trend": "step + linear time"}[r["model"]]):
       {"step_pct": r["step_pct"], "ci_lower": r["step_pct_ci_lower"], "ci_upper": r["step_pct_ci_upper"],
        "tau_pct_approx": str(100 * float(r["tau_log"])), "step_over_tau": r["step_over_tau"]}
       for r in rd(U / "19_platelet_extras/P14b/P14b_REML_KH_eight_models.csv")}
rows = []
for a, lab in (("age20plus", "Adults ≥ 20"), ("age6to19", "Children 6–19")):
    p = pi[a]
    rows.append([lab, "Eight other adjacent boundaries: mean (SD), %", f"{f(p['mean_other8'],1)} ({f(p['sd_other8'],1)})"])
    _o = [float(r["pct_change"]) for r in rd(U / "15_cycle_boundaries/boundary_steps.csv") if r["age_group"] == a and r["model"] == "age_sex" and r["earlier_year"] != "2007"]
    rows.append([lab, "Eight other adjacent boundaries: range, %", f"{f(min(_o),1)} to {f(max(_o),1)}"])
    rows.append([lab, "2007–2008 → 2009–2010 change, %", f"{f(p['step_2009_pct'],1)}"])
    for cm, cml in (("adj", "age/sex-adjusted"), ("crude", "crude")):
        for mod in ("step only", "step + linear time"):
            r = re_[(a, cm, mod)]
            rows.append([lab, f"Random-effects model of {cml} cycle log-means, {mod}: step, % (95% CI, Knapp–Hartung); between-cycle SD τ, %; step/τ",
                         f"{ci(r['step_pct'], r['ci_lower'], r['ci_upper'], 1)}; τ = {f(r['tau_pct_approx'],1)}; {f(abs(float(r['step_over_tau'])),1)}"])
T["S5C"] = table(["Group", "Quantity", "Estimate"], rows, [2, 8, 5])
ps = rd(U / "15_cycle_boundaries/persistence.csv")
rows = [[("Adults ≥ 20" if r["age_group"] == "age20plus" else "Children 6–19"), f"{int(r['n_pre']):,}", f"{int(r['n_post']):,}",
         f(r["mean_pre"], 1), f(r["mean_post"], 1), ci(r["difference_platelets_1e9_L"], r["ci_lower_difference"], r["ci_upper_difference"], 1),
         ci(r["geometric_mean_pct_change"], r["geometric_ci_lower_pct"], r["geometric_ci_upper_pct"], 1)] for r in ps]
T["S5D"] = table(["Group", "n 1999–2008", "n 2009–2018", "Mean before", "Mean after", "Difference, ×10⁹/L (95% CI)", "Geometric-mean change, % (95% CI)"], rows, [3, 2, 2, 2, 2, 4, 4])

# ---------------- Table S6 ----------------
# Tables S6A/S6B from Step 18 (results/18_study_population_table1/{lee,gop}/table1_long.csv).
S18 = U / "18_study_population_table1"
RACE = [("Mexican American", "Mexican American"), ("Other Hispanic", "Other Hispanic"), ("Non-Hispanic White", "Non-Hispanic White"),
        ("Non-Hispanic Black", "Non-Hispanic Black"), ("Other race/multiracial", "Other race incl. multiracial")]
COMMON = [("n (unweighted)", "Participants, n (unweighted)", "n"), ("Weighted population (millions)", "Weighted population (millions)", "pop"),
          ("Age, years", "Age, years", "mean"), ("BMI, kg/m²", "BMI, kg/m2", "mean"),
          ("Platelets, ×10⁹/L (as measured)", "Platelets, 10^9/L", "lab"), ("AST, U/L (as measured)", "AST, U/L", "lab"),
          ("ALT, U/L (as measured)", "ALT, U/L", "lab"), ("Female", "Female, %", "pct"),
          ("Diabetes (self-reported diagnosis, DIQ010 = 1)", "Diagnosed diabetes, %", "pct"), ("FIB-4 > 2.67 (as measured)", "High FIB-4 (>2.67), %", "pct")]
RACEROWS = [(f"Race/ethnicity: {b}", f"Race/ethnicity: {a}, %", "pct") for a, b in RACE]
S6ROWS = {
    "lee": COMMON + [("Metabolic syndrome (NCEP ATP III)", "Metabolic syndrome (NCEP ATP III), %", "pct"), ("Current smoker", "Current smoker, %", "pct")]
           + RACEROWS + [(f"Alcohol use: {b}", f"Alcohol use: {a}, %", "pct") for a, b in (("none", "none"), ("nonheavy", "non-heavy"), ("heavy", "heavy"))]
           + [(f"Alcohol / MetS group: {b} / {ml}", f"Alcohol / MetS group: {a} / {ml}, %", "pct") for ml in ("no MetS", "MetS")
              for a, b in (("none", "none"), ("nonheavy", "non-heavy"), ("heavy", "heavy"))]
           + [("FIB-4, median", "FIB-4 (uncorrected)", "med")],
    "gop": COMMON + [("FIB-4 above age-specific cut-off (>2.67; >3.25 if age >65)", "FIB-4 above age-specific cut-off (>2.67; >3.25 if age >65), %", "pct"),
                     ("Increased drinking (≥30 g/d men, ≥20 g/d women)", "Increased drinking (>=30 g/d men, >=20 g/d women), %", "pct"),
                     ("Hepatitis B/C status unknown (retained)", "Hepatitis B/C status unknown (retained), %", "pct")]
           + RACEROWS + [("FIB-4, median", "FIB-4 (uncorrected)", "med")]}
def s6_table(cohort):
    long = rd(S18 / cohort / "table1_long.csv")
    periods = list(dict.fromkeys(r["period"] for r in long))
    if periods[-1] != "Overall": raise SystemExit(f"S6 {cohort}: unexpected periods {periods}")
    cell = {(r["characteristic"], r["period"]): r for r in long}
    def fmt(r, kind):
        e = float(r["estimate"])
        if kind == "n": return f"{int(e):,}"
        if kind == "pop": return f"{e:.1f}"
        if kind == "mean": return r["display"]
        if kind == "pct": return f"{e:.1f}"
        if kind == "lab": return f"{e:.0f} ({float(r['q25']):.0f}–{float(r['q75']):.0f})"
        if kind == "med": return f"{e:.2f} ({float(r['q25']):.2f}–{float(r['q75']):.2f})"
    rows = []
    for label, src, kind in S6ROWS[cohort]:
        if any((src, p) not in cell for p in periods): raise SystemExit(f"S6 {cohort}: missing Step 18 row {src}")
        rows.append([label] + [fmt(cell[(src, p)], kind) for p in periods])
    head = ["Characteristic"] + [p.replace("-", "–") for p in periods[:-1]] + ["Overall 1999–2018"]
    out = ["| " + " | ".join(head) + " |", "|" + "-" * 30 + "|" + "|".join("-" * 10 for _ in periods) + "|"]
    return "\n".join(out + ["| " + " | ".join(r) + " |" for r in rows])
T["S6A"] = s6_table("lee"); T["S6B"] = s6_table("gop")
rows = []
# Estimates: Step 17b (age >= 20) and Step 24 (age > 45); published n / cases / % copied from Gopalkrishnan et al.
est = {("all_adults", r["period"], r["alcohol_group"]): r for r in rd(U / "17_gopalkrishnan_main/main_prevalence_comparison.csv") if r["variant"] == "exclude_positive_only"}
est.update({("age_gt45", r["period"], r["alcohol_group"]): r for r in rd(U / "24_gopalkrishnan_age45/gopalkrishnan_age_gt45_logit_ci.csv") if r["variant"] == "exclude_positive_only"})
for r0 in rd(PUBLISHED_GOP):
    if r0["variant"] != "exclude_positive_only": continue
    r = dict(r0); r.update({k: est[(r0["age_domain"], r0["period"], r0["alcohol_group"])][k] for k in ("n", "cases", "prevalence_pct", "ci_low_pct", "ci_high_pct")})
    g = "Increased alcohol use" if r["alcohol_group"] == "increased" else "Other adults"
    age = "≥ 20" if r["age_domain"] == "all_adults" else "> 45"
    pub = f"{int(r['published_n']):,} / {r['published_cases']} / {r['published_pct']}" if r["published_n"] not in ("NA", "") else "not reported"
    rows.append([g, age, r["period"].replace("-", "–").replace("2013–2020", "2013–March 2020"), f"{int(r['n']):,}", r["cases"],
                 ci(r["prevalence_pct"], r["ci_low_pct"], r["ci_high_pct"], 2), pub])
T["S6C"] = table(["Group", "Age", "Era", "n", "Cases", "FIB-4 above cut-off, % (95% CI)", "Published n / cases / %"], rows, [4, 1, 3, 2, 2, 4, 4])

# ---------------- Supplementary methods ----------------
sc = {r["scenario"]: r for r in rd(U / "08_correction_factors/sensitivity_scenarios.csv")}
imp = {(r["platelet_scenario"], r["chemistry"]): r for r in rd(U / "13_whole_population/age_standardized_endpoint_impact.csv")}
full = float(sc["adult_fraction_100"]["assumed_artificial_decline_pct"])
DESC = [("none", "No rescaling"), ("adult_fraction_25", "25% of adult pre/post difference"), ("adult_fraction_50", "50% of adult pre/post difference"),
        ("adult_fraction_75", "75% of adult pre/post difference"), ("boundary_86", "**Boundary-based rescaling**: adult 2007–2008 → 2009–2010 boundary change"),
        ("adult_fraction_100", "100%: adult age/sex-adjusted pre/post difference"),
        ("adult_ci_lower_decline", "100% scenario, lower 95% limit of the decline"), ("adult_ci_upper_decline", "100% scenario, upper 95% limit of the decline"),
        ("child_full", "Children's (6–19) age/sex-adjusted pre/post difference"), ("child_cycle_specific", "Children's cycle mean vs pre-2009 mean, per cycle (Table S7b)"),
        ("adult_age_specific", "Adult age-band pre/post difference (Table S7c)"), ("percentile_age20plus", "Adult percentile matching (Table S7d)"),
        ("fixed_5pct", "Fixed 5% decline"), ("fixed_8pct", "Fixed 8% decline"), ("fixed_15pct", "Fixed 15% decline")]
rows = []
for s, d in DESC:
    mult = sc[s]["platelet_multiplier"] if s in sc else None
    share = f"{100*float(sc[s]['assumed_artificial_decline_pct'])/full:.0f}%" if s in sc else "varies"
    mtxt = m(f"×{float(mult):.5f}") if mult else "varies"
    a = imp[(s, "measured")]; b = imp[(s, "bridged")]
    rows.append([d, mtxt, share, ci(a["corrected_change_pp"], a["corrected_ci_lower_pp"], a["corrected_ci_upper_pp"]),
                 ci(a["removed_pp"], a["removed_ci_lower_pp"], a["removed_ci_upper_pp"]), ci(b["corrected_change_pp"], b["corrected_ci_lower_pp"], b["corrected_ci_upper_pp"])])
T["S7A"] = table(["Scenario", "Multiplier from 2009", "Share of pre/post difference", "Rescaled change, measured AST/ALT", "Attenuation, measured", "Rescaled change, converted 2017–18 AST/ALT"], rows, [9, 3, 2, 4, 4, 4])
T["S7A_RAW"] = ci(imp[("none", "measured")]["raw_change_pp"], imp[("none", "measured")]["raw_ci_lower_pp"], imp[("none", "measured")]["raw_ci_upper_pp"])
T["S7A_RAWB"] = ci(imp[("none", "bridged")]["raw_change_pp"], imp[("none", "bridged")]["raw_ci_lower_pp"], imp[("none", "bridged")]["raw_ci_upper_pp"])
rows = [[r["year"], f(r["child_cycle_mean"], 1), f(r["child_pre_mean"], 1), f(r["observed_ratio"], 3), f(r["platelet_multiplier"], 4)] for r in rd(U / "08_correction_factors/cycle_specific_factors.csv")]
T["S7B"] = table(["Cycle start", "Children's mean, ×10⁹/L", "Pre-2009 children's mean", "Ratio", "Multiplier applied to adults"], rows)
rows = [[r["age_band"], ci(r["change_pct"], r["ci_lower"], r["ci_upper"], 1), f(r["platelet_multiplier"], 4)] for r in rd(U / "08_correction_factors/age_specific_factors.csv")]
T["S7C"] = table(["Adult age band", "Pre/post change, % (95% CI)", "Multiplier"], rows)
rows = [[f"P{r['percentile']}", f(r["mean_before"], 1), f(r["mean_after"], 1), f(r["observed_ratio"], 3), f(r["platelet_multiplier"], 4)]
        for r in rd(U / "08_correction_factors/percentile_factors.csv") if r["age_group"] == "age20plus"]
T["S7D"] = table(["Adult percentile", "Pre-2009 value (mean of cycle percentiles)", "Post-2009 value", "Ratio", "Multiplier (anchor)"], rows)
mu = {r["method"]: r for r in rd(U / "08_correction_factors/correction_uncertainty.csv") if r["age_group"] == "age20plus"}
T["MULT_CI"] = m(f"{float(mu['age_sex']['multiplier_ci_lower']):.4f}–{float(mu['age_sex']['multiplier_ci_upper']):.4f}")


# S5E: shape of the distribution, standardization and subgroups (Steps 04 and 06)
rows = []
for r in rd(U / "04_percentiles/percentile_ratios.csv"):
    rows.append(["Adults ≥ 20" if r["age_group"] == "age20plus" else "Children 6–19", f"P{r['percentile']}",
                 f"{float(r['value_2007']):.0f} → {float(r['value_2009']):.0f}", f(r["ratio_2009_2007"], 3), f(r["ratio_after_before"], 3)])
T["S5E1"] = table(["Group", "Percentile", "2007–2008 → 2009–2010, ×10⁹/L", "Ratio, 2009–2010 / 2007–2008", "Ratio, all cycles from 2009 / earlier cycles (mean of cycle percentiles)"], rows)
MOD = {"crude": "Crude", "age": "Age-standardized", "age_sex": "Age- and sex-standardized", "age_sex_race": "Age-, sex- and race/ethnicity-standardized"}
rows = [["Adults ≥ 20" if r["age_group"] == "age20plus" else "Children 6–19", MOD[r["model"]], f(r["change_2007_2009_pct"], 1), f(r["pre_post_pct"], 1)]
        for r in rd(U / "06_standardisation/changes.csv")]
T["S5E2"] = table(["Group", "Standardization", "2007–2008 → 2009–2010 change, %", "Pre/post difference, %"], rows)
rows = [["Adults ≥ 20" if r["age_group"] == "age20plus" else "Children 6–19", r["variable"].replace("_", " ").replace("race", "race/ethnicity"), r["label"],
         f"{int(r['n_pre']):,} / {int(r['n_post']):,}", ci(r["change_pct"], r["ci_lower"], r["ci_upper"], 1)]
        for r in rd(U / "06_standardisation/subgroup_steps.csv") if r["variable"] in ("sex", "race")]
T["S5E3"] = table(["Group", "Subgroup", "Level", "n pre / post", "Pre/post difference, % (95% CI)"], rows)


# Completeness by cycle (Step 23b), Gopalkrishnan main cohort (17c), age-capped primary (20b)
rows = [["Adults ≥ 20" if r["group"] == "adults" else "Children 6–19", r["cycle"].replace("-", "–"), f"{int(r['n_examined']):,}",
         f(r["pct_platelet_weighted"], 1), f(r["pct_included_weighted"], 1), f"{f(r['age_included'], 1)} / {f(r['age_excluded'], 1)}",
         f"{f(r['female_included_pct'], 1)} / {f(r['female_excluded_pct'], 1)}"] for r in rd(U / "23b_completeness_by_cycle/completeness_by_cycle.csv")]
T["S4B"] = table(["Group", "Cycle", "Examined, n", "With platelet count, weighted %", "Included, weighted %", "Mean age, included / excluded", "Female %, included / excluded"], rows)
gc = rd(U / "17c_gopalkrishnan_sensitivity/cohort_characteristics.csv")
LAB = {"n": "Participants, n (unweighted)", "weighted_population_millions": "Weighted population (millions)", "age_mean_sd": "Age, years, mean (SD)",
       "female_pct": "Female, %", "increased_alcohol_pct": "Increased alcohol use, %", "hepatitis_unknown_pct": "Hepatitis B/C status unknown (retained), %",
       "platelets_median": "Platelets, ×10⁹/L, median (Q1 to Q3)", "ast_median": "AST, U/L, median (Q1 to Q3)", "alt_median": "ALT, U/L, median (Q1 to Q3)",
       "fib4_median": "FIB-4, median (Q1 to Q3)", "above_cutoff_pct": "FIB-4 above the authors' cut-off, %"}
chars = list(dict.fromkeys(r["characteristic"] for r in gc))
rows = []
for c in chars:
    v = {r["era"]: r["value"] for r in gc if r["characteristic"] == c}
    lab = LAB.get(c, c.replace("race_", "Race/ethnicity: ") + (", %" if c.startswith("race_") else ""))
    allv = "—" if c == "weighted_population_millions" else v["all"]
    rows.append([lab, v["1999-2004"], v["2005-2012"], v["2013-2020"], allv])
T["S6D"] = table(["Characteristic", "1999–2004", "2005–2012", "2013–March 2020", "All eras"], rows)
U30 = U / "20b_primary_age_capped"
cyc = rd(U30 / "by_cycle.csv")
def cp(cy, s, ch):
    r = [x for x in cyc if x["cycle"] == cy and x["scenario"] == s and x["chemistry"] == ch][0]; return ci(r["prevalence_pct"], r["ci_lower"], r["ci_upper"]), r["n"]
rows = []
for cy in dict.fromkeys(x["cycle"] for x in cyc):
    a, n = cp(cy, "none", "bridged"); rows.append([cy.replace("-", "–"), f"{int(n):,}", a, cp(cy, "boundary_86", "bridged")[0], cp(cy, "none", "measured")[0], cp(cy, "boundary_86", "measured")[0]])
T["S13A"] = table(["Cycle", "n", "No rescaling, chemistry-adjusted", "Boundary-based rescaling, chemistry-adjusted", "No rescaling, measured", "Boundary-based rescaling, measured"], rows)
rows = []
for r in rd(U30 / "age_band_changes.csv"):
    if r["chemistry"] != "bridged": continue
    rows.append([r["contrast"].replace("-", "–").replace(" to ", " → ", 1).replace("–", "–"), r["age_band"].replace("-", "–"), f"{f(r['prev_first_pct'])} → {f(r['prev_last_pct'])}",
                 ci(r["raw_change_pp"], r["raw_ci_lower"], r["raw_ci_upper"]), ci(r["rescaled_change_pp"], r["rescaled_ci_lower"], r["rescaled_ci_upper"]),
                 ci(r["attenuation_pp"], r["attenuation_ci_lower"], r["attenuation_ci_upper"])])
T["S13B"] = table(["Contrast", "Age band", "Prevalence, % (first → last)", "Change without rescaling", "Rescaled change (reference)", "Attenuation"], rows)
wt = rd(U / "20b_primary_age_capped/within_era_trend.csv")
rows = [[{"none": "No rescaling", "boundary_86": "Boundary-based rescaling"}[r["scenario"]], {"bridged": "Chemistry-adjusted", "measured": "As measured"}[r["chemistry"]],
         r["era"].replace("-", "–"), ci(r["slope_pp_per_10y"], r["ci_lower"], r["ci_upper"]), f"{float(r['df_satterthwaite']):.0f}"] for r in wt]
T["S13T"] = table(["Scenario", "AST/ALT", "Era", "Slope, percentage points per 10 years (95% CI)", "df"], rows)
ag = rd(U / "20b_primary_age_capped/age60_contribution.csv")
rows = [[r["contrast"].replace("-", "–"), {"bridged": "Chemistry-adjusted", "measured": "As measured"}[r["chemistry"]], f(r["rise_pp"]), f"{float(r['pct_of_rise_age60plus']):.0f}%",
         f(r["attenuation_pp"]), f"{float(r['pct_of_attenuation_age60plus']):.0f}%"] for r in ag]
T["S13G"] = table(["Contrast", "AST/ALT", "Rise (pp)", "Share from ages ≥ 60", "Attenuation, boundary-based (pp)", "Share from ages ≥ 60"], rows)
rows = []
for r in rd(U30 / "decline_needed.csv"):
    up = "> 13, beyond the range evaluated" if float(r["decline_ci_upper_pct"]) >= 12.99 else f(r["decline_ci_upper_pct"], 1)
    rows.append(["Chemistry-adjusted" if r["chemistry"] == "bridged" else "As measured", f"{float(r['target_share_pct']):.0f}%",
                 f"{f(r['decline_pct'], 1)}% ({f(r['decline_ci_lower_pct'], 1)} to {up})", f"{100*float(r['share_of_prepost_difference']):.0f}%",
                 m(f"×{float(r['multiplier']):.3f}"), f"{f(r['rescaled_change_pp'])} (from {f(r['raw_change_pp'])})"])
T["S14"] = table(["Chemistry", "Attenuation target", "Assumed decline needed, % (95% CI)", "Share of pre/post difference", "Multiplier from 2009", "Rescaled change (pp)"], rows)
QL = {"rescaled": "rescaled change", "attenuation": "attenuation", "share": "share attenuated, %"}
rows = []
for r in rd(U30 / "multiplier_uncertainty.csv"):
    dd = 1 if r["quantity"] == "share" else 2
    rows.append([f"All adults (age capped at 80), {'chemistry-adjusted' if r['chemistry'] == 'bridged' else 'measured chemistry'}", QL[r["quantity"]],
                 f(r["estimate"], dd), f"{f(r['cond_ci_lower'], dd)} to {f(r['cond_ci_upper'], dd)}", f"{f(r['total_ci_lower'], dd)} to {f(r['total_ci_upper'], dd)}"])
for r in rd(U / "20d_uncertainty_and_audit/multiplier_uncertainty_age_as_recorded.csv"):
    if not r["analysis"].startswith("gopal"): continue
    G = {"increased": "Gopalkrishnan et al., increased alcohol use", "not_increased": "Gopalkrishnan et al., other adults",
         "increased_minus_not_increased": "Gopalkrishnan et al., difference in attenuation (increased minus other)"}[r["group"]]
    rows.append([G, QL[r["quantity"]], f(r["estimate"]), f"{f(r['cond_ci_lower'])} to {f(r['cond_ci_upper'])}", f"{f(r['total_ci_lower'])} to {f(r['total_ci_upper'])}"])
T["S15"] = table(["Analysis", "Quantity", "Estimate", "CI conditional on multiplier", "CI including multiplier uncertainty"], rows)
rows = []
LBQ = {"inc_raw": "Increased alcohol use: change without rescaling", "inc_res": "Increased alcohol use: rescaled change", "inc_att": "Increased alcohol use: attenuation",
       "oth_raw": "Other adults: change without rescaling", "oth_res": "Other adults: rescaled change", "oth_att": "Other adults: attenuation", "diff_att": "Difference in attenuation"}
for r in rd(U / "17c_gopalkrishnan_sensitivity/alq121_mapping.csv"):
    rows.append([{"midpoint": "Midpoints", "lower": "Lower ends", "upper": "Upper ends (main)"}[r["mapping"]], LBQ[r["quantity"]],
                 ci(r["estimate_pp"], r["ci_lower"], r["ci_upper"]), f"{int(r['n_increased_last_era']):,} / {r['cases_increased_last_era']}" if r["quantity"] == "inc_raw" else ""])
T["S8F"] = table(["Occasions per year assigned", "Quantity", "Percentage points (95% CI)", "Increased consumers in 2013–March 2020, n / cases"], rows)


# Lee standardized comparison (21b), S11c (20c), design audit (20d)
la = rd(U / "21b_lee_standardized/lee_standardized.csv")
GL = {"none|no": "No alcohol, no MetS", "nonheavy|no": "Non-heavy alcohol, no MetS", "heavy|no": "Heavy alcohol, no MetS",
      "none|yes": "No alcohol, MetS", "nonheavy|yes": "Non-heavy alcohol, MetS", "heavy|yes": "Heavy alcohol, MetS"}
def lg(sec, g, ser):
    r = [x for x in la if x["section"] == sec and x["group"] == g and x["series"] == ser][0]; return ci(r["estimate_pct"], r["ci_lower"], r["ci_upper"])
rows = []
for g in GL:
    rows.append([GL[g], lg("raw_change", g, "measured"), lg("rescaled_change", g, "measured"), lg("attenuation", g, "measured"),
                 lg("raw_change", g, "bridged"), lg("rescaled_change", g, "bridged"), lg("attenuation", g, "bridged")])
T["S6F"] = table(["Group", "Measured: no rescaling", "Measured: rescaled", "Measured: attenuation", "Chemistry-adjusted: no rescaling", "Chemistry-adjusted: rescaled", "Chemistry-adjusted: attenuation"], rows)
rows = []
for r in rd(U / "20c_scenarios_age_as_recorded/reclassified_band_chemistry_adjusted.csv"):
    if r["cycle"] != "2017-2018": continue
    rows.append([r["cycle"].replace("-", "–"), f"{int(float(r['n_band']))} / {int(float(r['n_adults'])):,}", ci(r["pct_band"], r["pct_band_lo"], r["pct_band_hi"]),
                 ci(r["pct_high"], r["pct_high_lo"], r["pct_high_hi"]), ci(r["band_of_high"], r["band_of_high_lo"], r["band_of_high_hi"], 1)])
    pooled = (int(float(r["pooled_n_band"])), f(r["pooled_mean_age_band"], 1))
T["S11C"] = table(["Cycle", "n in band / n adults", "% of adults in band", "% of adults with FIB-4 > 2.67", "Band as % of FIB-4 > 2.67"], rows) + \
    f"\n\nPooled 2009–2018 with chemistry adjustment: {pooled[0]} adults in the band (351 as measured); weighted mean age {pooled[1]} years.\n"
QN = {"raw": "Change without rescaling", "rescaled": "Rescaled change", "attenuation": "Attenuation", "share": "Share attenuated, %",
      "inc_raw": "Increased use: change", "inc_res": "Increased use: rescaled change", "inc_att": "Increased use: attenuation",
      "oth_raw": "Other adults: change", "oth_res": "Other adults: rescaled change", "oth_att": "Other adults: attenuation", "diff_att": "Difference in attenuation"}
rows = []
for r in rd(U / "20d_uncertainty_and_audit/design_and_df_audit.csv"):
    if r["analysis"] == "all_adults_age_capped" and not (r["chemistry"] == "bridged" and r["contrast"].endswith("2015-2018")): continue
    lab = "All adults, chemistry-adjusted, 1999–2002 → 2015–2018" if r["analysis"].startswith("all") else "Gopalkrishnan et al., measured"
    rows.append([lab, QN[r["quantity"]], f(r["estimate"]), f(r["se_analytic_design"], 3), f(r["se_full_design_domain"], 3),
                 f"{int(float(r['df_summed']))} / {int(float(r['df_full_design_summed']))} / {int(float(r['df_later_period']))}",
                 f(r["halfwidth_summed_df"], 3), f(r["halfwidth_later_df"], 3)])
T["S16A"] = table(["Analysis", "Quantity", "Estimate", "SE, analytic design", "SE, full design", "df: summed / full design / later period", "Half-width, summed df", "Half-width, later-period df"], rows)
rows = []
for r in rd(U / "20d_uncertainty_and_audit/conditional_variance_over_multiplier.csv"):
    rows.append(["Chemistry-adjusted" if r["chemistry"] == "bridged" else "As measured", QN[r["quantity"]], f(r["estimate"]),
                 f(r["se_cond_at_reference"], 3), f"{f(r['cond_se_min'], 3)} to {f(r['cond_se_max'], 3)}", f(r["se_cond_mean_over_draws"], 3),
                 f(r["se_total_section_A_method"], 3), f(r["se_total_full"], 3)])
T["S16B"] = table(["Chemistry", "Quantity", "Estimate", "Conditional SE at ×1.106", "Conditional SE across draws (range)", "Conditional SE, mean over draws", "Total SE, as reported", "Total SE, full"], rows)


# Platelet-step robustness (Step 19c), crossover-equation uncertainty (20d), elastography (20f)
U19c = U / "19c_platelet_step_robustness"
cb = rd(U19c / "platelet_free_component.csv")
def cbv(cy, v, st):
    r = [x for x in cb if x["cycle"] == cy and x["variable"] == v and x["statistic"] == st][0]; return ci(r["estimate"], r["ci_lower"], r["ci_upper"], 1)
rows = []
for cy in [x["cycle"] for x in cb if x["variable"] == "compB" and x["statistic"] == "mean"]:
    rows.append([cy.replace("-", "–"), cbv(cy, "compB", "mean"), cbv(cy, "compB", "P50"), cbv(cy, "compB", "P90"), cbv(cy, "compB", "P95")])
rows.append(["2017–2018, AST/ALT as measured", cbv("2017-2018", "compM", "mean"), cbv("2017-2018", "compM", "P50"), cbv("2017-2018", "compM", "P90"), cbv("2017-2018", "compM", "P95")])
for v, lab in (("compB", "Change 2007–08 → 2009–10, % (this component)"), ("platelets", "Change 2007–08 → 2009–10, % (platelets)")):
    rows.append([lab] + [cbv("2007-2008 to 2009-2010", v, "pct_change_" + st) for st in ("mean", "P50", "P90", "P95")])
T["S5F"] = table(["Cycle", "Mean", "P50", "P90", "P95"], rows)
rows = []
for r in rd(U19c / "boundaries_simultaneous.csv"):
    rows.append(["Adults ≥ 20" if r["age_group"] == "age20plus" else "Children 6–19", f"{r['earlier_cycle']} → {r['later_cycle']}".replace("-", "–").replace("–→", "→"),
                 ci(r["pct_change"], r["ci_lower_pct"], r["ci_upper_pct"], 1), f"{f(r['bonf_ci_lower_pct'], 1)} to {f(r['bonf_ci_upper_pct'], 1)}",
                 "< 0.001" if float(r["p_bonferroni"]) < 0.001 else f(r["p_bonferroni"], 3)])
T["S5G1"] = table(["Group", "Boundary", "Change, % (pointwise 95% CI)", "Bonferroni 95% CI", "p (Bonferroni)"], rows)
ML = {"constant": "Constant", "linear": "Linear trend", "step_2009": "Step at 2009", "linear_step_2009": "Linear trend + step at 2009",
      "documented_2007_2013": "Steps at documented changes (2007, 2013)", "documented_plus_2009": "Documented steps + step at 2009",
      "linear_documented": "Linear trend + documented steps", "linear_documented_plus_2009": "Linear trend + documented steps + step at 2009"}
rows = []
gm = rd(U19c / "cycle_model_comparison.csv")
for r in gm:
    lab = ML.get(r["model"])
    if lab is None:
        yr = r["model"].split("_")[-1]
        if r["model"] != r["best_single_step"] and yr not in ("2007", "2013"): continue
        lab = f"Single step at {yr}" + (" (best single step)" if r["model"] == r["best_single_step"] else "")
    rows.append(["Adults ≥ 20" if r["group"] == "adults" else "Children 6–19", lab, r["parameters"], f(r["chi2"], 1), r["resid_df"], f(r["aic"], 1)])
T["S5G2"] = table(["Group", "Model", "Parameters", "χ² (lack of fit)", "Residual df", "AIC"], rows)
AL = {"all": "All", "season_nov_apr": "Examined November–April", "season_may_oct": "Examined May–October", "exclude_pregnant": "Excluding pregnant participants"}
rows = []
for r in rd(U19c / "season_pregnancy_psu.csv"):
    g = "Adults ≥ 20" if r["group"] == "adults" else "Children 6–19"
    if r["analysis"] in AL:
        rows.append([g, AL[r["analysis"]], f"{int(float(r['n'])):,}", ci(r["pct_change"], r["ci_lower"], r["ci_upper"], 1)])
    elif r["analysis"] == "leave_one_psu_out_range":
        rows.append([g, f"Leave one PSU out ({int(float(r['n']))} PSUs): range of estimates", "", f"{f(r['ci_lower'], 1)} to {f(r['ci_upper'], 1)}"])
    elif r["analysis"].startswith("psu_means_"):
        yr = r["analysis"].split("_")[2]
        rows.append([g, f"PSU means {yr}–{int(yr)+1}: median (min to max), ×10⁹/L", r["n"], f"{f(r['pct_change'], 1)} ({f(r['ci_lower'], 1)} to {f(r['ci_upper'], 1)})"])
    else:
        rows.append([g, "2009–2010 PSUs with mean below the 2007–2008 PSU median", r["n"], f"{int(float(r['pct_change']))} of {r['n']}"])
T["S5H"] = table(["Group", "Analysis", "n", "Change, % (95% CI) or value"], rows)
rows = []
for r in rd(U / "20d_uncertainty_and_audit/crossover_equation_uncertainty.csv"):
    rows.append(["Change without rescaling" if r["quantity"] == "raw" else "Change with boundary-based rescaling", f(r["estimate"]),
                 f"{f(r['cond_ci_lower'])} to {f(r['cond_ci_upper'])}", f(r["se_equations"], 3), f"{f(r['draws_2.5'])} to {f(r['draws_97.5'])}",
                 f"{f(r['total_ci_lower'])} to {f(r['total_ci_upper'])}"])
T["S15B"] = table(["Quantity", "Estimate", "Conditional 95% CI", "SE from equations", "Range of point estimates over draws (2.5th to 97.5th percentile)", "95% CI including equation uncertainty"], rows)
el = rd(U / "20f_elastography/by_group.csv")
EL = [("pct_with_complete_exam", "Complete exam, % of group", 1), ("median_lsm_kpa", "Liver stiffness, median, kPa", 1), ("pct_lsm8", "Stiffness ≥ 8.0 kPa, %", 1),
      ("pct_lsm97", "Stiffness ≥ 9.7 kPa, %", 1), ("pct_lsm136", "Stiffness ≥ 13.6 kPa, %", 1), ("median_cap_dbm", "CAP, median, dB/m", 0),
      ("mean_RIDAGEYR", "Age, mean, years", 1), ("pct_female", "Female, %", 1), ("mean_BMXBMI", "BMI, mean, kg/m²", 1), ("pct_diabetes", "Diabetes, %", 1),
      ("pct_heavy", "Heavy alcohol use, %", 1), ("mean_platelets", "Platelets, mean, ×10⁹/L", 0), ("mean_ast", "AST, mean, U/L", 1)]
def elt(chem):
    rows = [["n (complete exams / group)"] + [f"{[x for x in el if x['chemistry'] == chem and x['group'] == g and x['measure'] == 'median_lsm_kpa'][0]['n']} / {[x for x in el if x['chemistry'] == chem and x['group'] == g and x['measure'] == 'pct_with_complete_exam'][0]['n']}" for g in "ABC"]]
    for k, lab, dd in EL:
        rows.append([lab] + [ci(r["estimate"], r["ci_lower"], r["ci_upper"], dd) for g in "ABC" for r in el if r["chemistry"] == chem and r["group"] == g and r["measure"] == k])
        if k == "pct_lsm97":  # unweighted number meeting the endpoint
            rows.append(["Stiffness ≥ 9.7 kPa, n (unweighted)"] + [str(int(float(r["estimate"]))) for g in "ABC" for r in el if r["chemistry"] == chem and r["group"] == g and r["measure"] == "count_lsm97"])
    return table(["Characteristic", "A: FIB-4 ≤ 2.67", "B: 2.67 to 2.954 (reclassified band)", "C: > 2.954"], rows)
T["S18A"] = elt("bridged"); T["S18C"] = elt("measured")
QL8 = {"margin_A": "A: FIB-4 ≤ 2.67", "margin_B": "B: reclassified band", "margin_C": "C: FIB-4 > 2.954", "difference_B_minus_A": "B minus A", "difference_C_minus_B": "C minus B"}
ea = rd(U / "20f_elastography/adjusted.csv")
rows = []
for q in QL8:
    rows.append([QL8[q]] + [ci(r["estimate"], r["ci_lower"], r["ci_upper"], 1) for ch in ("bridged", "measured") for y in ("lsm97", "lsm8")
                            for r in ea if r["chemistry"] == ch and r["outcome"] == y and r["quantity"] == q])
T["S18B"] = table(["Group or contrast", "Chemistry-adjusted: ≥ 9.7 kPa", "Chemistry-adjusted: ≥ 8.0 kPa", "As measured: ≥ 9.7 kPa", "As measured: ≥ 8.0 kPa"], rows)

# Sensitivity analyses
# Step 20 (author): endpoint contrasts, plus per-period / per-cycle prevalence for the first -> last column.
s20 = U / "20_fib4_sensitivity"
END = rd(s20 / "P2c_P5_P15_P16_endpoint_sensitivities.csv")
PREV = rd(s20 / "sensitivity_period_prevalence.csv"); CYCP = rd(s20 / "P2c_cycle_prevalence.csv")
#            item: (endpoint analysis measured, bridged, endpoint, prevalence analysis measured, bridged, first, last)
E20 = {"identity": ("Step13_original", "Step13_bridged", "1999-2002_to_2015-2018", "Step13_four_band", "Step13_four_band_bridged", "1999-2002", "2015-2018"),
       "p5": ("P5_measured", "P5_bridged", "1999-2002_to_2015-2018", "P5_measured", "P5_bridged", "1999-2002", "2015-2018"),
       "p15a": ("P15_five_year", "P15_five_year_bridged", "1999-2002_to_2015-2018", "P15_five_year", "P15_five_year_bridged", "1999-2002", "2015-2018"),
       "p15b": ("P15_spline", "P15_spline_bridged", "1999-2002_to_2015-2018", "P15_spline", "P15_spline_bridged", "1999-2002", "2015-2018"),
       "p16": ("P16", None, "1999-2002_to_2011-2014", "Step13_four_band", None, "1999-2002", "2011-2014"),
       "p16b": ("P16", "P16", "2011-2014_to_2015-2018", "Step13_four_band", "Step13_four_band_bridged", "2011-2014", "2015-2018"),
       "p2c_crude": ("P2c_crude", None, "2007-2008_to_2009-2010", "P2c_crude", None, "2007", "2009"),
       "p2c_std": ("P2c_standardized", None, "2007-2008_to_2009-2010", "P2c_standardized", None, "2007", "2009")}
def e(item, scen, chem="measured"):
    ea, eb, endpoint, pa, pb, first, last = E20[item]
    an, pn = (ea, pa) if chem == "measured" else (eb, pb)
    rows = [r for r in END if r["analysis"] == an and r["endpoint"] == endpoint and r["chemistry"] == chem
            and r["platelet_scenario"] == ("boundary_86" if scen == "none" else scen)]
    if len(rows) != 1: raise SystemExit(f"S8A: no unique Step 20 row for {item} {scen} {chem}")
    r = dict(rows[0])
    if item.startswith("p2c"):
        pv = {r2["year"]: r2["prevalence_pp"] for r2 in CYCP if r2["analysis"] == pn and r2["platelet_scenario"] == scen}
    else:
        pv = {r2["period"]: r2["prevalence_pp"] for r2 in PREV if r2["analysis"] == pn and r2["platelet_scenario"] == scen}
    r["first_prev_pp"], r["last_prev_pp"] = pv[first], pv[last]
    return r
ITEMS = [("identity", "Age as recorded, 4 age bands"), ("p5", "Age capped at 80 in every cycle (main-text analysis)"),
         ("p15a", "5-year age bands (20–24 to 75–79, ≥ 80)"), ("p15b", "Regression standardization (spline in age)"),
         ("p16", "Endpoint 2011–2014 (before chemistry change)"), ("p16b", "2011–2014 → 2015–2018"),
         ("p2c_crude", "Single boundary 2007–08 → 2009–10, crude"), ("p2c_std", "Single boundary 2007–08 → 2009–10, age-standardized")]
rows = []
for it, lab in ITEMS:
    for chem, cl in (("measured", "measured"), ("bridged", "converted")):
        if it.startswith("p2c") and chem == "bridged": continue
        if it in ("p16",) and chem == "bridged": continue
        a = e(it, "none", chem); b = e(it, "boundary_86", chem); c = e(it, "adult_fraction_100", chem)
        rows.append([lab, cl, f"{f(a['first_prev_pp'])} → {f(a['last_prev_pp'])}", ci(a["raw_change_pp"], a["raw_ci_lower_pp"], a["raw_ci_upper_pp"]),
                     ci(b["corrected_change_pp"], b["corrected_ci_lower_pp"], b["corrected_ci_upper_pp"]),
                     ci(b["removed_pp"], b["removed_ci_lower_pp"], b["removed_ci_upper_pp"]),
                     ci(c["corrected_change_pp"], c["corrected_ci_lower_pp"], c["corrected_ci_upper_pp"])])
T["S8A"] = table(["Analysis", "AST/ALT", "Prevalence without rescaling, % (first → last)", "Change without rescaling", "Boundary-based rescaling", "Attenuation (boundary-based)", "100% of pre/post difference"], rows, [6, 2, 3, 4, 4, 4, 4])

GRP = [("none", "no", "None", "No"), ("none", "yes", "None", "Yes"), ("nonheavy", "no", "Non-heavy", "No"),
       ("nonheavy", "yes", "Non-heavy", "Yes"), ("heavy", "no", "Heavy", "No"), ("heavy", "yes", "Heavy", "Yes")]
pr = {(r["platelet_scenario"], r["alcohol"], r["mets"]): r for r in rd(U / "12_fib4_impact/adjusted_paired_replicate_ci.csv") if r["chemistry"] == "measured"}
cap = {(r["platelet_scenario"], r["alcohol"], r["mets"]): r for r in rd(U / "12_fib4_impact/adjusted_paired_replicate_ci_cap80.csv") if r["chemistry"] == "measured"}
adj = {(r["platelet_scenario"], r["age_rule"], r["pregnancy"], r["alcohol"], r["mets"]): r for r in rd(U / "12_fib4_impact/adjusted_endpoint_impact.csv") if r["chemistry"] == "measured"}
def share(r, key="share_removed_pct"):
    v = r.get(key, "NA"); return "—" if v in ("", "NA") else f"{float(v):.0f}%"
rows = []
for al, ms, a1, m1 in GRP:
    r0 = pr[("boundary_86", al, ms)]; rp = adj[("boundary_86", "uncapped", "excluded", al, ms)]; rc = cap[("boundary_86", al, ms)]
    rows.append([a1, m1,
                 ci(r0["raw_change_pp"], r0["raw_ci_lower_pp"], r0["raw_ci_upper_pp"]), ci(r0["corrected_change_pp"], r0["corrected_ci_lower_pp"], r0["corrected_ci_upper_pp"]),
                 ci(rp["raw_change_pp"], rp["raw_ci_lower_pp"], rp["raw_ci_upper_pp"]), ci(rp["estimate_pp"], rp["ci_lower_pp"], rp["ci_upper_pp"]) + f"; attenuation {f(rp['removed_pp'])}",
                 ci(rc["raw_change_pp"], rc["raw_ci_lower_pp"], rc["raw_ci_upper_pp"]), ci(rc["corrected_change_pp"], rc["corrected_ci_lower_pp"], rc["corrected_ci_upper_pp"]) + f"; attenuation {f(rc['removed_pp'])}"])
T["S8B"] = table(["Alcohol", "MetS", "Main: no rescaling", "Main: boundary-based rescaling", "Pregnancy excluded: no rescaling", "Pregnancy excluded: boundary-based rescaling", "Age capped at 80: no rescaling", "Age capped at 80: boundary-based rescaling"], rows, [2, 1, 4, 4, 4, 5, 4, 5])

# Step 22 (author): fasting-subsample changes; group sizes counted from the Step 9 cohorts.
s22 = U / "22_lee_fasting"
ch = {(r["alcohol"], r["mets"], r["scenario"]): r for r in rd(s22 / "fasting_endpoint_changes.csv")}
shr = {(r["alcohol"], r["mets"]): r for r in rd(s22 / "fasting_share_removed.csv")}
fa = {}
for (al, ms) in shr:
    raw, cor, rem, sh = ch[(al, ms, "none")], ch[(al, ms, "boundary_86")], ch[(al, ms, "removed_by_correction")], shr[(al, ms)]
    fa[("fasting", al, ms)] = {"raw_change_pp": raw["change_pp"], "raw_ci_lower": raw["ci_lower_pp"], "raw_ci_upper": raw["ci_upper_pp"],
        "corrected_change_pp": cor["change_pp"], "corrected_ci_lower": cor["ci_lower_pp"], "corrected_ci_upper": cor["ci_upper_pp"],
        "removed_pp": rem["change_pp"], "removed_ci_lower": rem["ci_lower_pp"], "removed_ci_upper": rem["ci_upper_pp"],
        "share_guard_passed": "TRUE" if sh["share_removed_pct"] not in ("", "NA") else "FALSE", "share_removed_pct": sh["share_removed_pct"],
        "share_ci_lower": sh["share_removed_ci_lower_pct"], "share_ci_upper": sh["share_removed_ci_upper_pct"]}
def group_counts(path):
    cnt = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["eligible"] == "1": cnt[(r["alcohol"], r["mets"])] = cnt.get((r["alcohol"], r["mets"]), 0) + 1
    return cnt
gf = group_counts(U / "09_reproduce_fib4/participants_analysis_population_fasting.csv")
gm = group_counts(U / "09_reproduce_fib4/participants_analysis_population.csv")
gs = {k: {"fasting": gf[k], "mec_current": gm[k]} for k in gf}
rows = []
for al, ms, a1, m1 in GRP:
    r = fa[("fasting", al, ms)]
    sh = "—" if r["share_guard_passed"] != "TRUE" else f"{float(r['share_removed_pct']):.0f}% ({float(r['share_ci_lower']):.0f} to {float(r['share_ci_upper']):.0f})"
    rows.append([a1, m1, f"{int(gs[(al, ms)]['fasting']):,} (main {int(gs[(al, ms)]['mec_current']):,})", ci(r["raw_change_pp"], r["raw_ci_lower"], r["raw_ci_upper"]),
                 ci(r["corrected_change_pp"], r["corrected_ci_lower"], r["corrected_ci_upper"]), ci(r["removed_pp"], r["removed_ci_lower"], r["removed_ci_upper"]), m(sh)])
T["S8C"] = table(["Alcohol", "MetS", "n, 1999–2018", "Change without rescaling", "Boundary-based rescaling", "Attenuation", "Share attenuated (95% CI)"], rows, [2, 1, 3, 4, 4, 4, 4])
T["FAST_N"] = f"{sum(int(r['fasting']) for r in gs.values()):,}"

ep = [dict(r, scenario="boundary_86", raw_ci_lower=r["raw_ci_lower_pp"], raw_ci_upper=r["raw_ci_upper_pp"],
           corrected_ci_lower=r["corrected_ci_lower_pp"], corrected_ci_upper=r["corrected_ci_upper_pp"],
           removed_ci_lower=r["removed_ci_lower_pp"], removed_ci_upper=r["removed_ci_upper_pp"])
      for r in rd(U / "17_gopalkrishnan_main/platelet_endpoint_impact.csv")]
rows = []
for var, vl in (("exclude_positive_only", "Exclude positive only (main)"), ("exclude_unknown", "Also exclude unknown status")):
    for g, gl in (("increased", "Increased alcohol use"), ("not_increased", "Other adults")):
        for ad, al in (("all_adults", "≥ 20"), ("age_gt45", "> 45")):
            r = [x for x in ep if x["variant"] == var and x["alcohol_group"] == g and x["age_domain"] == ad and x["scenario"] == "boundary_86"][0]
            rows.append([vl, gl, al, f"{int(r['n_first']):,} / {int(r['n_last']):,}", ci(r["raw_change_pp"], r["raw_ci_lower"], r["raw_ci_upper"]),
                         ci(r["corrected_change_pp"], r["corrected_ci_lower"], r["corrected_ci_upper"]), ci(r["removed_pp"], r["removed_ci_lower"], r["removed_ci_upper"])])
T["S8D"] = table(["Hepatitis rule", "Group", "Age", "n first / last era", "Change without rescaling", "Boundary-based rescaling", "Attenuation"], rows, [4, 4, 1, 3, 4, 4, 4])

# ---------------- Gopalkrishnan et al. cohort sizes quoted in the text (Tables S4, S6) ----------------
def gop_n(step):
    z = [r for r in rd(U / step / "participants.csv") if r["eligible_exclude_positive_only"] == "1"]
    return len(z), sum(r["alcohol_group"] == "increased" for r in z), sum(r["alcohol_group"] == "not_increased" for r in z)
n, ni, no = gop_n("17_gopalkrishnan_main"); T["GOP_N"] = f"{n:,}"
n, ni, no = gop_n("16_gopalkrishnan"); T["GOP_SENS_N"] = f"{n:,}"; T["GOP_SENS_INC"] = f"{ni:,}"; T["GOP_SENS_OTH"] = f"{no:,}"

# ---------------- Gopalkrishnan et al.: last- to first-era prevalence ratio (Step 17c) ----------------
pr = {(r["group"], r["scenario"]): r for r in rd(U / "17c_gopalkrishnan_sensitivity/prevalence_ratio.csv")}
for gk, gl in (("increased", "INC"), ("not_increased", "OTH")):
    for sk, sl in (("none", "RAW"), ("boundary_86", "RES")):
        r = pr[(gk, sk)]; T[f"GOP_RATIO_{gl}_{sl}"] = f"{float(r['ratio']):.2f} ({float(r['ci_lower']):.2f} to {float(r['ci_upper']):.2f})"

# ---------------- values quoted in prose: Table S15 footnote (Step 17c) and Table S18 caption (Step 20f) ----------------
cv = {r["group"]: r for r in rd(U / "17c_gopalkrishnan_sensitivity/converted_chemistry.csv")}
def cvc(g, k): return ci(cv[g][k + ("" if k == "attenuation" else "_change")], cv[g][k + "_lo"], cv[g][k + "_hi"])
for g, lab in (("increased", "INC"), ("not_increased", "OTH")):
    T[f"GOPCONV_{lab}_RAW"] = cvc(g, "raw"); T[f"GOPCONV_{lab}_RES"] = cvc(g, "rescaled"); T[f"GOPCONV_{lab}_ATT"] = cvc(g, "attenuation")
T["GOPCONV_DIFF"] = cvc("increased_minus_not_increased", "attenuation")
eam = [r for r in rd(U / "20f_elastography/adjusted.csv") if r["chemistry"] == "measured" and r["outcome"] == "lsm97" and r["quantity"] == "margin_B"][0]
T["S18_MEAS_B"] = ci(eam["estimate"], eam["ci_lower"], eam["ci_upper"], 1)
T["S18_MEAS_B_N"] = [r for r in rd(U / "20f_elastography/by_group.csv") if r["chemistry"] == "measured" and r["group"] == "B" and r["measure"] == "count_complete_exam"][0]["estimate"].split(".")[0]

# Table S10: other platelet-based scores (Step 14b)
s10 = {(r["score"], r["chemistry"], r["platelet_scenario"]): r for r in rd(U / "14_four_scores/four_score_endpoint_impact.csv")}
S10L = [("FIB-4 > 2.67", "FIB4_high"), ("FIB-4 < 1.3", "FIB4_low"), ("APRI > 0.5", "APRI_gt05"), ("APRI > 0.7", "APRI_gt07"), ("APRI > 1.0", "APRI_gt1"),
        ("Modified NFS > 0.676", "NFS_gt0676"), ("Forns > 6.9", "Forns_gt69")]
rows = []
for lab, s in S10L:
    for ch, cl in (("measured", "Measured"), ("bridged", "Converted")):
        a, b, c = s10[(s, ch, "none")], s10[(s, ch, "boundary_86")], s10[(s, ch, "adult_fraction_100")]
        rows.append([lab, cl, ci(a["raw_change_pp"], a["raw_ci_lower_pp"], a["raw_ci_upper_pp"]),
                     ci(b["corrected_change_pp"], b["corrected_ci_lower_pp"], b["corrected_ci_upper_pp"]), ci(c["corrected_change_pp"], c["corrected_ci_lower_pp"], c["corrected_ci_upper_pp"])])
T["S10"] = table(["Score", "Chemistry", "No rescaling", "Boundary-based rescaling (×1.106)", "100% of pre/post difference (×1.126)"], rows)

# Tables S11a and S11b: reclassified band (Step 20c), AST/ALT as measured
import math
rb = rd(U / "20c_scenarios_age_as_recorded/reclassified_band_measured.csv")
def rbv(sec, grp, meas, cyc=None):
    return [r for r in rb if r["section"] == sec and r["group"] == grp and r["measure"] == meas and (cyc is None or r["cycle"] == cyc)][0]
rows = []
for cyc in ("2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"):
    a, b, d = rbv("per_cycle", "all_adults", "pct_adults_in_band", cyc), rbv("per_cycle", "all_adults", "pct_adults_fib4_gt_2.67", cyc), rbv("per_cycle", "fib4_gt_2.67", "pct_of_high_fib4_in_band", cyc)
    rows.append([cyc.replace("-", "–"), f"{int(a['n_unweighted'])} / {int(a['n_denominator']):,}", ci(a["estimate"], a["ci_lower"], a["ci_upper"]),
                 ci(b["estimate"], b["ci_lower"], b["ci_upper"]), ci(d["estimate"], d["ci_lower"], d["ci_upper"], 1)])
T["S11A"] = table(["Cycle", "n in band / n adults", "% of adults in band", "% of adults with FIB-4 > 2.67", "Band as % of FIB-4 > 2.67"], rows)
def pct_logit(r):  # bounded (logit-scale) CI from the symmetric one: logit half-width = t*se/(p(1-p)) = half-width/(p(1-p))
    p = float(r["estimate"]) / 100; hw = (float(r["ci_upper"]) - float(r["ci_lower"])) / 200
    lo, hi = (100 / (1 + math.exp(-(math.log(p / (1 - p)) + k * hw / (p * (1 - p))))) for k in (-1, 1))
    return ci(100 * p, lo, hi, 1)
S11B = [("mean_age_years", "Age, mean, years", 1), ("pct_male", "Male, %", None), ("median_platelets", "Platelets, median, ×10⁹/L", 0),
        ("pct_platelets_lt_150", "Platelets < 150 ×10⁹/L, %", None), ("median_ast", "AST, median, U/L", 0), ("median_alt", "ALT, median, U/L", 0),
        ("median_fib4", "FIB-4, median", 2), ("pct_alcohol_none", "Alcohol: none, %", None), ("pct_alcohol_nonheavy", "Alcohol: non-heavy, %", None),
        ("pct_alcohol_heavy", "Alcohol: heavy, %", None), ("pct_alcohol_unknown", "Alcohol: unknown, %", None)]
G11 = ("reclassified_band", "all_fib4_gt_2.67", "fib4_gt_band_upper")
rows = []
for k, lab, dd in S11B:
    rows.append([lab] + [pct_logit(r) if dd is None else ci(r["estimate"], r["ci_lower"], r["ci_upper"], dd) for r in (rbv("pooled_2009_2018", g, k) for g in G11)])
nb = [int(rbv("pooled_2009_2018", g, "mean_age_years")["n_unweighted"]) for g in G11]
T["S11B"] = table(["Characteristic", f"Reclassified band (n = {nb[0]:,})", f"All FIB-4 > 2.67 (n = {nb[1]:,})", f"FIB-4 > 2.954 (n = {nb[2]:,})"], rows)

# Table S12: platelet percentile ratios at the boundary (Step 19c)
pq = rd(U / "19c_platelet_step_robustness/percentile_ratios.csv")
S12G = [("all_adults", "All adults"), ("age_60plus", "Age ≥ 60"), ("age_70plus", "Age ≥ 70"), ("top_decile_k", "Top tenth of age × AST / √ALT"),
        ("top_decile_k_age_60plus", "Top tenth of age × AST / √ALT, age ≥ 60")]
rows = []
for g, lab in S12G:
    rr = {r["percentile"]: r for r in pq if r["group"] == g}
    rows.append([f"{lab} ({int(rr['P5']['n_2007_2008']):,} / {int(rr['P5']['n_2009_2010']):,})"] +
                [f"{ci(rr[q]['ratio'], rr[q]['ratio_ci_lower'], rr[q]['ratio_ci_upper'], 3)}; {f(rr[q]['platelets_2007_2008'], 0)} → {f(rr[q]['platelets_2009_2010'], 0)}" for q in ("P5", "P10", "P25", "P50")])
ps = [r for r in rd(U / "19c_platelet_step_robustness/percentile_ratios_top_tenth_strict.csv") if r["group"] == "top_decile_k_age_60plus" and r["percentile"] == "P5"][0]
T["S12_STRICT_P5"] = f"{float(ps['ratio']):.3f}"
am = {r["year"]: r for r in rd(U / "02_platelet_means/platelet_summary_age1plus.csv")}
T["S2_MEANS"] = f"{float(am['2005']['weighted_mean']):.1f} and {float(am['2011']['weighted_mean']):.1f}"
T["S12"] = table(["Group (n 2007–2008 / 2009–2010)", "P5", "P10", "P25", "P50"], rows)

# ---------------- Lee et al. values quoted in the text (Tables S6, S8b, S8e) ----------------
lm = rd(U / "11_fib4_sensitivity/adjusted_margins_mec.csv")
def lee_n(preg):
    return sum(int(r["n"]) for r in lm if r["metric"] == "figure2" and r["platelet_scenario"] == "none" and r["chemistry"] == "measured"
               and r["age_rule"] == "uncapped" and r["pregnancy"] == preg)
T["LEE_N"] = f"{lee_n('retained'):,}"; T["LEE_N_PREG"] = f"{lee_n('excluded'):,}"
pc = rd(U / "09_reproduce_fib4/published_comparison_mec_period.csv")
assert int(float([r for r in pc if r["metric"] == "count" and r["alcohol"] == "all"][0]["estimate_reproduced"])) == lee_n("retained")
T["LEE_N_MAXDIFF"] = f"{max(abs(float(r['count_difference_pct'])) for r in pc if r['metric'] == 'count' and r['alcohol'] != 'all'):.1f}%"
f2 = [r for r in pc if r["metric"] == "figure2" and r["estimate_reproduced"] not in ("", "NA")]
T["LEE_F2_MAD"] = f"{sum(abs(float(r['estimate_difference'])) for r in f2) / len(f2):.2f}"
ap = rd(U / "12_fib4_impact/adjusted_paired_replicate_ci.csv"); ac = rd(U / "12_fib4_impact/adjusted_paired_replicate_ci_cap80.csv")
def pick(rows, scen, chem, alc, mets):
    return [r for r in rows if r["platelet_scenario"] == scen and r["chemistry"] == chem and r["alcohol"] == alc and r["mets"] == mets][0]
LGRP = {("none", "no"): "None, no metabolic syndrome", ("none", "yes"): "None, metabolic syndrome", ("nonheavy", "yes"): "Non-heavy, metabolic syndrome"}
def lshare(r): return f", {float(r['share_removed_pct']):.0f}%" if float(r["raw_ci_lower_pp"]) > 0 else ""
def lci(r, k): return ci(r[f"{k}_change_pp" if k != "removed" else "removed_pp"], r[f"{k}_ci_lower_pp"], r[f"{k}_ci_upper_pp"])
# Table S6E: Lee et al. reproduction (Steps 11c/12), measured and converted chemistry, from the result files
PUB6E = {("none", "no"): "2.2 → 4.1", ("none", "yes"): "1.4 → 3.0", ("nonheavy", "no"): "1.4 → 2.1",
         ("nonheavy", "yes"): "1.2 → 2.0", ("heavy", "no"): "2.4 → 5.2", ("heavy", "yes"): "3.0 → 10.8"}  # published (Lee et al.)
L6E = {"none": "No alcohol", "nonheavy": "Non-heavy alcohol", "heavy": "Heavy alcohol"}
def lmar(alc, mets, per):
    return float([r for r in lm if r["metric"] == "figure2" and r["platelet_scenario"] == "none" and r["chemistry"] == "measured" and r["age_rule"] == "uncapped"
                  and r["pregnancy"] == "retained" and r["alcohol"] == alc and r["mets"] == mets and r["period"] == per][0]["estimate_pp"])
rows = []
for alc in ("none", "nonheavy", "heavy"):
    for mets in ("no", "yes"):
        rm_, rb_ = pick(ap, "boundary_86", "measured", alc, mets), pick(ap, "boundary_86", "bridged", alc, mets)
        rows.append([f"{L6E[alc]}, {'metabolic syndrome' if mets == 'yes' else 'no metabolic syndrome'}", PUB6E[(alc, mets)],
                     f"{lmar(alc, mets, '1999-2002'):.1f} → {lmar(alc, mets, '2015-2018'):.1f}",
                     lci(rm_, "raw"), lci(rm_, "corrected"), lci(rb_, "raw"), lci(rb_, "corrected")])
T["S6E"] = table(["Group", "Published (%)", "Reproduced (%)", "As measured: no rescaling", "As measured: rescaled", "Converted: no rescaling", "Converted: rescaled"], rows)
lrows = []
for g in (("none", "no"), ("none", "yes"), ("nonheavy", "yes")):
    r = pick(ap, "boundary_86", "bridged", *g)
    lrows.append(["Lee et al., 2017–2018 AST/ALT converted", LGRP[g], lci(r, "raw"), lci(r, "corrected"), lci(r, "removed") + lshare(r)])
r = pick(ac, "boundary_86", "measured", "none", "no"); r100 = pick(ac, "adult_fraction_100", "measured", "none", "no")
lrows.append(["Lee et al., age capped at 80", LGRP[("none", "no")], lci(r, "raw"), lci(r, "corrected") + "; 100% scenario " + lci(r100, "corrected"), lci(r, "removed") + lshare(r)])
bp = {r["platelet_scenario"]: r for r in rd(U / "11_fib4_sensitivity/breakpoint_2007_2009_mec.csv") if r["chemistry"] == "measured" and r["alcohol"] == "all"}
lrows.append(["Lee et al. cohort, 2007–2008 to 2009–2010 only, crude", "All", ci(bp["none"]["change_pp"], bp["none"]["ci_lower_pp"], bp["none"]["ci_upper_pp"]),
              ci(bp["boundary_86"]["change_pp"], bp["boundary_86"]["ci_lower_pp"], bp["boundary_86"]["ci_upper_pp"]), "—"])
T["S8E_LEE"] = "\n".join("| " + " | ".join(x) + " |" for x in lrows)
# Table S8e, Gopalkrishnan et al. rows, from the result files (Steps 16b, 17b, 17c, 25b)
def gshare(r, key="share_removed_pct"):
    v = r.get(key, "NA"); return f", {float(v):.0f}%" if v not in ("", "NA") and float(r["raw_ci_lower_pp"]) > 0 else ""
def gimp(f, variant, grp, dom):
    return [r for r in rd(U / f) if r["variant"] == variant and r["alcohol_group"] == grp and r["age_domain"] == dom][0]
GL = {"increased": "Increased alcohol use", "not_increased": "Other adults"}
grows = []
for dom, lab in (("all_adults", "crude"), ("age_gt45", "crude")):
    for grp in ("increased", "not_increased"):
        if dom == "age_gt45" and grp == "not_increased": continue
        r = gimp("16_gopalkrishnan/platelet_endpoint_impact.csv", "exclude_positive_only", grp, dom)
        grows.append([f"Gopalkrishnan et al., eras ending 2015–2018, {lab}", GL[grp] + (", > 45" if dom == "age_gt45" else ", ≥ 20"), lci(r, "raw"), lci(r, "corrected"), lci(r, "removed") + gshare(r)])
grows = [grows[0], grows[2], grows[1]]  # increased ≥ 20, increased > 45, other adults ≥ 20
for grp in ("increased", "not_increased"):
    r = gimp("16_gopalkrishnan/platelet_endpoint_impact.csv", "exclude_positive_only", grp, "std_all_adults")
    grows.append(["Gopalkrishnan et al., eras ending 2015–2018, age-standardized", GL[grp] + ", ≥ 20", lci(r, "raw"), lci(r, "corrected"), lci(r, "removed") + gshare(r)])
a35 = rd(U / "17c_gopalkrishnan_sensitivity/age35_65.csv")
def a35r(rt, grp, sc): return [r for r in a35 if r["row_type"] == rt and r["alcohol_group"] == grp and r["scenario"] == sc][0]
for grp in ("increased", "not_increased"):
    raw, res, rem, sh = a35r("endpoint_change", grp, "raw"), a35r("endpoint_change", grp, "primary"), a35r("points_removed", grp, "primary"), a35r("share_removed_pct", grp, "primary")
    shs = f", {float(sh['estimate_pct']):.0f}%" if sh["estimate_pct"] not in ("", "NA") and float(raw["ci_lower"]) > 0 else ""
    grows.append(["Gopalkrishnan et al., main eras, ages 35–65 (FIB-4 > 2.67)", GL[grp], ci(raw["estimate_pct"], raw["ci_lower"], raw["ci_upper"]),
                  ci(res["estimate_pct"], res["ci_lower"], res["ci_upper"]), ci(rem["estimate_pct"], rem["ci_lower"], rem["ci_upper"]) + shs])
for grp in ("increased", "not_increased"):
    r = gimp("17_gopalkrishnan_main/platelet_endpoint_impact.csv", "exclude_positive_only", grp, "age_gt45")
    grows.append(["Gopalkrishnan et al., main eras, ages > 45 (exploratory, post hoc)", GL[grp], lci(r, "raw"), lci(r, "corrected"), lci(r, "removed") + gshare(r)])
prr = [r for r in rd(U / "25b_gopalkrishnan_partial_recovery/partial_recovery.csv") if r["scenario"] == "partial_recovery" and r["age_domain"] == "all_adults"]
mP = float(prr[0]["multiplier_2017_march2020"])
for grp in ("increased", "not_increased"):
    r = [x for x in prr if x["alcohol_group"] == grp][0]
    grows.append([f"Gopalkrishnan et al., main eras, 2017–March 2020 multiplier ×{mP:.3f} (partial recovery)", GL[grp] + ", ≥ 20", lci(r, "raw"), lci(r, "corrected"), lci(r, "removed") + gshare(r)])
T["S8E_GOP"] = "\n".join("| " + " | ".join(x) + " |" for x in grows)
cc = {r["variant"] + "|" + r["alcohol_group"]: r for r in rd(U / "16_gopalkrishnan/cohort_count_comparison.csv")}
T["GOP18_N_INC"] = f"{int(cc['exclude_positive_only|increased']['n']):,}"; T["GOP18_N_OTH"] = f"{int(cc['exclude_positive_only|not_increased']['n']):,}"
T["GOP18_PUB_INC"] = f"{int(cc['exclude_positive_only|increased']['published_n']):,}"; T["GOP18_PUB_OTH"] = f"{int(cc['exclude_positive_only|not_increased']['published_n']):,}"
pv = {r["period"]: r for r in rd(U / "16_gopalkrishnan/prevalence_comparison.csv") if r["variant"] == "exclude_positive_only" and r["alcohol_group"] == "not_increased"}
T["GOP18_OTH_PREV"] = f"{float(pv['1999-2004']['prevalence_pct']):.2f}% to {float(pv['2013-2018']['prevalence_pct']):.2f}%"
l100 = [f"{float(pick(ap, 'adult_fraction_100', 'measured', *g)['removed_pp']):.2f} ({float(pick(ap, 'adult_fraction_100', 'measured', *g)['share_removed_pct']):.0f}%) {lab}"
        for g, lab in ((("none", "no"), "in the no-alcohol group without metabolic syndrome"), (("none", "yes"), "in the no-alcohol group with metabolic syndrome"),
                       (("nonheavy", "yes"), "among non-heavy drinkers with metabolic syndrome"))]
T["LEE_100"] = f"{l100[0]}, {l100[1]} and {l100[2]}"

src = open(PAPER / "supplement_src.md").read()
missing = sorted(set(re.findall(r"\{\{(\w+)\}\}", src)) - set(T))
assert not missing, missing
out = re.sub(r"\{\{(\w+)\}\}", lambda mm: T[mm.group(1)], src)
import re as _re
open(OUTDIR / "supplement.md", "w").write(out)
print("files", T["S1_N"], "checked", T["S1_CHK"], "mismatch", T["S1_MISM"])
