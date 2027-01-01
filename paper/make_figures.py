"""Figures 1 and 2 of the paper, drawn from the result files in results/ (no estimation).
Writes PNG and PDF of each figure, and each panel as a separate 300-dpi CMYK TIFF (journal format).
Usage: uv run paper/make_figures.py [output_dir]     (default: paper/build/figures)
The figures use the Liberation Sans font; matplotlib falls back to another font if it is not installed."""
# /// script
# requires-python = ">=3.11"
# dependencies = ["matplotlib>=3.8", "pillow>=10"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
import csv, sys
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "paper/build/figures"; OUT.mkdir(parents=True, exist_ok=True)
RAW, COR = "#f47230", "#257de0"; MEAS, CONV = "#3d3d3d", "#8a5cd1"; E2014 = "#1f9e74"
TXT, GRID = "#1f1f1f", "#e6e6e6"
ADULT, CHILD = "#257de0", "#f47230"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#9c9c9c", "font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "Arial", "DejaVu Sans"], "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8, "axes.titlesize": 9.5})
def base(ax):
    ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)

def save_panels(fig, axs, stem):
    """Save each panel as its own 300-dpi CMYK TIFF (CGH: separate files per panel)."""
    from PIL import Image
    import io
    fig.canvas.draw()
    for ax, letter in zip(axs, "ABC"):
        bb = ax.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.dpi_scale_trans.inverted()).padded(0.08)
        buf = io.BytesIO(); fig.savefig(buf, format="png", dpi=300, bbox_inches=bb); buf.seek(0)
        Image.open(buf).convert("CMYK").save(OUT / f"{stem}_{letter}.tif", dpi=(300, 300), compression="tiff_lzw")

def rd(p): return list(csv.DictReader(open(RES / p)))
YRS = list(range(1999, 2018, 2)); CYC = [f"{y}–{str(y+1)[2:]}" for y in YRS]

# ---------- Figure 1 ----------
fig, axs = plt.subplots(1, 3, figsize=(11, 3.6))
ax = axs[0]; base(ax)
for f, lab, c, m in (("02_platelet_means/platelet_summary_age20plus.csv", "Adults ≥20", ADULT, "o"),
                     ("02_platelet_means/platelet_summary_age6to19.csv", "Children 6–19", CHILD, "s")):
    d = {int(r["year"]): float(r["weighted_mean"]) for r in rd(f)}
    ax.plot(range(10), [d[y] for y in YRS], color=c, marker=m, lw=2, ms=5, label=lab, markeredgecolor="white")
ax.axvline(4.5, color="#9c9c9c", ls=":", lw=1)
ax.set_xticks(range(10), CYC, rotation=60, fontsize=8); ax.set_ylabel("Weighted mean platelets (×10⁹/L)")
ax.legend(frameon=False, fontsize=8.5); ax.set_title("A  Platelet count by cycle", loc="left", fontsize=9.5)
ax = axs[1]; base(ax); ax.axhline(0, color="#6b6b6b", lw=0.8)
for grp, lab, c, m, off in (("age20plus", "Adults", ADULT, "o", -0.12), ("age6to19", "Children", CHILD, "s", 0.12)):
    rows = [r for r in rd("15_cycle_boundaries/boundary_steps.csv") if r["model"] == "age_sex" and r["age_group"] == grp]
    rows.sort(key=lambda r: int(r["earlier_year"]))
    est = [float(r["pct_change"]) for r in rows]; lo = [float(r["ci_lower_pct"]) for r in rows]; hi = [float(r["ci_upper_pct"]) for r in rows]
    x = [i + off for i in range(len(rows))]
    ax.errorbar(x, est, yerr=[[e-l for e, l in zip(est, lo)], [h-e for e, h in zip(est, hi)]], fmt=m, color=c, ms=5, elinewidth=1.1, label=lab, markeredgecolor="white")
ax.set_xticks(range(9), [f"{CYC[i]} → {CYC[i+1]}" for i in range(9)], rotation=60, ha="right", rotation_mode="anchor", fontsize=8)
ax.set_ylabel("Change at boundary, % (age/sex adjusted)"); ax.legend(frameon=False, fontsize=8.5, loc="lower right")
ax.set_title("B  Change at each cycle boundary", loc="left", fontsize=9.5)
ax = axs[2]; base(ax)
for grp, lab, c, m in (("age20plus", "Adults ≥20", ADULT, "o"), ("age6to19", "Children 6–19", CHILD, "s")):
    d = {}
    for line in open(RES / "07_cbc_controls/cycle_means.csv"):
        p = line.strip().split(",")
        if len(p) > 6 and p[0] == grp and p[1] == "MPV": d[int(p[2])] = float(p[6])
    ax.plot(range(10), [d[y] for y in YRS], color=c, marker=m, lw=2, ms=5, label=lab, markeredgecolor="white")
for x, t, side in ((3.5, "HMX\n2007", -1), (6.0, "DxH\n2012", 1)):
    ax.axvline(x, color="#9c9c9c", ls="--", lw=1); ax.text(x + 0.08 * side, 0.97 if side < 0 else 0.03, t, transform=ax.get_xaxis_transform(), fontsize=8, ha="right" if side < 0 else "left", va="top" if side < 0 else "bottom", color="#6b6b6b")
ax.axvline(4.5, color="#9c9c9c", ls=":", lw=1)
ax.set_xticks(range(10), CYC, rotation=60, fontsize=8); ax.set_ylabel("Weighted mean MPV (fL)")
ax.legend(frameon=False, fontsize=8.5, loc="lower left"); ax.set_title("C  Mean platelet volume", loc="left", fontsize=9.5)
fig.text(0.5, 0.005, "Dotted line: 2007–08 → 2009–10 boundary. Dashed lines: documented analyzer changes (CDC documentation).", ha="center", fontsize=8, color="#6b6b6b")
fig.tight_layout(rect=(0, 0.03, 1, 1))
for e in ("png", "pdf"): fig.savefig(OUT / f"figure1_platelet_step.{e}", dpi=300)
save_panels(fig, axs, "figure1")
plt.close(fig)

# ---------- Figure 2 ----------
fig, axs = plt.subplots(1, 3, figsize=(14, 4.0))
def by_cycle(ax, rows, key, scen_lab, title, ylim, measured=None):
    base(ax); ax.axvline(4.5, color="#6b6b6b", ls=":", lw=1)
    for scen, lab, c, m, ls, off in scen_lab:
        d = {r["cycle"]: r for r in rows if key(r, scen, "bridged")}
        ks = [f"{y}-{y+1}" for y in YRS]
        est = [float(d[k]["prevalence_pct"]) for k in ks]; lo = [float(d[k]["ci_lower"]) for k in ks]; hi = [float(d[k]["ci_upper"]) for k in ks]
        ax.errorbar([i + off for i in range(10)], est, yerr=[[e-l for e, l in zip(est, lo)], [h-e for e, h in zip(est, hi)]], color=c, marker=m, ls=ls, lw=2, ms=5, elinewidth=1.1, label=lab, markeredgecolor="white")
        dm = {r["cycle"]: r for r in rows if key(r, scen, "measured")}
        ax.plot([9 + off], [float(dm["2017-2018"]["prevalence_pct"])], marker=m, ls="none", ms=5, mfc="white", mec=c, mew=1.3)
    ax.set_xticks(range(10), CYC, rotation=60, ha="right"); ax.set_ylim(*ylim)
    ax.set_ylabel("FIB-4 > 2.67, % (age-standardized)"); ax.legend(frameon=False, loc="upper left", fontsize=8)
    ax.set_title(title, loc="left", fontsize=9.5)
SL = (("none", "No rescaling", RAW, "o", "-", -0.08), ("boundary_86", "Boundary-based rescaling (×1.106 from 2009)", COR, "s", "--", 0.08))
by_cycle(axs[0], rd("20b_primary_age_capped/by_cycle.csv"), lambda r, s, ch: r["scenario"] == s and r["chemistry"] == ch, SL,
         "A  All adults ≥20, by cycle (age capped at 80)", (0, 5.2))
ser = {"none": "none", "boundary_86": "ref"}
by_cycle(axs[1], rd("20e_ages_35_65/by_cycle.csv"), lambda r, s, ch: r["series"] == f"{ch}_{ser[s]}", SL,
         "B  Adults aged 35–65, by cycle", (0, 5.2))
ax = axs[2]; base(ax); ax.axhline(0, color="#6b6b6b", lw=0.8)
for chem, lab, c, ls in (("bridged", "2017–18 AST/ALT chemistry-adjusted", CONV, "-"), ("measured", "AST/ALT as measured", MEAS, "--")):
    g = [r for r in rd(f"20b_primary_age_capped/grid_{chem}.csv")]
    x = [100*float(r["decline"]) for r in g]; e = [float(r["rescaled_change_pp"]) for r in g]
    lo = [float(r["rescaled_ci_lower"]) for r in g]; hi = [float(r["rescaled_ci_upper"]) for r in g]
    ax.fill_between(x, lo, hi, color=c, alpha=0.13, lw=0); ax.plot(x, e, color=c, ls=ls, lw=2, label=lab + " (to 2015–18)")
g = rd("20b_primary_age_capped/grid_to_2011_2014.csv")  # before the chemistry change: one curve
x = [100*float(r["decline"]) for r in g]; e = [float(r["rescaled_change_pp"]) for r in g]
lo = [float(r["rescaled_ci_lower"]) for r in g]; hi = [float(r["rescaled_ci_upper"]) for r in g]
ax.fill_between(x, lo, hi, color=E2014, alpha=0.13, lw=0); ax.plot(x, e, color=E2014, ls="-.", lw=2, label="To 2011–14, before the chemistry change")
for xv, txt in ((9.6, "observed 2009 fall (9.6%)"), (11.2, "full pre/post difference (11.2%)")):
    ax.axvline(xv, color="#9c9c9c", ls=":", lw=1); ax.text(xv - 0.12, 2.25, txt, ha="right", va="top", rotation=90, fontsize=7.5, color="#6b6b6b")
ax.set_xlim(0, 13); ax.set_xticks(range(0, 14, 2))
ax.set_xlabel("Assumed measurement-related platelet decline from 2009, %")
ax.set_ylabel("Remaining change from 1999–2002\n(percentage points)"); ax.legend(frameon=True, facecolor="white", edgecolor="none", framealpha=0.95, loc="lower left", fontsize=8, handlelength=3.5); ax.set_ylim(-0.3, 2.3)
ax.set_title("C  All adults: remaining rise by assumed decline", loc="left", fontsize=9.5)
fig.tight_layout()
for e in ("png", "pdf"): fig.savefig(OUT / f"figure2_fib4_all_adults.{e}", dpi=300)
save_panels(fig, axs, "figure2")
plt.close(fig)
print("ok")
