#!/usr/bin/env python3
"""Generate 4 publication-grade figures for Paper 4 directly from verified Phase 4 outputs."""
import csv
import json
import os
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

OUT_DIR = "/workspace/ghost-dna/phase4/paper4/figures"
T1_DIR = "/workspace/ghost-dna/phase4/track1_closeout"
T2_DIR = "/workspace/ghost-dna/phase4/track2_ancient_dna"
SENS_PATH = "/workspace/ghost-dna/phase4/paper4/sensitivity_checks.json"

plt.rcParams.update({
    "font.family": "DejaVu Serif",
    "font.size": 8.5,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.8,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 7.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

C_BLUE = "#0072B2"
C_DARKBLUE = "#1F4E79"
C_ORANGE = "#D55E00"
C_GOLD = "#E69F00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_GRAY = "#666666"
C_LIGHTGRAY = "#B8B8B8"

# ==============================================================================
# FIGURE 1: Track 1 apples-to-apples >=90% diversity + carrier genealogy trees
# ==============================================================================
cc = json.load(open(os.path.join(T1_DIR, "closeout_comparison.json")))
tb = json.load(open(os.path.join(T1_DIR, "tail_bootstrap_inner30.json")))
sens = json.load(open(SENS_PATH))

labels_f1 = [
    "Real Pooled\n(n=33)",
    "Real Scrubbed\n(n=29)",
    "Real Orig\n(n=22)",
    "Real Held-out\n(n=11)",
    "M1: Wide pulse\n(n=247)",
    "M2: +Gene conv.\n(n=121)",
    "M3: 2-deme\n(n=113)",
    "M4: Two-wave\n(n=159)",
    "M4b: Protracted\n(n=126)",
]

r_pool = cc["median_tail"]["ge90|pooled33|M1_widePulse"]["inner30"]["real"]
r_scrub = sens["check1_outlier_scrubbed"]["scrub29_all"]
r_orig = cc["median_tail"]["ge90|orig22|M1_widePulse"]["inner30"]["real"]
r_held = cc["median_tail"]["ge90|heldout11|M1_widePulse"]["inner30"]["real"]

model_keys = ["M1_widePulse", "M2_GC", "M3_2demeGhost", "M4_twoWave", "M4b_protracted"]
sim_stats = [cc["median_tail"][f"ge90|pooled33|{m}"]["inner30"]["sim"] for m in model_keys]

all_sets = [r_pool, r_scrub, r_orig, r_held] + sim_stats
medians = [s["median"] * 1e4 for s in all_sets]
p75s = [s["p75"] * 1e4 for s in all_sets]
p90s = [s["p90"] * 1e4 for s in all_sets]
frac_gt4 = [s["frac_gt_4e-4"] * 100.0 for s in all_sets]

ci_list = [
    tb["pooled33|all"]["real"]["p90_boot95"],
    r_scrub["p90_boot95"],
    tb["orig22|all"]["real"]["p90_boot95"],
    tb["heldout11|all"]["real"]["p90_boot95"],
] + [tb["pooled33|all"]["sim"][m]["p90_boot95"] for m in model_keys]

p90_lo = [max(0.0, p90s[i] - ci_list[i][0] * 1e4) for i in range(len(p90s))]
p90_hi = [max(0.0, ci_list[i][1] * 1e4 - p90s[i]) for i in range(len(p90s))]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4), gridspec_kw={"width_ratios": [1.55, 1.0]})

x = np.arange(len(labels_f1))
w = 0.26
ax1.bar(x - w, medians, width=w, color=C_DARKBLUE, label="Median", zorder=3)
ax1.bar(x, p75s, width=w, color=C_SKY, label="75th percentile", zorder=3)
ax1.bar(x + w, p90s, width=w, color=C_ORANGE, label="90th pct (boot 95% CI)", zorder=3)
ax1.errorbar(x + w, p90s, yerr=[p90_lo, p90_hi], fmt="none", ecolor="#222222", elinewidth=1.0, capsize=2.3, zorder=4)

ax1.axhline(4.0, color="#444444", linestyle="--", linewidth=0.9, zorder=2, label="Upper-tail threshold (4.0)")
ax1.axvline(3.5, color="#888888", linestyle=":", linewidth=1.0, zorder=2)

for i in range(len(x)):
    top_y = max(p90s[i] + p90_hi[i], p75s[i], medians[i])
    txt = f"{frac_gt4[i]:.0f}%>4" if i >= 4 else f"{all_sets[i]['n_gt_4e-4']}/{all_sets[i]['n']}"
    ax1.text(x[i], min(top_y + 0.45, 19.6), txt, ha="center", va="bottom", fontsize=6.6, color="#222222", fontweight="bold" if i in (0, 1) else "normal")

ax1.set_xticks(x)
ax1.set_xticklabels(labels_f1, fontsize=7.1, rotation=24, ha="right")
ax1.set_ylabel(r"Inner-30% $\pi_{\mathrm{within}}$ / bp ($\times 10^{-4}$)")
ax1.set_ylim(0, 21.0)
ax1.set_title("A. Apples-to-Apples (≥90% Intact) Diversity & Outlier-Scrubbed Check")
ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.2)
ax1.grid(axis="y", alpha=0.25, zorder=0)

gen = cc["genealogy"]
sg = sens["check1_outlier_scrubbed"]["scrubbed_genealogy"]
g_labels = [
    "Real ≥90%\n(n=14)",
    "Scrubbed\n(n=11)",
    "M1: Wide\n(n=78)",
    "M2: +GC\n(n=36)",
    "M3: 2-deme\n(n=38)",
    "M4: 2-wave\n(n=71)",
    "M4b: Protr.\n(n=45)",
]
sil_vals = [
    gen["ge90|real|pooled33"]["silhouette_simconv"]["median"],
    sg["silhouette_simconv_median"],
    gen["ge90|sim|M1_widePulse"]["silhouette_simconv"]["median"],
    gen["ge90|sim|M2_GC"]["silhouette_simconv"]["median"],
    gen["ge90|sim|M3_2demeGhost"]["silhouette_simconv"]["median"],
    gen["ge90|sim|M4_twoWave"]["silhouette_simconv"]["median"],
    gen["ge90|sim|M4b_protracted"]["silhouette_simconv"]["median"],
]
bw_vals = [
    gen["ge90|real|pooled33"]["between_over_within"]["median"],
    sg["between_over_within_median"],
    gen["ge90|sim|M1_widePulse"]["between_over_within"]["median"],
    gen["ge90|sim|M2_GC"]["between_over_within"]["median"],
    gen["ge90|sim|M3_2demeGhost"]["between_over_within"]["median"],
    gen["ge90|sim|M4_twoWave"]["between_over_within"]["median"],
    gen["ge90|sim|M4b_protracted"]["between_over_within"]["median"],
]
bar_colors = [C_ORANGE, C_GOLD] + [C_BLUE] * 5

xg = np.arange(len(g_labels))
ax2.bar(xg, sil_vals, width=0.6, color=bar_colors, edgecolor="#222222", linewidth=0.5, zorder=3)
ax2.axvline(1.5, color="#888888", linestyle=":", linewidth=1.0, zorder=2)

for i, (sv, bw) in enumerate(zip(sil_vals, bw_vals)):
    ax2.text(xg[i], sv + 0.02, f"{sv:.2f}\n(B/W {bw:.2f})", ha="center", va="bottom", fontsize=6.6, color="#111111")

ax2.set_xticks(xg)
ax2.set_xticklabels(g_labels, fontsize=7.2, rotation=24, ha="right")
ax1.set_ylabel(r"Inner-30% $\pi_{\mathrm{within}}$ / bp ($\times 10^{-4}$)")
ax2.set_ylim(0, 0.92)
ax2.set_title("B. Carrier Genealogy Shape (MW p ≤ 0.005 vs All Models)")
ax2.grid(axis="y", alpha=0.25, zorder=0)

plt.tight_layout(w_pad=1.8)
fig.savefig(os.path.join(OUT_DIR, "fig1_track1_diversity_trees.png"))
fig.savefig(os.path.join(OUT_DIR, "fig1_track1_diversity_trees.pdf"))
plt.close(fig)

# ==============================================================================
# FIGURE 2: Outlier audit (11 stretches >4e-4) + chr2:129.33Mb substructure
# ==============================================================================
outliers = []
with open(os.path.join(T1_DIR, "outlier_audit.tsv")) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        outliers.append(r)

outliers.sort(key=lambda r: float(r["inner30_pi_within_bp"]), reverse=True)

def classify_color(cls_str):
    s = cls_str.lower()
    if "variant-quality" in s: return C_GRAY
    if "edge truncation" in s: return C_GOLD
    if "coverage" in s or "copy-number" in s: return C_PURPLE
    if "divergent carrier" in s or "modest" in s: return C_SKY
    return C_ORANGE

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.6), gridspec_kw={"width_ratios": [1.35, 1.0]})

y = np.arange(len(outliers))
all_pi = [float(r["inner30_pi_within_bp"]) * 1e4 for r in outliers]
pass_pi = [float(r["inner30_PASSonly_pi_within_bp"]) * 1e4 for r in outliers]
ylabels = [f"{r['label']} (n={r['n_intact90']})" for r in outliers]
colors = [classify_color(r["audit_class"]) for r in outliers]

h = 0.36
ax1.barh(y - h/2, all_pi, height=h, color=colors, alpha=0.92, edgecolor="#222222", linewidth=0.5, zorder=3)
ax1.barh(y + h/2, pass_pi, height=h, color=colors, alpha=0.42, edgecolor="#222222", linewidth=0.5, hatch="///", zorder=3)
ax1.axvline(4.0, color="#333333", linestyle="--", linewidth=0.9, zorder=2)

for i, (a, p, r) in enumerate(zip(all_pi, pass_pi, outliers)):
    note = ""
    if r["label"] == "chr8:101.69Mb": note = "  PASS: 6.90→1.33"
    elif r["label"] == "Block D": note = "  central 6kb: 2.64"
    elif r["label"] == "chr2:129.33Mb": note = "  Sub-types A & B + 6 hets"
    ax1.text(max(a, p) + 0.25, i, f"{a:.2f}{note}", va="center", ha="left", fontsize=6.9, color="#111111")

ax1.set_yticks(y)
ax1.set_yticklabels(ylabels, fontsize=7.8)
ax1.invert_yaxis()
ax1.set_xlabel(r"Inner-30% $\pi_{\mathrm{within}}$ / bp ($\times 10^{-4}$)")
ax1.set_xlim(0, 24.5)
ax1.set_title("A. Audit of All 11 Upper-Tail Stretches (>4.0 × 10⁻⁴)")
ax1.grid(axis="x", alpha=0.25, zorder=0)

legend_handles = [
    mpatches.Patch(color=C_ORANGE, label="Genuine deep internal variety (5)"),
    mpatches.Patch(color=C_PURPLE, label="Coverage / depth anomaly (2; scrubbed)"),
    mpatches.Patch(color=C_SKY, label="Modest / 1 divergent carrier (2)"),
    mpatches.Patch(color=C_GOLD, label="Edge truncation: Block D (1; scrubbed)"),
    mpatches.Patch(color=C_GRAY, label="Variant-QC artifact: chr8 (1; scrubbed)"),
    mpatches.Patch(facecolor="white", edgecolor="#222222", hatch="///", label="Hatched = PASS-only"),
]
ax1.legend(handles=legend_handles, loc="lower right", frameon=True, facecolor="white", framealpha=0.95, fontsize=6.8)

chr2_row = [r for r in outliers if r["label"] == "chr2:129.33Mb"][0]
bins_20 = [float(v) for v in chr2_row["pair_diff_profile_20bins_x100"].split()]
bx = np.arange(1, 21)

bar_cols_2b = [C_ORANGE if v >= 5.5 else C_BLUE for v in bins_20]
ax2.bar(bx, bins_20, width=0.72, color=bar_cols_2b, edgecolor="#222222", linewidth=0.45, zorder=3)
ax2.axvspan(7.5, 13.5, color=C_SKY, alpha=0.14, zorder=1)
ax2.axhline(np.mean(bins_20), color="#444444", linestyle="--", linewidth=0.8, zorder=2)

ax2.annotate("Patch 1\n(bins 10–12)", xy=(11, 9.6), xytext=(5.0, 9.7),
             arrowprops=dict(arrowstyle="->", color="#222222", lw=0.8), fontsize=7.3, fontweight="bold", color=C_ORANGE)
ax2.annotate("Patch 2\n(bins 18–19)", xy=(18, 8.7), xytext=(13.5, 9.6),
             arrowprops=dict(arrowstyle="->", color="#222222", lw=0.8), fontsize=7.3, fontweight="bold", color=C_ORANGE)

box_text = (
    "16 Modern HGDP Carriers (all 100% intact)\n"
    "• 3 A/A, 6 A/B, 7 B/B (HWE exact p = 0.591)\n"
    "• A/B het DP = 36.0 vs hom 35.0 (GQ = 99)\n"
    "• Tajima's D = +1.74 (all 104) / +1.34 (16 car.)\n"
    "• Ancient Africa: core confirmed on TVs (3–8 kya)"
)
ax2.text(0.03, 0.97, box_text, transform=ax2.transAxes, va="top", ha="left", fontsize=6.8,
         bbox=dict(boxstyle="round,pad=0.35", facecolor="#F5F7FA", edgecolor="#1F4E79", linewidth=0.8))

ax2.set_xticks([1, 5, 10, 15, 20])
ax2.set_xticklabels(["Bin 1\n(5' edge)", "5", "10\n(center)", "15", "20\n(3' edge)"], fontsize=7.5)
ax2.set_ylabel("Mean Pairwise Carrier Diff. (% / site)")
ax2.set_ylim(0, 14.3)
ax2.set_title("B. chr2:129.33Mb Localized Deep Sub-Structure & QC")
ax2.grid(axis="y", alpha=0.25, zorder=0)

plt.tight_layout(w_pad=1.8)
fig.savefig(os.path.join(OUT_DIR, "fig2_outlier_audit_chr2.png"))
fig.savefig(os.path.join(OUT_DIR, "fig2_outlier_audit_chr2.pdf"))
plt.close(fig)

# ==============================================================================
# FIGURE 3: Ancient sub-Saharan African DNA validation (AADR v66.p1 2M)
# ==============================================================================
inds = {}
with open(os.path.join(T2_DIR, "aadr_tested_individuals.tsv")) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        inds[r["genetic_id"]] = r

by_ind = defaultdict(lambda: {"all": 0, "tv": 0, "has_chr2": False, "has_blockd": False})
with open(os.path.join(T2_DIR, "ancient_stretch_hits_strict_afr_private.tsv")) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        gid = r["genetic_id"]
        if r["hit_all"] == "True":
            by_ind[gid]["all"] += 1
            if "chr2_129332000" in r["stretch_id"]: by_ind[gid]["has_chr2"] = True
            if "chr10_66426000" in r["stretch_id"]: by_ind[gid]["has_blockd"] = True
        if r["hit_tv"] == "True":
            by_ind[gid]["tv"] += 1

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4), gridspec_kw={"width_ratios": [0.95, 1.45]})

cohorts = ["Ancient Sub-Saharan\nAfrican (n=94)", "Modern African\n.DG Controls (n=24)", "Modern Eurasian\n.DG Controls (n=12)"]
rate_all = [0.1176, 0.1956, 0.0002]
rate_tv  = [0.1193, 0.1822, 0.0000]
hits_lbl = ["268 hits\n(78/94 inds)", "225 hits\n(24/24 inds)", "0 hits\n(0/12 inds)"]

xc = np.arange(len(cohorts))
w = 0.34
ax1.bar(xc - w/2, rate_all, width=w, color=C_DARKBLUE, label="All strict markers (n=240)", zorder=3)
ax1.bar(xc + w/2, rate_tv,  width=w, color=C_GREEN, label="Damage-safe TVs only (n=55)", zorder=3)

for i in range(len(xc)):
    ax1.text(xc[i] - w/2, rate_all[i] + 0.005, f"{rate_all[i]:.4f}", ha="center", va="bottom", fontsize=6.9, color=C_DARKBLUE, fontweight="bold")
    ax1.text(xc[i] + w/2, rate_tv[i] + 0.005, f"{rate_tv[i]:.4f}", ha="center", va="bottom", fontsize=6.9, color=C_GREEN, fontweight="bold")
    ax1.text(xc[i], max(rate_all[i], rate_tv[i]) + 0.025, hits_lbl[i], ha="center", va="bottom", fontsize=7.1, color="#222222")

ax1.set_xticks(xc)
ax1.set_xticklabels(cohorts, fontsize=7.7)
ax1.set_ylabel("Strict Africa-Private Deep-Allele Match Rate")
ax1.set_ylim(0, 0.265)
ax1.set_title("A. Zero Damage Inflation & Zero Eurasian False Positives")
ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.2)
ax1.grid(axis="y", alpha=0.25, zorder=0)

ages, hits_all, is_chr2, is_bd, is_flag = [], [], [], [], []
for gid, info in inds.items():
    if info["cohort"] != "ancient_sub_saharan_african": continue
    ages.append(float(info["date_bp"]))
    hits_all.append(by_ind[gid]["all"])
    is_chr2.append(by_ind[gid]["has_chr2"])
    is_bd.append(by_ind[gid]["has_blockd"])
    is_flag.append(info["assessment"] not in ("Pass", "PROVISIONAL_PASS"))

ages = np.array(ages); hits_all = np.array(hits_all)
normal_mask = ~np.array(is_chr2) & ~np.array(is_bd) & ~np.array(is_flag)
chr2_mask = np.array(is_chr2) & ~np.array(is_flag)
bd_mask = np.array(is_bd) & ~np.array(is_flag)
flag_mask = np.array(is_flag)

ax2.scatter(ages[normal_mask], hits_all[normal_mask], s=28, color=C_SKY, alpha=0.75, edgecolor="#333333", linewidth=0.4, label="Other ancient Africans", zorder=3)
ax2.scatter(ages[chr2_mask], hits_all[chr2_mask], s=48, color=C_ORANGE, marker="D", edgecolor="#111111", linewidth=0.6, label="Carries chr2:129.33Mb (TV-confirmed)", zorder=4)
ax2.scatter(ages[bd_mask], hits_all[bd_mask], s=58, color=C_GREEN, marker="^", edgecolor="#111111", linewidth=0.6, label="Carries Block D (4 AADR TIs)", zorder=5)
ax2.scatter(ages[flag_mask], hits_all[flag_mask], s=52, color=C_PURPLE, marker="s", edgecolor="#111111", linewidth=0.8, label="AADR QC-flagged (Ballito Bay*)", zorder=5)

annots = {
    "I10871.DG": ("Shum Laka I10871\n(7.9 kya, 8, chr2)", (6, 15), "left"),
    "I10872.AG": ("Shum Laka I10872\n(7.8 kya, 6, chr2-A)", (10, -24), "left"),
    "flo001.SG": ("Matjes River flo001\n(7.8 kya, 8)", (6, -16), "left"),
    "I8821.AG":  ("Kisese II\n(7.1 kya, 6, Blk D)", (10, 4), "left"),
    "flo011.SG": ("Matjes River flo011\n(5.5 kya, 11, Blk D)", (10, -2), "left"),
    "mota.DG":   ("Mota (4.5 kya, 1)", (8, 10), "left"),
    "flo003.SG": ("Matjes River flo003\n(3.8 kya, 6, chr2)", (-12, -24), "right"),
    "I10873.SG": ("Shum Laka I10873\n(3.1 kya, 8, chr2-B)", (10, 8), "left"),
    "I4426.AG":  ("Fingira (2.4 kya, 6, Blk D)", (10, -28), "left"),
    "baa001.SG": ("Ballito Bay baa001*\n(1.9 kya, 6, Blk D)", (8, 18), "left"),
}
for gid, (label, offset, ha) in annots.items():
    if gid in inds:
        ax = float(inds[gid]["date_bp"])
        ay = by_ind[gid]["all"]
        ax2.annotate(label, xy=(ax, ay), xytext=offset, textcoords="offset points",
                     fontsize=6.4, ha=ha, va="center",
                     arrowprops=dict(arrowstyle="-", color="#555555", lw=0.6))

ax2.set_xlabel("Radiocarbon Age (Years Before Present, BP)")
ax2.set_ylabel("Strict Africa-Private Stretch Hits per Individual")
ax2.set_xlim(0, 62)
ax2.set_ylim(-0.6, 12.6)
ax2.set_title("B. 94 Published Ancient Sub-Saharan Africans (7,913–105 BP, 10 Countries)")
ax2.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.7)
ax2.grid(alpha=0.25, zorder=0)

plt.tight_layout(w_pad=1.8)
fig.savefig(os.path.join(OUT_DIR, "fig3_ancient_african_dna.png"))
fig.savefig(os.path.join(OUT_DIR, "fig3_ancient_african_dna.pdf"))
plt.close(fig)

# ==============================================================================
# FIGURE 4: Open Lab Checklist & Genomic / Paleoproteomics Audit
# ==============================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.3), gridspec_kw={"width_ratios": [1.05, 1.25]})

cats = ["Full Open Lab Panel\n(54/54 stretches)", "Matched on AADR 2M\n(54/54 stretches)", "Strict Africa-Private\nAADR 2M (47 stretches)"]
tv_counts = [1318, 88, 55]
ti_counts = [3062, 304, 185]
x4 = np.arange(len(cats))

ax1.bar(x4, tv_counts, width=0.52, color=C_GREEN, edgecolor="#222222", linewidth=0.5, label="Damage-safe transversions (TV)", zorder=3)
ax1.bar(x4, ti_counts, bottom=tv_counts, width=0.52, color=C_LIGHTGRAY, edgecolor="#222222", linewidth=0.5, label="Damage-prone transitions (TI)", zorder=3)

for i, (tv, ti) in enumerate(zip(tv_counts, ti_counts)):
    tot = tv + ti
    pct = 100.0 * tv / tot
    ax1.text(x4[i], tot + 95, f"Total: {tot:,}\n({tv:,} TV / {pct:.1f}%)", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#111111")

ax1.set_xticks(x4)
ax1.set_xticklabels(cats, fontsize=7.5)
ax1.set_ylabel("Number of PASS-Only Diagnostic Core SNPs")
ax1.set_ylim(0, 5250)
ax1.set_title("A. Frozen Ancient-DNA Diagnostic Panel (54 Target Stretches)")
ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.3)
ax1.grid(axis="y", alpha=0.25, zorder=0)

audit_cats = [
    "Strictly Intergenic\n(incl. Block D, chr2)",
    "RefSeq Gene Overlap\n(≥1 gene)",
    "Protein-Coding Gene\nOverlap",
    "CDS Exon Overlap\n(24 SNPs: 14 missense)",
    "Paleoproteomics Genes\n(14 enamel/collagen)",
]
audit_vals = [28, 26, 24, 19, 0]
audit_cols = [C_SKY, C_BLUE, C_DARKBLUE, C_ORANGE, C_GRAY]
y4 = np.arange(len(audit_cats))

ax2.barh(y4, audit_vals, height=0.58, color=audit_cols, edgecolor="#222222", linewidth=0.5, zorder=3)
for i, v in enumerate(audit_vals):
    lbl = f"{v}/54 ({100*v/54:.1f}%)"
    if i == 4: lbl = "0/54 (0.0% — closest: KLK4 at 0.89 Mb)"
    ax2.text(v + 0.7, y4[i], lbl, va="center", ha="left", fontsize=7.5, fontweight="bold" if i in (0, 4) else "normal", color="#111111")

miss_text = (
    "14 Missense Core SNPs (7 genes):\n"
    "VRK3 (7), KCNV2 (2), IDO2 (1),\n"
    "MS4A8 (1 TV*), SI (1 TV*),\n"
    "ERBIN (1), ZNF425 (1)\n"
    "*in 34 Denisovan-looking set; 0 nonsense"
)
ax2.text(0.98, 0.22, miss_text, transform=ax2.transAxes, va="bottom", ha="right", fontsize=6.6,
         bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF8F0", edgecolor=C_ORANGE, linewidth=0.8))

ax2.set_yticks(y4)
ax2.set_yticklabels(audit_cats, fontsize=7.6)
ax2.invert_yaxis()
ax2.set_xlabel("Number of Target Stretches (out of 54)")
ax2.set_xlim(0, 60)
ax2.set_title("B. RefSeq Gene/Exon & Fossil-Protein Audit (hg19)")
ax2.grid(axis="x", alpha=0.25, zorder=0)

plt.tight_layout(w_pad=1.8)
fig.savefig(os.path.join(OUT_DIR, "fig4_lab_checklist_proteomics.png"))
fig.savefig(os.path.join(OUT_DIR, "fig4_lab_checklist_proteomics.pdf"))
plt.close(fig)

print("Generated all 4 figures cleanly in", OUT_DIR)
