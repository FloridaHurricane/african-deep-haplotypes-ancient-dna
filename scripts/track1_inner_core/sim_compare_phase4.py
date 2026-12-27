#!/usr/bin/env python3
"""Compare Phase 4 simulations with real inner-core curves (all 28 stretches, and intact-carrier subset)."""
import json, pickle, glob
import numpy as np
from scipy import stats

OUT = "/workspace/ghost-dna/phase4/track1_inner_core"
sim = {}
for f in glob.glob(f"{OUT}/sim_out/sim_*.pkl"):
    sim.update(pickle.load(open(f, "rb")))
curve = json.load(open(f"{OUT}/inner_core_curve.json"))["per_stretch"]
integ = {r["id"]: r for r in json.load(open(f"{OUT}/carrier_integrity_diagnostic.json"))["per_stretch"]}
gene = json.load(open(f"{OUT}/inner_core_genealogy.json"))["per_stretch"]
import pandas as pd
b = pd.read_csv("/workspace/ghost-dna/phase3/track_b_cm_and_chr1_22_blind.tsv", sep="\t")
ids = [c["id"] for c in curve]
real_cm = b[(b.set == "HGDP_intact_50") & b.id.isin(ids)].cM.values
TAGS = ["full", "inner60", "inner40", "inner30", "inner20", "central20kb", "central10kb"]

def real_vals(tag, subset):
    return np.array([c[f"{tag}_pi_within_bp"] for c in curve if c["id"] in subset and f"{tag}_pi_within_bp" in c and not np.isnan(c[f"{tag}_pi_within_bp"])])
def real_vals_key(tag, key, subset):
    return np.array([c[f"{tag}_{key}"] for c in curve if c["id"] in subset and f"{tag}_{key}" in c and not np.isnan(c[f"{tag}_{key}"])])

all_ids = set(ids)
intact_ids = set(i for i in ids if integ[i]["all_intact_ge90"])
nonintact_ids = all_ids - intact_ids

report = {"real": {}, "models": {}}
for name, subset in (("all28", all_ids), ("intact14", intact_ids), ("partial14", nonintact_ids)):
    report["real"][name] = {}
    for tag in TAGS:
        v = real_vals(tag, subset)
        if len(v) == 0: continue
        report["real"][name][tag] = {"n": len(v), "median_pi_within_bp": float(np.median(v)),
                                     "median_dxy_bp": float(np.median(real_vals_key(tag, "dxy_bp", subset))),
                                     "median_pi_over_dxy": float(np.median(real_vals_key(tag, "pi_over_dxy", subset)))}
report["real"]["cM_median_28"] = float(np.median(real_cm))
report["real"]["cM_median_intact14"] = float(np.median(b[(b.set == "HGDP_intact_50") & b.id.isin(intact_ids)].cM.values))

for m, blocks in sim.items():
    H = [x for x in blocks if x["modeH"]]
    S = {"n_blocks": len(blocks), "n_modeH": len(H)}
    for tag in TAGS:
        v = np.array([x[tag]["pi_within_bp"] for x in H if tag in x and x[tag] and not np.isnan(x[tag].get("pi_within_bp", np.nan))])
        dx = np.array([x[tag]["dxy_bp"] for x in H if tag in x and x[tag] and not np.isnan(x[tag].get("dxy_bp", np.nan))])
        pr = np.array([x[tag]["pi_over_dxy"] for x in H if tag in x and x[tag] and not np.isnan(x[tag].get("pi_over_dxy", np.nan))])
        if len(v) == 0: continue
        e = {"n": len(v), "median_pi_within_bp": float(np.median(v)), "median_dxy_bp": float(np.median(dx)),
             "median_pi_over_dxy": float(np.median(pr)), "pi_bp_over_dxy_bp_ratio_of_medians": float(np.median(v) / np.median(dx))}
        for name, subset in (("all28", all_ids), ("intact14", intact_ids)):
            rv = real_vals(tag, subset)
            if len(rv):
                e[f"MW_vs_real_{name}_p"] = float(stats.mannwhitneyu(rv, v).pvalue)
                e[f"real_{name}_median_over_sim"] = float(np.median(rv) / np.median(v))
        S[tag] = e
    cm = np.array([x["cM"] for x in blocks])
    S["cM_median_all_detected"] = float(np.median(cm))
    S["kb_median_all_detected"] = float(np.median([x["kb"] for x in blocks]))
    S["cM_KS_vs_real28_p"] = float(stats.ks_2samp(real_cm, cm).pvalue)
    S["cM_MW_vs_real28_p"] = float(stats.mannwhitneyu(real_cm, cm).pvalue)
    S["frac_blocks_cM_ge_real_median"] = float(np.mean(cm >= np.median(real_cm)))
    g = [x["inner30_genealogy"] for x in H if x.get("inner30_genealogy")]
    if g:
        S["inner30_genealogy"] = {"n": len(g),
            "between_over_within_median": float(np.nanmedian([q["between_over_within"] for q in g])),
            "silhouette_k2_median": float(np.nanmedian([q["silhouette_k2"] for q in g])),
            "deepest_over_second_median": float(np.nanmedian([q["deepest_over_second"] for q in g]))}
    sy = [x["inner30_san_vs_yor_bp"] for x in H if "inner30_san_vs_yor_bp" in x]
    if sy: S["inner30_san_vs_yor_bp_median"] = float(np.median(sy)); S["inner30_san_vs_yor_n"] = len(sy)
    report["models"][m] = S

# real genealogy summary
for tag in ("inner30", "inner20"):
    per = gene[tag]
    report["real"][f"genealogy_{tag}"] = {"n": len(per),
        "between_over_within_median": float(np.nanmedian([r["split"].get("between_over_within", np.nan) for r in per])),
        "silhouette_k2_median": float(np.nanmedian([r["split"].get("silhouette_k2", np.nan) for r in per])),
        "deepest_over_second_median": float(np.nanmedian([r["split"].get("deepest_over_second", np.nan) for r in per]))}
    pi = [r for r in per if integ[r["id"]]["all_intact_ge90"]]
    report["real"][f"genealogy_{tag}_intact_only"] = {"n": len(pi), "ids": [r["id"] for r in pi],
        "between_over_within_median": float(np.nanmedian([r["split"].get("between_over_within", np.nan) for r in pi])) if pi else None,
        "silhouette_k2_median": float(np.nanmedian([r["split"].get("silhouette_k2", np.nan) for r in pi])) if pi else None}

json.dump(report, open(f"{OUT}/sim_showdown_phase4_comparison.json", "w"), indent=1, default=float)

print("REAL")
for name in ("all28", "intact14", "partial14"):
    print(name, " | ".join(f"{t}: {report['real'][name][t]['median_pi_within_bp']*1e4:.2f}/{report['real'][name][t]['median_dxy_bp']*1e3:.2f}" for t in TAGS if t in report['real'][name]))
print("real cM median 28", report["real"]["cM_median_28"], "intact", report["real"]["cM_median_intact14"])
for tag in ("inner30", "inner20"):
    print(tag, report["real"][f"genealogy_{tag}"], report["real"][f"genealogy_{tag}_intact_only"])
print("\nMODELS (pi_within_bp x1e-4 / dxy_bp x1e-3)")
for m, S in report["models"].items():
    print(f"== {m}: blocks {S['n_blocks']} modeH {S['n_modeH']} cM med {S['cM_median_all_detected']:.5f} KS {S['cM_KS_vs_real28_p']:.3g} MW {S['cM_MW_vs_real28_p']:.3g}")
    for t in TAGS:
        if t in S:
            e = S[t]
            print(f"   {t:12s} n={e['n']:4d} pi={e['median_pi_within_bp']*1e4:5.2f} dxy={e['median_dxy_bp']*1e3:5.2f} pi/dxy={e['median_pi_over_dxy']:.3f} | real28/sim={e.get('real_all28_median_over_sim', np.nan):4.2f} MW={e.get('MW_vs_real_all28_p', np.nan):.3g} | intact/sim={e.get('real_intact14_median_over_sim', np.nan):4.2f} MW={e.get('MW_vs_real_intact14_p', np.nan):.3g}")
    print("   genealogy", S.get("inner30_genealogy"), "san_vs_yor", S.get("inner30_san_vs_yor_bp_median"))
