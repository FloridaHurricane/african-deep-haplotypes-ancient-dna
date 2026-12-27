#!/usr/bin/env python3
"""Phase 4 Track 1, part 1: deeper inner-core trimming curve on the 28 homozygous-carrier stretches.
Windows: full (100%), inner 60/40/30/20%, central 20 kb, central 10 kb. Carrier labels fixed from the
full stretch (Round 4 primary definition). Also: re-called labels inside each window, PASS-only,
high-quality genotypes (carrier+non-carrier GQ>=20 and DP>=10), segdup overlap, edge-vs-core bins."""
import json, gzip, csv
import numpy as np
from scipy import stats
from inner_core_common import *

OUT = "/workspace/ghost-dna/phase4/track1_inner_core"
TAGS = ["full", "inner60", "inner40", "inner30", "inner20", "central20kb", "central10kb"]

# ---- segdups (UCSC genomicSuperDups, GRCh38) ----
SD = {}
with gzip.open("/workspace/ghost-dna/phase2/paper2_checks/annotations/genomicSuperDups.txt.gz", "rt") as f:
    for ln in f:
        p = ln.rstrip("\n").split("\t")
        SD.setdefault(p[1], []).append((int(p[2]), int(p[3])))

def sd_overlap_frac(ch, lo, hi):
    iv = sorted((max(lo, a), min(hi, b)) for a, b in SD.get("chr" + ch, []) if a < hi and b > lo)
    cov, cur_s, cur_e = 0, None, None
    for a, b in iv:
        if cur_e is None or a > cur_e:
            if cur_e is not None: cov += cur_e - cur_s
            cur_s, cur_e = a, b
        else: cur_e = max(cur_e, b)
    if cur_e is not None: cov += cur_e - cur_s
    return cov / (hi - lo)

def sd_distance(ch, lo, hi):
    best = np.inf
    for a, b in SD.get("chr" + ch, []):
        if a < hi and b > lo: return 0
        best = min(best, a - hi if a >= hi else lo - b)
    return best

def recall_status(d, sel):
    """Re-derive defining SNPs/carriers using only sites inside the window (same rules as full)."""
    dd = dict(d)
    pos = d["pos"]
    idx = np.where(sel)[0]
    if len(idx) == 0: return None
    dd2 = {"s38": int(pos[idx[0]]), "e38": int(pos[idx[-1]]), "pos": pos, "G": d["G"]}
    der = hc.derive(dd2)
    if der is None: return None
    st, *_ = hc.carrier_status(dd2, der)
    return st

rows = []
edge_bins_all = []
for k in range(28):
    d = load(k); der, st = labels(d); W = windows(d)
    L = d["e38"] - d["s38"]; c = (d["s38"] + d["e38"]) / 2
    hom = np.where(st == "hom_carrier")[0]
    row = {"id": d["id"], "ch": d["ch"], "s38": d["s38"], "e38": d["e38"], "span_bp": L,
           "n_hom_carriers": int(len(hom)), "hom_pops": ",".join(d["pops"][hom]),
           "both_HG_and_Yoruba_hom": bool(any(d["pops"][i] in HG for i in hom) and any(d["pops"][i] == "Yoruba" for i in hom))}
    for tag in TAGS:
        if tag not in W: continue
        sel, sp = W[tag]
        s = window_stats(d, st, sel, sp)
        for kk, v in s.items(): row[f"{tag}_{kk}"] = v
        # PASS only
        s2 = window_stats(d, st, sel & (d["filt"] == "PASS"), sp)
        row[f"{tag}_PASS_pi_within_bp"] = s2["pi_within_bp"]; row[f"{tag}_PASS_n_sites"] = s2["n_sites"]
        # high-quality genotypes: mask genotypes with GQ<20 or DP<10 among carriers & non-carriers
        dq = dict(d); Gq = d["G"].copy()
        bad = (d["GQ"] < 20) | (d["DP"] < 10)
        Gq[bad] = -1; dq["G"] = Gq
        s3 = window_stats(dq, st, sel, sp)
        row[f"{tag}_HQ_pi_within_bp"] = s3["pi_within_bp"]; row[f"{tag}_HQ_dxy_bp"] = s3["dxy_bp"]
        row[f"{tag}_HQ_masked_geno_frac"] = float(bad[sel][:, np.concatenate([hom, np.where(st == 'non_carrier')[0]])].mean()) if sel.sum() else np.nan
        # re-called labels
        st2 = recall_status(d, sel)
        if st2 is not None:
            h2 = np.where(st2 == "hom_carrier")[0]
            row[f"{tag}_recalled_n_hom"] = int(len(h2))
            row[f"{tag}_recalled_same_hom_set"] = bool(set(h2) == set(hom))
            if len(h2) >= 2:
                s4 = window_stats(d, st2, sel, sp)
                row[f"{tag}_recalled_pi_within_bp"] = s4["pi_within_bp"]; row[f"{tag}_recalled_dxy_bp"] = s4["dxy_bp"]
        else:
            row[f"{tag}_recalled_n_hom"] = 0
        # segdup overlap of the window
        t = None
        lo = d["pos"][sel].min() if sel.sum() else d["s38"]; hi = d["pos"][sel].max() if sel.sum() else d["e38"]
    # segdup for stretch and core windows by coordinate
    row["segdup_overlap_frac_full"] = sd_overlap_frac(d["ch"], d["s38"], d["e38"])
    row["segdup_overlap_frac_inner30"] = sd_overlap_frac(d["ch"], d["s38"] + 0.35 * L, d["e38"] - 0.35 * L)
    row["segdup_dist_bp_full"] = sd_distance(d["ch"], d["s38"], d["e38"])
    # edge-distance bins: distance from nearest stretch edge, as fraction of L (0 = edge, 0.5 = centre)
    pos = d["pos"]; inloc = (pos >= d["s38"]) & (pos <= d["e38"])
    rel = np.minimum(pos - d["s38"], d["e38"] - pos) / L
    for bi, (a, b) in enumerate([(0, 0.1), (0.1, 0.2), (0.2, 0.3), (0.3, 0.4), (0.4, 0.5)]):
        sel = inloc & (rel >= a) & (rel < b + (1e-9 if b == 0.5 else 0))
        s = window_stats(d, st, sel, 0.1 * L * 2 if True else 1)  # bin width = 2 x 0.1L (both ends)
        edge_bins_all.append({"id": d["id"], "bin": f"{a:.1f}-{b:.1f}", "n_sites": s["n_sites"],
                              "pi_within_bp": s["pi_within_bp"], "dxy_bp": s["dxy_bp"], "pi_within": s["pi_within"]})
    rows.append(row)

def med(vals):
    v = np.array([x for x in vals if x is not None and not (isinstance(x, float) and np.isnan(x))], float)
    return (float(np.median(v)), float(np.mean(v)), int(len(v))) if len(v) else (np.nan, np.nan, 0)

summary = {}
for tag in TAGS:
    sub = [r for r in rows if f"{tag}_pi_within_bp" in r]
    if not sub: continue
    S = {}
    for key in ("pi_within_bp", "dxy_bp", "pi_within", "dxy", "pi_over_dxy", "n_sites", "PASS_pi_within_bp", "HQ_pi_within_bp", "recalled_pi_within_bp"):
        vals = [r.get(f"{tag}_{key}", np.nan) for r in sub]
        m, a, n = med(vals)
        S[key] = {"median": m, "mean": a, "n": n}
    # ratio of medians
    S["pi_bp_over_dxy_bp_ratio_of_medians"] = S["pi_within_bp"]["median"] / S["dxy_bp"]["median"]
    S["pi_over_dxy_per_locus_median"] = S["pi_over_dxy"]["median"]
    # outlier exclusion: drop top 3 and top 5 loci by pi_within_bp in this window
    vals = sorted([(r[f"{tag}_pi_within_bp"], r["id"]) for r in sub if not np.isnan(r[f"{tag}_pi_within_bp"])], reverse=True)
    for topn in (3, 5):
        keep = [v for v, _ in vals[topn:]]
        S[f"pi_within_bp_excl_top{topn}"] = {"median": float(np.median(keep)), "mean": float(np.mean(keep)), "excluded": [i for _, i in vals[:topn]]}
    # loci >= n_hom 4
    ge4 = [r[f"{tag}_pi_within_bp"] for r in sub if r["n_hom_carriers"] >= 4]
    lt4 = [r[f"{tag}_pi_within_bp"] for r in sub if r["n_hom_carriers"] < 4]
    S["pi_within_bp_n_hom_ge4"] = {"median": float(np.median(ge4)), "mean": float(np.mean(ge4)), "n": len(ge4)}
    S["pi_within_bp_n_hom_lt4"] = {"median": float(np.median(lt4)), "mean": float(np.mean(lt4)), "n": len(lt4)}
    # pooled (site-weighted) pi_within_bp = sum(pi_within * n_sites) / sum(span)
    S["pi_within_bp_pooled"] = float(sum(r[f"{tag}_pi_within"] * r[f"{tag}_n_sites"] for r in sub if not np.isnan(r[f"{tag}_pi_within"])) / sum(r[f"{tag}_span_bp"] for r in sub))
    # recalled retention
    S["recalled_ge2_hom"] = int(sum(1 for r in sub if r.get(f"{tag}_recalled_n_hom", 0) >= 2))
    S["recalled_same_hom_set"] = int(sum(1 for r in sub if r.get(f"{tag}_recalled_same_hom_set", False)))
    summary[tag] = S

# paired tests vs full and vs inner40
paired = {}
for tag in ("inner30", "inner20", "central10kb"):
    ids = [r for r in rows if f"{tag}_pi_within_bp" in r and not np.isnan(r[f"{tag}_pi_within_bp"])]
    for ref in ("inner40", "inner60", "full"):
        a = np.array([r[f"{tag}_pi_within_bp"] for r in ids]); b = np.array([r[f"{ref}_pi_within_bp"] for r in ids])
        try: w = stats.wilcoxon(a, b)
        except ValueError: w = None
        paired[f"{tag}_vs_{ref}_pi_within_bp"] = {"n": len(ids), "median_a": float(np.median(a)), "median_b": float(np.median(b)),
                                                 "n_lower": int((a < b).sum()), "wilcoxon_p": float(w.pvalue) if w is not None else None}

# correlations of inner-core pi with diagnostics
diag = {}
for tag in ("inner30", "inner20", "central10kb"):
    sub = [r for r in rows if f"{tag}_pi_within_bp" in r and not np.isnan(r[f"{tag}_pi_within_bp"])]
    y = np.array([r[f"{tag}_pi_within_bp"] for r in sub])
    for x_name, xv in (("n_hom_carriers", [r["n_hom_carriers"] for r in sub]),
                       ("segdup_overlap_frac_inner30", [r["segdup_overlap_frac_inner30"] for r in sub]),
                       ("HQ_masked_geno_frac", [r[f"{tag}_HQ_masked_geno_frac"] for r in sub]),
                       ("dxy_bp", [r[f"{tag}_dxy_bp"] for r in sub]),
                       ("span_bp", [r["span_bp"] for r in sub])):
        rho, p = stats.spearmanr(y, np.array(xv, float))
        diag[f"{tag}_pi_within_bp_vs_{x_name}"] = {"spearman_rho": float(rho), "p": float(p), "n": len(sub)}

# per-locus table
keys = sorted(set(k for r in rows for k in r), key=lambda k: (k not in ("id",), k))
with open(f"{OUT}/inner_core_curve_per_stretch.tsv", "w") as f:
    f.write("\t".join(keys) + "\n")
    for r in rows: f.write("\t".join(str(r.get(k, "")) for k in keys) + "\n")
with open(f"{OUT}/edge_distance_bins_per_stretch.tsv", "w") as f:
    ks = ["id", "bin", "n_sites", "pi_within", "pi_within_bp", "dxy_bp"]
    f.write("\t".join(ks) + "\n")
    for r in edge_bins_all: f.write("\t".join(str(r[k]) for k in ks) + "\n")
bins_summary = {}
for b in sorted(set(r["bin"] for r in edge_bins_all)):
    v = [r["pi_within_bp"] for r in edge_bins_all if r["bin"] == b and not np.isnan(r["pi_within_bp"])]
    dd = [r["dxy_bp"] for r in edge_bins_all if r["bin"] == b and not np.isnan(r["dxy_bp"])]
    bins_summary[b] = {"pi_within_bp_median": float(np.median(v)), "pi_within_bp_mean": float(np.mean(v)),
                       "dxy_bp_median": float(np.median(dd)), "n": len(v)}

json.dump({"summary": summary, "paired_tests": paired, "diagnostics_correlations": diag, "edge_distance_bins": bins_summary,
           "per_stretch": rows, "notes": "Median across stretches is the Paper 3 / Round 4 reporting convention. HQ = genotypes with GQ<20 or DP<10 set missing. PASS = site FILTER PASS only."},
          open(f"{OUT}/inner_core_curve.json", "w"), indent=1, default=float)

print(f"{'window':12s} {'n':>3s} {'med pi_bp':>10s} {'mean pi_bp':>10s} {'med dxy_bp':>10s} {'pi/dxy rm':>9s} {'med-3':>10s} {'med-5':>10s} {'PASS':>10s} {'HQ':>10s} {'recalled':>10s} {'pooled':>10s}")
for tag, S in summary.items():
    print(f"{tag:12s} {S['pi_within_bp']['n']:3d} {S['pi_within_bp']['median']:.3e} {S['pi_within_bp']['mean']:.3e} {S['dxy_bp']['median']:.3e} {S['pi_bp_over_dxy_bp_ratio_of_medians']:.4f} {S['pi_within_bp_excl_top3']['median']:.3e} {S['pi_within_bp_excl_top5']['median']:.3e} {S['PASS_pi_within_bp']['median']:.3e} {S['HQ_pi_within_bp']['median']:.3e} {S['recalled_pi_within_bp']['median']:.3e} {S['pi_within_bp_pooled']:.3e}")
print(json.dumps(paired, indent=0))
print(json.dumps(diag, indent=0))
print(json.dumps(bins_summary, indent=0))
