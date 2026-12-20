#!/usr/bin/env python3
"""Phase 4 Track 1 close-out Step 3: audit pooled >=90%-intact stretches with inner-30% pi_within/bp > 4e-4.
Checks annotations (segdups, gaps, repeats, RefSeq genes, 1000G SV), GQ/DP/missingness, carrier het patterns,
positional mismatch profiles (edge truncation vs internal patches vs uniform), and carrier subgroups. 0 MB download."""
import sys, json, csv, numpy as np
sys.path.insert(0, ".")
from real_ge90 import *
from annot_audit import audit

r = json.load(open("real_ge90_results.json"))
NB = 20

def subgroup_analysis(P, names, pops):
    """Classify carriers by heterozygosity pattern and pairwise structure. P: carriers x sites dosage/2."""
    n = len(names)
    M = pair_matrix(P, list(range(n)))
    het = np.array([np.nanmean(np.isclose(P[a], 0.5)) for a in range(n)])
    return M, het

rows_out = []
detail = {}
for d in all_stretches():
    x = r[d["id"]]
    if not x["derive_ok"] or not x["ge90"]["kept"]: continue
    i30 = x["ge90"].get("inner30_pi_within_bp", np.nan)
    if not (i30 > 4e-4): continue
    sid = d["id"]; I = stretch_info(d); keep = x["ge90"]["kept_idx"]
    pos = d["pos"]; s, e = d["s38"], d["e38"]; L = e - s
    rows = np.where((pos >= s) & (pos <= e))[0]
    non = np.where(I["st"] == "non_carrier")[0]
    names = [str(d["samples"][i]) for i in keep]; pops = [str(d["pops"][i]) for i in keep]
    G = d["G"][np.ix_(rows, keep)].astype(float); Gm = G < 0; G[Gm] = np.nan
    P = (G / 2.0).T
    M, het = subgroup_analysis(P, names, pops)
    binid = np.minimum(((pos[rows] - s) / (L / NB)).astype(int), NB - 1)
    # pairwise diff profile across bins (mean over carrier pairs)
    prof = []
    for b in range(NB):
        m = binid == b; vals = []
        for a in range(len(keep)):
            for c in range(a + 1, len(keep)):
                xa, xb = P[a][m], P[c][m]; ok = ~(np.isnan(xa) | np.isnan(xb))
                if ok.sum(): vals.append(np.mean(xa[ok] * (1 - xb[ok]) + xb[ok] * (1 - xa[ok])))
        prof.append(float(np.mean(vals)) if vals else np.nan)
    prof = np.array(prof)
    # edge truncation check on defining sites: carriers with <50% hom-deep defining sites in first/last 10% bins
    deep = I["deep"]; dpos = pos[I["def_rows"]]
    edge_trunc = []
    for i in keep:
        for lab, m in (("left", dpos < s + 0.1 * L), ("right", dpos > e - 0.1 * L)):
            mm = m & (deep[:, i] >= 0)
            if mm.sum() >= 3 and (deep[mm, i] == 2).mean() < 0.5:
                edge_trunc.append(f"{d['samples'][i]}:{lab}")
    # internal patch structure: per-pair, bins where pair differs strongly
    # QC
    gq = d["GQ"][np.ix_(rows, keep)]; gq = gq[gq >= 0]
    dp_c = d["DP"][np.ix_(rows, keep)].astype(float); dp_n = d["DP"][np.ix_(rows, non)].astype(float)
    dp_ratio_bins = []
    for k, i in enumerate(keep):
        rr = []
        for b in range(10):
            lo = s + b * L / 10; hi = s + (b + 1) * L / 10
            rb = np.where((pos >= lo) & (pos < hi))[0]
            a = d["DP"][rb, i].astype(float); a = a[a >= 0]; c = d["DP"][np.ix_(rb, non)].astype(float); c = c[c >= 0]
            rr.append(np.median(a) / np.median(c) if len(a) and len(c) and np.median(c) > 0 else np.nan)
        dp_ratio_bins.append(rr)
    dp_ratio_bins = np.array(dp_ratio_bins)
    miss_c = float(Gm.mean()); miss_n = float((d["G"][np.ix_(rows, non)] < 0).mean())
    pass_frac = float(np.mean(d["filt"][rows] == "PASS"))
    # shared het sites
    hetc = (d["G"][np.ix_(rows, keep)] == 1)
    hetcount = hetc.sum(axis=1)
    shared_het_sites = int((hetcount >= max(2, len(keep) // 3)).sum())
    # subgroups by clustering on full-stretch distances
    from scipy.cluster import hierarchy
    from scipy.spatial.distance import squareform
    groups = None
    if len(keep) >= 3 and not np.isnan(M).all():
        Mf = np.nan_to_num(M, nan=float(np.nanmean(M)))
        Z = hierarchy.linkage(squareform(Mf, checks=False), method="average")
        lab = hierarchy.fcluster(Z, 3, criterion="maxclust")
        groups = {names[k]: int(lab[k]) for k in range(len(keep))}
    pw = M[np.triu_indices(len(keep), 1)] if len(keep) > 1 else np.array([np.nan])
    ann = audit(sid)
    # fraction of pairwise divergence located in top-3 bins
    psort = np.sort(np.nan_to_num(prof))[::-1]
    conc = float(psort[:3].sum() / np.nansum(prof)) if np.nansum(prof) > 0 else np.nan
    rec = {"id": sid, "source": x["source"], "hg19": ann["hg19"], "n_hom_old70": x["ge70"]["n_hom_old"], "n_intact90": len(keep),
           "inner30_pi_within_bp": i30, "full_pi_within_bp": x["ge90"]["full_pi_within_bp"],
           "carriers": ";".join(f"{n}({p},{I['carriers'][i]['intact']:.2f})" for n, p, i in zip(names, pops, keep)),
           "segdup_frac": ann["segdup_frac"], "segdup_bp_flank25kb": ann["segdup_bp_flank25kb"], "gap_bp": ann["gap_bp"],
           "simpleRepeat_frac": ann["simpleRepeat_frac"], "genes": ",".join(ann["genes"]) or "intergenic",
           "sv_overlapping": ";".join(ann["sv_overlapping"]), "n_sv_overlapping": len(ann["sv_overlapping"]),
           "mean_GQ_carriers": float(np.mean(gq)), "missing_frac_carriers": miss_c, "missing_frac_noncarriers": miss_n,
           "min_DP_ratio_bin": float(np.nanmin(dp_ratio_bins)), "max_DP_ratio_bin": float(np.nanmax(dp_ratio_bins)),
           "carriers_DP_ratio_lt_0.6": ";".join(names[k] for k in range(len(keep)) if np.nanmin(dp_ratio_bins[k]) < 0.6),
           "carriers_DP_ratio_gt_1.35": ";".join(names[k] for k in range(len(keep)) if np.nanmedian(dp_ratio_bins[k]) > 1.35),
           "pass_frac_sites": pass_frac,
           "carrier_het_rate": float(np.nanmean(het)), "shared_het_sites": shared_het_sites,
           "edge_truncated_carriers": ";".join(edge_trunc),
           "pair_diff_profile_20bins_x100": " ".join("%.1f" % (v * 100) for v in prof),
           "divergence_concentration_top3bins": conc,
           "min_pair_full": float(np.nanmin(pw)), "median_pair_full": float(np.nanmedian(pw)), "max_pair_full": float(np.nanmax(pw)),
           "silhouette_inner30": (x["ge90"].get("gene") or {}).get("silhouette_k2"),
           "cluster_sizes_inner30": (x["ge90"].get("gene") or {}).get("cluster_sizes"),
           "k3_groups_full": json.dumps(groups) if groups else ""}
    rows_out.append(rec)
    detail[sid] = {**rec, "pairwise_full_persite": [[names[a], names[b], float(M[a, b])] for a in range(len(keep)) for b in range(a + 1, len(keep))],
                   "carrier_het_rate_each": {names[k]: float(het[k]) for k in range(len(keep))},
                   "dp_ratio_bins": {names[k]: [float(v) for v in dp_ratio_bins[k]] for k in range(len(keep))},
                   "annotation": ann}

cols = list(rows_out[0].keys())
with open("outlier_audit.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(rows_out)
json.dump(detail, open("outlier_audit.json", "w"), indent=1, default=float)
for o in rows_out:
    print(o["id"], o["source"], "n", o["n_intact90"], "i30 %.2f" % (o["inner30_pi_within_bp"] * 1e4), "segdup", o["segdup_frac"],
          "GQ %.0f" % o["mean_GQ_carriers"], "miss %.3f/%.3f" % (o["missing_frac_carriers"], o["missing_frac_noncarriers"]),
          "DPr %.2f-%.2f" % (o["min_DP_ratio_bin"], o["max_DP_ratio_bin"]), "lowDP:", o["carriers_DP_ratio_lt_0.6"], "highDP:", o["carriers_DP_ratio_gt_1.35"],
          "het %.3f" % o["carrier_het_rate"], "sharedHet", o["shared_het_sites"], "edge:", o["edge_truncated_carriers"], "conc %.2f" % o["divergence_concentration_top3bins"],
          "pairs %.3f/%.3f/%.3f" % (o["min_pair_full"], o["median_pair_full"], o["max_pair_full"]))
    print("    prof", o["pair_diff_profile_20bins_x100"])
