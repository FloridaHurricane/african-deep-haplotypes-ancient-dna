#!/usr/bin/env python3
"""Phase 4 Track 1, part 2: inner-core pairwise distances and carrier family trees.
Each homozygous carrier contributes one distinct deep haplotype (its two copies are identical), so the
tree is built over homozygous-carrier individuals. Windows: inner 30% and inner 20% (fixed full-stretch labels).
Outputs pairwise matrices, UPGMA/NJ trees (Newick), 2-cluster split stats (gap, silhouette), HG vs Yoruba."""
import json, os
import numpy as np
from scipy import stats
from scipy.cluster import hierarchy
from scipy.spatial.distance import squareform
from inner_core_common import *

OUT = "/workspace/ghost-dna/phase4/track1_inner_core"
TREE_DIR = f"{OUT}/trees"; os.makedirs(TREE_DIR, exist_ok=True)
GEN, MU = 29.0, 1.74e-8

def upgma_newick(M, labels):
    Z = hierarchy.linkage(squareform(M, checks=False), method="average")
    n = len(labels); nodes = {i: labels[i] for i in range(n)}; height = {i: 0.0 for i in range(n)}
    for k, (a, b, h, _) in enumerate(Z):
        a, b = int(a), int(b); hh = h / 2
        nodes[n + k] = f"({nodes[a]}:{hh - height[a]:.6f},{nodes[b]}:{hh - height[b]:.6f})"
        height[n + k] = hh
    return nodes[2 * n - 2] + ";"

def nj_newick(M, labels):
    D = M.copy().astype(float); n0 = len(labels)
    nodes = {i: labels[i] for i in range(n0)}; active = list(range(n0)); nxt = n0
    while len(active) > 2:
        n = len(active)
        sub = D[np.ix_(active, active)]
        r = sub.sum(axis=1)
        Q = (n - 2) * sub - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        i, j = np.unravel_index(np.argmin(Q), Q.shape)
        a, b = active[i], active[j]
        dij = D[a, b]
        la = 0.5 * dij + (r[i] - r[j]) / (2 * (n - 2)); lb = dij - la
        la, lb = max(la, 0), max(lb, 0)
        new = nxt; nxt += 1
        nodes[new] = f"({nodes[a]}:{la:.6f},{nodes[b]}:{lb:.6f})"
        D = np.pad(D, ((0, 1), (0, 1)))
        for c in active:
            if c in (a, b): continue
            D[new, c] = D[c, new] = 0.5 * (D[a, c] + D[b, c] - dij)
        active = [c for c in active if c not in (a, b)] + [new]
    a, b = active
    return f"({nodes[a]}:{D[a, b] / 2:.6f},{nodes[b]}:{D[a, b] / 2:.6f});"

def silhouette2(M, lab):
    n = len(lab); s = []
    for i in range(n):
        same = [j for j in range(n) if j != i and lab[j] == lab[i]]
        other = [j for j in range(n) if lab[j] != lab[i]]
        if not same or not other: return np.nan
        a = np.mean([M[i, j] for j in same]); b = np.mean([M[i, j] for j in other])
        s.append((b - a) / max(a, b) if max(a, b) > 0 else 0)
    return float(np.mean(s))

def split_stats(M):
    """Best 2-cluster split by average-linkage cut; returns between/within ratio, silhouette, largest gap."""
    n = len(M)
    if n < 4: return {}
    Z = hierarchy.linkage(squareform(M, checks=False), method="average")
    lab = hierarchy.fcluster(Z, 2, criterion="maxclust")
    within, between = [], []
    for i in range(n):
        for j in range(i + 1, n):
            (within if lab[i] == lab[j] else between).append(M[i, j])
    sizes = sorted([int((lab == 1).sum()), int((lab == 2).sum())])
    pw = np.sort(M[np.triu_indices(n, 1)])
    gaps = np.diff(pw) if len(pw) > 1 else np.array([0.0])
    # cophenetic / tree structure: deepest split height vs next
    heights = np.sort(Z[:, 2])[::-1]
    return {"cluster_sizes": sizes, "labels": lab.tolist(),
            "mean_within": float(np.mean(within)) if within else np.nan,
            "mean_between": float(np.mean(between)) if between else np.nan,
            "between_over_within": float(np.mean(between) / np.mean(within)) if within and np.mean(within) > 0 else np.nan,
            "min_between": float(np.min(between)) if between else np.nan,
            "silhouette_k2": silhouette2(M, lab),
            "deepest_merge_height": float(heights[0]), "second_merge_height": float(heights[1]) if len(heights) > 1 else np.nan,
            "deepest_over_second": float(heights[0] / heights[1]) if len(heights) > 1 and heights[1] > 0 else np.nan,
            "max_gap_over_median_pairdist": float(gaps.max() / np.median(pw)) if np.median(pw) > 0 else np.nan}

results = {}
pair_rows = []
for tag in ("inner30", "inner20"):
    per = []
    for k in range(28):
        d = load(k); der, st = labels(d); W = windows(d)
        sel, sp = W[tag]
        hom = np.where(st == "hom_carrier")[0]
        if len(hom) < 4: continue
        G = d["G"][sel].astype(float); G[G < 0] = np.nan
        P = (G / 2.0).T
        M = pair_matrix(P, list(hom))
        pops = [str(d["pops"][i]) for i in hom]; samples = [str(d["samples"][i]) for i in hom]
        labs = [f"{samples[i]}|{pops[i]}" for i in range(len(hom))]
        n = len(hom)
        pw = M[np.triu_indices(n, 1)]
        # per-bp scaling: pairwise per-site diff * n_sites / window bp
        ns = int(sel.sum())
        scale = ns / sp
        ss = split_stats(M)
        hg = [i for i in range(n) if pops[i] in HG]; yo = [i for i in range(n) if pops[i] == "Yoruba"]
        agr = [i for i in range(n) if pops[i] not in HG]
        def pm(A, B):
            v = [M[i, j] for i in A for j in B if i != j]
            return float(np.mean(v)) if v else np.nan
        def wm(A):
            v = [M[i, j] for x, i in enumerate(A) for j in A[x + 1:]]
            return float(np.mean(v)) if v else np.nan
        hg_yo = pm(hg, yo); hg_hg = wm(hg); yo_yo = wm(yo); agr_agr = wm(agr); hg_agr = pm(hg, agr)
        # does the 2-cluster split separate HG from agriculturalists?
        split_hg = None
        if ss and hg and agr:
            lab = np.array(ss["labels"])
            # fraction of HG in the cluster that holds the majority of HG, vs agriculturalists in that cluster
            best = 0
            for c in (1, 2):
                inC_hg = sum(1 for i in hg if lab[i] == c); inC_ag = sum(1 for i in agr if lab[i] == c)
                # purity measure: accuracy of assigning cluster by group
            agree1 = sum(1 for i in hg if lab[i] == 1) + sum(1 for i in agr if lab[i] == 2)
            agree2 = sum(1 for i in hg if lab[i] == 2) + sum(1 for i in agr if lab[i] == 1)
            split_hg = max(agree1, agree2) / n
        rec = {"id": d["id"], "window": tag, "n_hom": n, "pops": pops, "samples": samples, "n_sites": ns, "window_bp": sp,
               "mean_pair_per_site": float(np.mean(pw)), "mean_pair_bp": float(np.mean(pw) * scale),
               "median_pair_bp": float(np.median(pw) * scale), "min_pair_bp": float(np.min(pw) * scale), "max_pair_bp": float(np.max(pw) * scale),
               "pair_bp_values": [float(x * scale) for x in pw],
               "tmrca_ka_from_mean_pair": float(np.mean(pw) * scale / (2 * MU) * GEN / 1000),
               "tmrca_ka_from_max_pair": float(np.max(pw) * scale / (2 * MU) * GEN / 1000),
               "n_hg": len(hg), "n_yoruba": len(yo), "n_agric": len(agr),
               "hg_vs_yor_bp": hg_yo * scale, "hg_vs_hg_bp": hg_hg * scale, "yor_vs_yor_bp": yo_yo * scale,
               "hg_vs_agric_bp": hg_agr * scale, "agric_vs_agric_bp": agr_agr * scale,
               "split": {kk: v for kk, v in ss.items() if kk != "labels"}, "split_labels": ss.get("labels"),
               "split_matches_HG_vs_agric_accuracy": split_hg}
        wi = ss.get("mean_within", np.nan)
        rec["hg_vs_yor_over_within_groups"] = (hg_yo / np.nanmean([hg_hg, yo_yo])) if (hg and yo and not np.isnan(hg_yo) and not np.isnan(np.nanmean([hg_hg, yo_yo])) and np.nanmean([hg_hg, yo_yo]) > 0) else np.nan
        per.append(rec)
        with open(f"{TREE_DIR}/{d['id']}_{tag}_upgma.nwk", "w") as f: f.write(upgma_newick(M, labs) + "\n")
        with open(f"{TREE_DIR}/{d['id']}_{tag}_nj.nwk", "w") as f: f.write(nj_newick(M, labs) + "\n")
        with open(f"{TREE_DIR}/{d['id']}_{tag}_pairwise.tsv", "w") as f:
            f.write("sample\tpop\t" + "\t".join(labs) + "\n")
            for i in range(n): f.write(f"{samples[i]}\t{pops[i]}\t" + "\t".join(f"{M[i, j]:.6f}" for j in range(n)) + "\n")
        for x in range(n):
            for y in range(x + 1, n):
                grp = lambda p: "HG" if p in HG else "AGR"
                pair_rows.append({"id": d["id"], "window": tag, "a": labs[x], "b": labs[y],
                                  "pair_type": "-".join(sorted([grp(pops[x]), grp(pops[y])])),
                                  "dist_per_site": float(M[x, y]), "dist_bp": float(M[x, y] * scale)})
    results[tag] = per

with open(f"{OUT}/inner_core_pairwise_pairs.tsv", "w") as f:
    ks = ["id", "window", "a", "b", "pair_type", "dist_per_site", "dist_bp"]
    f.write("\t".join(ks) + "\n")
    for r in pair_rows: f.write("\t".join(str(r[k]) for k in ks) + "\n")

summary = {}
for tag, per in results.items():
    S = {"n_stretches_ge4_hom": len(per)}
    S["mean_pair_bp_median_across_stretches"] = float(np.median([r["mean_pair_bp"] for r in per]))
    S["between_over_within_median"] = float(np.nanmedian([r["split"].get("between_over_within", np.nan) for r in per]))
    S["silhouette_k2_median"] = float(np.nanmedian([r["split"].get("silhouette_k2", np.nan) for r in per]))
    S["deepest_over_second_median"] = float(np.nanmedian([r["split"].get("deepest_over_second", np.nan) for r in per]))
    hy = [r for r in per if r["n_hg"] >= 1 and r["n_yoruba"] >= 1]
    S["n_stretches_with_HG_and_Yoruba_hom"] = len(hy)
    S["hg_vs_yor_bp_median"] = float(np.nanmedian([r["hg_vs_yor_bp"] for r in hy])) if hy else np.nan
    S["hg_vs_yor_over_within_groups_median"] = float(np.nanmedian([r["hg_vs_yor_over_within_groups"] for r in hy])) if hy else np.nan
    ha = [r for r in per if r["n_hg"] >= 1 and r["n_agric"] >= 1]
    S["n_stretches_with_HG_and_agric_hom"] = len(ha)
    S["hg_vs_agric_bp_median"] = float(np.nanmedian([r["hg_vs_agric_bp"] for r in ha])) if ha else np.nan
    S["split_HG_agric_accuracy_median"] = float(np.nanmedian([r["split_matches_HG_vs_agric_accuracy"] for r in ha if r["split_matches_HG_vs_agric_accuracy"] is not None])) if ha else np.nan
    # pooled pair-type distributions
    for pt in ("AGR-AGR", "AGR-HG", "HG-HG"):
        v = [r["dist_bp"] for r in pair_rows if r["window"] == tag and r["pair_type"] == pt]
        S[f"pairs_{pt}"] = {"n": len(v), "median_bp": float(np.median(v)) if v else np.nan, "mean_bp": float(np.mean(v)) if v else np.nan}
    a = [r["dist_bp"] for r in pair_rows if r["window"] == tag and r["pair_type"] == "AGR-HG"]
    b = [r["dist_bp"] for r in pair_rows if r["window"] == tag and r["pair_type"] != "AGR-HG"]
    if a and b:
        S["MW_AGR_HG_vs_within_group_pairs_p"] = float(stats.mannwhitneyu(a, b).pvalue)
    summary[tag] = S

json.dump({"summary": summary, "per_stretch": results,
           "notes": "Distances are per-bp expected differences between homozygous-carrier individuals' deep haplotypes. TMRCA ka = dist_bp / (2*mu) * 29 y, mu=1.74e-8 (Paper 3 calibration); assumes no gene conversion and constant rate."},
          open(f"{OUT}/inner_core_genealogy.json", "w"), indent=1, default=float)
print(json.dumps(summary, indent=1))
for tag, per in results.items():
    print("=====", tag)
    for r in per:
        sp = r["split"]
        print(f"{r['id']:34s} n={r['n_hom']:2d} HG={r['n_hg']} YOR={r['n_yoruba']} mean={r['mean_pair_bp']*1e4:5.2f}e-4 min={r['min_pair_bp']*1e4:5.2f} max={r['max_pair_bp']*1e4:5.2f} "
              f"sizes={sp.get('cluster_sizes')} b/w={sp.get('between_over_within', np.nan):5.2f} sil={sp.get('silhouette_k2', np.nan):5.2f} deep/2nd={sp.get('deepest_over_second', np.nan):4.2f} "
              f"HG~YOR={r['hg_vs_yor_bp']*1e4:5.2f} ratio={r['hg_vs_yor_over_within_groups']:4.2f} HGacc={r['split_matches_HG_vs_agric_accuracy']} pops={','.join(r['pops'])} TMRCA_mean={r['tmrca_ka_from_mean_pair']:.0f}ka")
        print("     clusters:", "".join(str(x) for x in r["split_labels"]))
