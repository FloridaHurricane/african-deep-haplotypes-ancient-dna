#!/usr/bin/env python3
"""Phase 4 Track 1 close-out, Steps 1-2 (real side): recompute per-stretch pi_within/bp and inner-30% family-tree
stats for the 28 original + 20 held-out stretches under the old >=70% and the carrier-level >=90% intact rules.
0 MB download."""
import json, csv, glob, sys
import numpy as np
from scipy.cluster import hierarchy
from scipy.spatial.distance import squareform
sys.path.insert(0, "/workspace/ghost-dna/phase4/track1_confirmation")
import inner_core_common as ic
from inner_core_common import labels, windows, window_stats, pair_matrix, HG

OUT = "/workspace/ghost-dna/phase4/track1_closeout"
TAGS = ["full", "inner60", "inner40", "inner30", "inner20", "central10kb"]

def load(path, source):
    z = np.load(path, allow_pickle=True); m = list(z["meta"])
    return {"id": str(m[0]), "ch": str(m[1]), "s38": int(m[2]), "e38": int(m[3]), "source": source, "path": path,
            "pos": z["pos"], "ref": z["ref"], "alt": z["alt"], "anc": z["anc"], "filt": z["filt"],
            "G": z["G"].astype(np.int16), "GQ": z["GQ"].astype(np.int32), "DP": z["DP"].astype(np.int32),
            "samples": z["samples"], "pops": z["pops"]}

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
    n = len(M)
    if n < 4: return {}
    if np.all(np.nan_to_num(M) == 0): return {"silhouette_k2": np.nan, "between_over_within": np.nan}
    Mf = np.nan_to_num(M, nan=float(np.nanmean(M)))
    Z = hierarchy.linkage(squareform(Mf, checks=False), method="average")
    lab = hierarchy.fcluster(Z, 2, criterion="maxclust")
    within, between = [], []
    for i in range(n):
        for j in range(i + 1, n):
            (within if lab[i] == lab[j] else between).append(M[i, j])
    sizes = sorted([int((lab == 1).sum()), int((lab == 2).sum())])
    return {"cluster_sizes": sizes, "labels": lab.tolist(),
            "between_over_within": float(np.nanmean(between) / np.nanmean(within)) if within and np.nanmean(within) > 0 else np.nan,
            "silhouette_k2": silhouette2(Mf, lab),
            "minor_cluster_size": sizes[0]}

def stretch_info(d):
    der = ic.hc.derive(d)
    if der is None: return None
    st, fc, fh, deep_all = ic.hc.carrier_status(d, der)
    hom = np.where(st == "hom_carrier")[0]; dr = der["def_rows"]
    deep = np.where(d["G"][dr] < 0, -1, np.where(der["deep_is_alt"][:, None], d["G"][dr], 2 - d["G"][dr]))
    info = {}
    for i in hom:
        v = deep[:, i]; ok = v >= 0
        info[int(i)] = {"intact": float((v[ok] == 2).mean()), "het": float((v[ok] == 1).mean())}
    return {"der": der, "st": st, "hom": hom, "carriers": info, "deep": deep, "def_rows": dr}

def rule_stats(d, I, thr):
    keep = [i for i, c in I["carriers"].items() if c["intact"] >= thr - 1e-12]
    out = {"n_hom_old": int(len(I["hom"])), "n_kept": len(keep), "kept": len(keep) >= 2, "kept_idx": keep}
    if len(keep) < 2: return out
    st2 = I["st"].copy()
    for i in I["hom"]:
        if i not in keep: st2[i] = "excluded_partial"
    W = windows(d)
    for tag in TAGS:
        if tag not in W: continue
        sel, sp = W[tag]
        s = window_stats(d, st2, sel, sp)
        out[f"{tag}_pi_within_bp"] = s["pi_within_bp"]; out[f"{tag}_dxy_bp"] = s["dxy_bp"]
    # genealogy inner30
    sel, sp = W["inner30"]
    if len(keep) >= 4:
        G = d["G"][sel].astype(float); G[G < 0] = np.nan
        P = (G / 2.0).T
        M = pair_matrix(P, list(keep))
        ns = int(sel.sum()); scale = ns / sp
        ss = split_stats(M)
        pops = [str(d["pops"][i]) for i in keep]
        hg = [k for k, p in enumerate(pops) if p in HG]; yo = [k for k, p in enumerate(pops) if p == "Yoruba"]
        def pm(A, B):
            v = [M[i, j] for i in A for j in B if i != j]; return float(np.nanmean(v)) if v else np.nan
        def wm(A):
            v = [M[i, j] for x, i in enumerate(A) for j in A[x + 1:]]; return float(np.nanmean(v)) if v else np.nan
        hy = pm(hg, yo)
        within_grp = [x for x in (wm(hg), wm(yo)) if not np.isnan(x)]
        n = len(keep); pw = M[np.triu_indices(n, 1)]
        out["gene"] = {"n": n, "pops": pops, "samples": [str(d["samples"][i]) for i in keep],
                       "mean_pair_bp": float(np.nanmean(pw) * scale), "min_pair_bp": float(np.nanmin(pw) * scale),
                       "max_pair_bp": float(np.nanmax(pw) * scale),
                       "pair_bp": [[int(a), int(b), float(M[a, b] * scale)] for a in range(n) for b in range(a + 1, n)],
                       "silhouette_k2": ss.get("silhouette_k2", np.nan), "between_over_within": ss.get("between_over_within", np.nan),
                       "cluster_sizes": ss.get("cluster_sizes"), "labels": ss.get("labels"),
                       "minor_cluster_size": ss.get("minor_cluster_size"),
                       "hg_vs_yor_bp": hy * scale if not np.isnan(hy) else np.nan,
                       "hg_vs_yor_over_within_groups": hy / np.mean(within_grp) if within_grp and np.mean(within_grp) > 0 else np.nan}
    return out

def all_stretches():
    L = [load(p, "original28") for p in sorted(glob.glob("/workspace/ghost-dna/phase4/track1_inner_core/compact_npz/locus_*.npz"))]
    L += [load(p, "heldout20") for p in sorted(glob.glob("/workspace/ghost-dna/phase4/track1_confirmation/heldout_npz/heldout_*.npz"))]
    return L

if __name__ == "__main__":
    res = {}
    rows = []
    for d in all_stretches():
        I = stretch_info(d)
        if I is None:
            res[d["id"]] = {"source": d["source"], "derive_ok": False}; continue
        r = {"source": d["source"], "derive_ok": True, "n_def": int(len(I["def_rows"])), "s38": d["s38"], "e38": d["e38"], "ch": d["ch"],
             "carriers": {str(d["samples"][i]): {**c, "pop": str(d["pops"][i])} for i, c in I["carriers"].items()}}
        for thr, name in ((0.70, "ge70"), (0.90, "ge90")):
            r[name] = rule_stats(d, I, thr)
        res[d["id"]] = r
    json.dump(res, open(f"{OUT}/real_ge90_results.json", "w"), indent=1, default=float)
    for sid, r in res.items():
        if not r["derive_ok"]: print(sid, "derive failed"); continue
        g = r["ge90"].get("gene", {}); g7 = r["ge70"].get("gene", {})
        print(f"{r['source']:10s} {sid:34s} old={r['ge70']['n_hom_old']:2d} kept90={r['ge90']['n_kept']:2d} "
              f"i30_70={r['ge70'].get('inner30_pi_within_bp', np.nan)*1e4:6.2f} i30_90={r['ge90'].get('inner30_pi_within_bp', np.nan)*1e4:6.2f} "
              f"sil70={g7.get('silhouette_k2', np.nan):5.2f} sil90={g.get('silhouette_k2', np.nan):5.2f}")
