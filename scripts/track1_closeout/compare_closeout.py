#!/usr/bin/env python3
"""Phase 4 Track 1 close-out: apples-to-apples comparison of real >=90%-intact stretches vs simulated models
under the same carrier-level >=90% intact filter (and the old >=70% rule for reference). 0 MB download."""
import json, pickle, csv, sys
import numpy as np
from scipy import stats
sys.path.insert(0, ".")
from real_ge90 import split_stats  # real-data convention (singleton -> NaN)

OUT = "/workspace/ghost-dna/phase4/track1_closeout"
TAGS = ["full", "inner60", "inner40", "inner30", "inner20", "central10kb"]
real = json.load(open(f"{OUT}/real_ge90_results.json"))
sim = {}; SIM_REPS = {}
for m, rp in (("M1_widePulse", 800), ("M2_GC", 800), ("M3_2demeGhost", 400), ("M4_twoWave", 400), ("M4b_protracted", 400)):
    z = pickle.load(open(f"{OUT}/sim_out/sim_{m}_reps{rp}.pkl", "rb")); sim[m] = z[m]; SIM_REPS[m] = z["n_reps"]
rng = np.random.default_rng(7)

def real_sets(rule):
    out = {"orig22": [], "heldout11": [], "pooled33": []}
    for sid, x in real.items():
        if not x["derive_ok"] or not x[rule]["kept"]: continue
        rec = {"id": sid, "source": x["source"], **{t: x[rule].get(f"{t}_pi_within_bp", np.nan) for t in TAGS}, "gene": x[rule].get("gene")}
        out["orig22" if x["source"] == "original28" else "heldout11"].append(rec)
    out["pooled33"] = out["orig22"] + out["heldout11"]
    return out

def sim_blocks(model, rule):
    bl = []
    for b in sim[model]:
        if not b["modeH"]: continue
        if rule == "ge70":
            F = b["F"]["ge70"]
        else:
            F = b["F"]["ge90"]
        if not F["kept"]: continue
        rec = {"n_hom": F["n_hom_ind"], **{t: F.get(t, {}).get("pi_within_bp", np.nan) for t in TAGS}, "gene": F.get("inner30_genealogy"),
               "hg": F.get("inner30_san_vs_yor_over_yor", np.nan), "cM": b["cM"], "kb": b["kb"]}
        bl.append(rec)
    return bl

def summ(vals):
    v = np.array([x for x in vals if x is not None and not np.isnan(x)], float)
    if len(v) == 0: return {"n": 0}
    return {"n": int(len(v)), "median": float(np.median(v)), "p75": float(np.percentile(v, 75)), "p90": float(np.percentile(v, 90)),
            "max": float(v.max()), "frac_gt_4e-4": float((v > 4e-4).mean()), "n_gt_4e-4": int((v > 4e-4).sum())}

def gene_summary(genes, key, conv="real"):
    vals = []
    for g in genes:
        if not g: continue
        if key == "silhouette_k2" and conv == "sim" and "silhouette_k2_simconv" in g:
            vals.append(g["silhouette_k2_simconv"])
        else:
            vals.append(g.get(key, np.nan))
    v = np.array([x for x in vals if x is not None and not np.isnan(x)], float)
    return v

def real_gene_simconv(g):
    """Recompute silhouette with the simulation convention (skip singleton points) from stored pair list."""
    n = g["n"]; M = np.zeros((n, n))
    for a, b, v in g["pair_bp"]: M[a, b] = M[b, a] = v
    from scipy.cluster import hierarchy
    from scipy.spatial.distance import squareform
    if np.allclose(M, 0): return np.nan
    Z = hierarchy.linkage(squareform(M, checks=False), method="average")
    lab = hierarchy.fcluster(Z, 2, criterion="maxclust"); sil = []
    for i in range(n):
        same = [M[i, j] for j in range(n) if j != i and lab[j] == lab[i]]
        oth = [M[i, j] for j in range(n) if lab[j] != lab[i]]
        if same and oth:
            a, b = np.mean(same), np.mean(oth); sil.append((b - a) / max(a, b) if max(a, b) > 0 else 0)
    return float(np.mean(sil)) if sil else np.nan

res = {"sim_reps": SIM_REPS, "sim_counts": {}, "median_tail": {}, "genealogy": {}}
lines = []
for rule in ("ge70", "ge90"):
    RS = real_sets(rule)
    for model in sim:
        SB = sim_blocks(model, rule)
        res["sim_counts"].setdefault(rule, {})[model] = {"n_blocks_kept": len(SB),
            "n_modeH_total": int(sum(1 for b in sim[model] if b["modeH"]))}
        for setname, RR in RS.items():
            key = f"{rule}|{setname}|{model}"
            E = {}
            for t in TAGS:
                rv = [r[t] for r in RR]; sv = [b[t] for b in SB]
                sr, ss = summ(rv), summ(sv)
                a = np.array([x for x in rv if not np.isnan(x)]); b_ = np.array([x for x in sv if x is not None and not np.isnan(x)])
                mw = float(stats.mannwhitneyu(a, b_).pvalue) if len(a) > 1 and len(b_) > 1 else np.nan
                ks = float(stats.ks_2samp(a, b_).pvalue) if len(a) > 1 and len(b_) > 1 else np.nan
                # tail test: is the real fraction > 4e-4 higher than simulated? Fisher exact on counts
                tab = [[sr.get("n_gt_4e-4", 0), sr.get("n", 0) - sr.get("n_gt_4e-4", 0)], [ss.get("n_gt_4e-4", 0), ss.get("n", 0) - ss.get("n_gt_4e-4", 0)]]
                fp = float(stats.fisher_exact(tab, alternative="greater").pvalue) if sr.get("n") and ss.get("n") else np.nan
                E[t] = {"real": sr, "sim": ss, "median_ratio": sr["median"] / ss["median"] if ss.get("median") else np.nan,
                        "MW_p": mw, "KS_p": ks, "fisher_tail_gt4e4_p": fp}
            res["median_tail"][key] = E
    # genealogy
    for setname, RR in RS.items():
        gs = [r["gene"] for r in RR if r["gene"]]
        G = {"n_stretches_ge4_carriers": len(gs)}
        for conv in ("real", "sim"):
            if conv == "real":
                v = np.array([g["silhouette_k2"] for g in gs if g["silhouette_k2"] is not None and not np.isnan(g["silhouette_k2"])])
            else:
                vv = [real_gene_simconv(g) for g in gs]; v = np.array([x for x in vv if not np.isnan(x)])
            G[f"silhouette_{conv}conv"] = {"n_defined": int(len(v)), "median": float(np.median(v)) if len(v) else np.nan,
                                          "values": [float(x) for x in v]}
        bw = np.array([g["between_over_within"] for g in gs if g["between_over_within"] is not None and not np.isnan(g["between_over_within"])])
        G["between_over_within"] = {"n": int(len(bw)), "median": float(np.median(bw)) if len(bw) else np.nan}
        G["n_singleton_splits"] = int(sum(1 for g in gs if g.get("minor_cluster_size") == 1))
        hy = np.array([g["hg_vs_yor_over_within_groups"] for g in gs if g["hg_vs_yor_over_within_groups"] is not None and not np.isnan(g["hg_vs_yor_over_within_groups"])])
        G["hg_vs_yor_ratio"] = {"n": int(len(hy)), "median": float(np.median(hy)) if len(hy) else np.nan, "values": [float(x) for x in hy]}
        G["per_stretch"] = [{"id": r["id"], "n": r["gene"]["n"], "cluster_sizes": r["gene"]["cluster_sizes"], "silhouette_k2": r["gene"]["silhouette_k2"],
                            "silhouette_simconv": real_gene_simconv(r["gene"]), "between_over_within": r["gene"]["between_over_within"],
                            "hg_vs_yor_ratio": r["gene"]["hg_vs_yor_over_within_groups"], "inner30_pi_within_bp": r["inner30"]} for r in RR if r["gene"]]
        res["genealogy"][f"{rule}|real|{setname}"] = G
    for model in sim:
        SB = sim_blocks(model, rule)
        gs = [b["gene"] for b in SB if b["gene"]]
        G = {"n_blocks_ge4_hom": len(gs)}
        for conv in ("real", "sim"):
            v = gene_summary(gs, "silhouette_k2", conv)
            G[f"silhouette_{conv}conv"] = {"n_defined": int(len(v)), "median": float(np.median(v)) if len(v) else np.nan,
                                          "p25": float(np.percentile(v, 25)) if len(v) else np.nan, "p75": float(np.percentile(v, 75)) if len(v) else np.nan}
        bw = gene_summary(gs, "between_over_within")
        G["between_over_within"] = {"n": int(len(bw)), "median": float(np.median(bw)) if len(bw) else np.nan}
        G["frac_singleton_splits"] = float(np.mean([g.get("minor_cluster_size") == 1 for g in gs])) if gs else np.nan
        hy = np.array([b["hg"] for b in SB if b["hg"] is not None and not np.isnan(b["hg"])])
        G["san_vs_yor_ratio"] = {"n": int(len(hy)), "median": float(np.median(hy)) if len(hy) else np.nan}
        # MW real pooled vs sim
        for setname in ("pooled33", "orig22", "heldout11"):
            RG = res["genealogy"][f"{rule}|real|{setname}"]
            for conv in ("real", "sim"):
                a = np.array(RG[f"silhouette_{conv}conv"]["values"]); b_ = gene_summary(gs, "silhouette_k2", conv)
                G[f"MW_silhouette_{conv}conv_real_{setname}_p"] = float(stats.mannwhitneyu(a, b_).pvalue) if len(a) > 1 and len(b_) > 1 else np.nan
        res["genealogy"][f"{rule}|sim|{model}"] = G

json.dump(res, open(f"{OUT}/closeout_comparison.json", "w"), indent=1, default=float)

# ---------- print ----------
print("sim counts", json.dumps(res["sim_counts"]))
for rule in ("ge70", "ge90"):
    for setname in ("pooled33", "orig22", "heldout11"):
        print(f"\n### rule {rule}  set {setname}   (pi_within/bp x1e-4)")
        print("source".ljust(18), "  ".join(f"{t}: med/p75/p90/frac>4e-4" for t in TAGS))
        k0 = f"{rule}|{setname}|M1_widePulse"
        E = res["median_tail"][k0]
        print("REAL".ljust(18), "  ".join(f"{E[t]['real']['median']*1e4:.2f}/{E[t]['real']['p75']*1e4:.2f}/{E[t]['real']['p90']*1e4:.2f}/{E[t]['real']['n_gt_4e-4']}/{E[t]['real']['n']}" for t in TAGS))
        for model in sim:
            E = res["median_tail"][f"{rule}|{setname}|{model}"]
            print(model.ljust(18), "  ".join(f"{E[t]['sim']['median']*1e4:.2f}/{E[t]['sim']['p75']*1e4:.2f}/{E[t]['sim']['p90']*1e4:.2f}/{E[t]['sim']['n_gt_4e-4']}/{E[t]['sim']['n']}" for t in TAGS))
            print("   ratio/MWp".ljust(18), "  ".join(f"{E[t]['median_ratio']:.2f}/p={E[t]['MW_p']:.3f}/tailp={E[t]['fisher_tail_gt4e4_p']:.3f}" for t in TAGS))
for rule in ("ge70", "ge90"):
    print(f"\n### genealogy rule {rule}")
    for k, G in res["genealogy"].items():
        if not k.startswith(rule): continue
        print(k.ljust(32), "n>=4", G.get("n_stretches_ge4_carriers", G.get("n_blocks_ge4_hom")),
              "sil(realconv) %.3f (n=%d)" % (G["silhouette_realconv"]["median"], G["silhouette_realconv"]["n_defined"]),
              "sil(simconv) %.3f (n=%d)" % (G["silhouette_simconv"]["median"], G["silhouette_simconv"]["n_defined"]),
              "b/w %.2f" % G["between_over_within"]["median"],
              ("MW p pooled real=%.3f sim=%.3f" % (G.get("MW_silhouette_realconv_real_pooled33_p", np.nan), G.get("MW_silhouette_simconv_real_pooled33_p", np.nan))) if "sim" in k else
              ("singletons %d" % G["n_singleton_splits"]),
              "HG/YOR %.2f" % G.get("hg_vs_yor_ratio", G.get("san_vs_yor_ratio"))["median"])
