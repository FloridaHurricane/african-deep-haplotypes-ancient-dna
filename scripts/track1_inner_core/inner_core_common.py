"""Shared loaders + Round-4-identical statistics for Phase 4 Track 1."""
import numpy as np, sys, gzip
sys.path.insert(0, "/workspace/ghost-dna/phase3")
import hgdp_common as hc

NPZ = "/workspace/ghost-dna/phase4/track1_inner_core/compact_npz"
HG = {"San", "Mbuti", "Biaka"}

def load(k):
    z = np.load(f"{NPZ}/locus_{k:02d}.npz", allow_pickle=True); m = list(z["meta"])
    return {"id": str(m[0]), "ch": str(m[1]), "s38": int(m[2]), "e38": int(m[3]), "pos": z["pos"],
            "ref": z["ref"], "alt": z["alt"], "anc": z["anc"], "filt": z["filt"],
            "G": z["G"].astype(np.int16), "GQ": z["GQ"].astype(np.int32), "DP": z["DP"].astype(np.int32),
            "samples": z["samples"], "pops": z["pops"]}

def labels(d):
    """Full-stretch defining SNPs / carrier status, exactly as Round 4 (labels fixed from full stretch)."""
    der = hc.derive(d)
    st, fc, fh, deep = hc.carrier_status(d, der)
    return der, st

def pair_mean(P, A, B, same_ok=False):
    """P: individuals x sites deep-copy allele freq (dosage/2). Expected per-site difference.
    Pairs from the same individual are excluded (two identical copies of a homozygote)."""
    vals = []
    for a in A:
        for b in B:
            if a == b and not same_ok: continue
            x, y = P[a], P[b]; m = ~(np.isnan(x) | np.isnan(y))
            if m.sum(): vals.append(float(np.mean(x[m] * (1 - y[m]) + y[m] * (1 - x[m]))))
    return float(np.mean(vals)) if vals else np.nan

def pair_matrix(P, idx):
    n = len(idx); M = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            x, y = P[idx[i]], P[idx[j]]; m = ~(np.isnan(x) | np.isnan(y))
            M[i, j] = M[j, i] = float(np.mean(x[m] * (1 - y[m]) + y[m] * (1 - x[m]))) if m.sum() else np.nan
    return M

def window_stats(d, st, sel, span_bp):
    """sel: boolean mask over sites inside the window. Fixed full-stretch labels."""
    hom = np.where(st == "hom_carrier")[0]; non = np.where(st == "non_carrier")[0]
    G = d["G"][sel].astype(float); G[G < 0] = np.nan
    P = G / 2.0  # individuals x sites (rows = individuals)
    P = P.T
    ns = int(sel.sum())
    pi_w = pair_mean(P, hom, hom)
    dx = []
    for c in hom:
        for n in non:
            x, y = P[c], P[n]; m = ~(np.isnan(x) | np.isnan(y))
            if m.sum(): dx.append(float(np.mean(x[m] * (1 - y[m]) + y[m] * (1 - x[m]))))
    dxy = float(np.mean(dx)) if dx else np.nan
    hg = [c for c in hom if d["pops"][c] in HG]; yor = [c for c in hom if d["pops"][c] == "Yoruba"]
    hy = pair_mean(P, hg, yor) if hg and yor else np.nan
    # site counts
    Ga = d["G"][sel]
    seg = int(((Ga > 0).any(axis=1) & (Ga < 2).any(axis=1) & (Ga >= 0).any(axis=1)).sum())
    return {"n_sites": ns, "span_bp": int(span_bp), "n_segregating_104": seg,
            "n_hom_carriers": int(len(hom)), "n_non": int(len(non)),
            "pi_within": pi_w, "dxy": dxy, "pi_over_dxy": pi_w / dxy if dxy and dxy > 0 else np.nan,
            "pi_within_bp": pi_w * ns / span_bp if span_bp > 0 else np.nan,
            "dxy_bp": dxy * ns / span_bp if span_bp > 0 else np.nan,
            "hg_vs_yor": hy}

def windows(d):
    s, e = d["s38"], d["e38"]; L = e - s; pos = d["pos"]
    out = {}
    for f, tag in ((1.0, "full"), (0.6, "inner60"), (0.4, "inner40"), (0.3, "inner30"), (0.2, "inner20")):
        t = (1 - f) / 2
        lo, hi = s + t * L, e - t * L
        out[tag] = ((pos >= lo) & (pos <= hi), hi - lo)
    c = (s + e) / 2
    for w in (20000, 10000):
        if L >= w:
            lo, hi = c - w / 2, c + w / 2
            out[f"central{w//1000}kb"] = ((pos >= lo) & (pos <= hi), w)
    return out
