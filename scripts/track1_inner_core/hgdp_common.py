"""Shared helpers: reload the 50 HGDP slices and re-derive Paper 2 Check-A defining SNPs / carriers."""
import numpy as np, json
POPS = ["San", "Mbuti", "Biaka", "Mandenka", "Yoruba", "BantuKenya", "BantuSouthAfrica"]
SCR = "/workspace/ghost-dna/phase3/scratch"

def load(k):
    z = np.load(f"{SCR}/locus_{k:02d}.npz", allow_pickle=True)
    m = list(z["meta"])
    return {"id": m[0], "ch": m[1], "s38": int(m[2]), "e38": int(m[3]), "grp": m[6], "span_kb": m[7], "n_def_stored": m[8],
            "pos": z["pos"], "ref": z["ref"], "alt": z["alt"], "anc": z["anc"], "filt": z["filt"],
            "G": z["G"].astype(np.int16), "samples": z["samples"], "pops": z["pops"]}

def derive(d):
    """Replicates run_check_a_sanity.py score_full on the full locus span. Returns dict or None."""
    pos, G = d["pos"], d["G"]
    inloc = (pos >= d["s38"]) & (pos <= d["e38"])
    idx_all = np.where(inloc)[0]
    rows = []
    for i in idx_all:
        g = G[i]
        ok = g >= 0
        if (~ok).sum() > 10: continue
        af = g[ok].mean() / 2.0
        if 0.02 <= af <= 0.45: rows.append(i)
    if len(rows) < 10: return None
    rows = np.array(rows)
    D = G[rows]
    D0 = np.where(D > 0, 1, 0)
    top = int(np.argmax(D0.sum(axis=0)))
    if D0[:, top].sum() < 8: return None
    di = np.where(D0[:, top] == 1)[0]
    sim = D0[di, :].mean(axis=0)
    car, non = sim >= 0.70, sim <= 0.15
    if car.sum() < 3 or non.sum() < 20: return None
    def_i = np.where((D0[:, car].mean(axis=1) >= 0.75) & (D0[:, non].mean(axis=1) <= 0.05))[0]
    if len(def_i) < 8: return None
    def_rows = rows[def_i]
    # deep allele per defining site = the allele (0=ref,1=alt) carried by carriers
    Dd = D0[def_i]
    deep_is_alt = Dd[:, car].mean(axis=1) >= 0.5
    return {"rows": rows, "def_rows": def_rows, "deep_is_alt": deep_is_alt, "car_seed": car, "non_seed": non}

def carrier_status(d, der):
    """Per individual: frac of defining SNPs with >=1 deep copy, frac with 2 deep copies.
    deep dosage = alt dosage if deep allele is alt else 2-alt dosage (missing stays missing)."""
    G = d["G"][der["def_rows"]]
    deep = np.where(G < 0, -1, np.where(der["deep_is_alt"][:, None], G, 2 - G))
    valid = deep >= 0
    nval = valid.sum(axis=0)
    frac_car = np.where(valid, deep >= 1, 0).sum(axis=0) / np.maximum(nval, 1)
    frac_hom = np.where(valid, deep == 2, 0).sum(axis=0) / np.maximum(nval, 1)
    status = np.full(G.shape[1], "other", dtype=object)
    status[(frac_car >= 0.70) & (frac_hom < 0.70)] = "het_carrier"
    status[frac_hom >= 0.70] = "hom_carrier"
    status[frac_car <= 0.15] = "non_carrier"
    return status, frac_car, frac_hom, deep
