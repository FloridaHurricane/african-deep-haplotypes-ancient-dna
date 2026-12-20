#!/usr/bin/env python3
"""Round 3 showdown simulations (extends track_c_apples_to_apples.py).
Original doc: Track C apples-to-apples calibration.
Re-simulates Model A (~120 ka ghost pulse), Model B (~1.2 Ma weak stems, m=2e-5) and Model B2 (same, m=1e-4)
with the Track C framework (800 reps x 400 kb, msprime 1.4.5), and scores every detected deep stretch in:
  Mode 1: TRUE PHASED haplotypes, ALL segregating SNPs across the stretch span.
  Mode 1d: TRUE PHASED haplotypes, defining SNPs (original Track C benchmark).
  Mode 2: UNPHASED-MIRROR defining SNPs: collapse diploids to unphased dosages, re-derive Paper 2 defining
          SNPs/carriers exactly as for HGDP, reconstruct het-carrier deep copies with the exact HGDP rule.
  Mode 3: UNPHASED-MIRROR ALL SNPs across the span, same reconstruction.
  Mode H: TRUE PHASED haplotypes restricted to homozygous-carrier individuals (>=2 hom carriers), all SNPs
          and defining SNPs (benchmark for the phasing-free empirical homozygous-carrier check).
Plus genetic length cM per stretch (for Judge #1's migration caveat)."""
import csv, json, os, sys, time
import numpy as np
import msprime
from scipy import stats
from concurrent.futures import ProcessPoolExecutor

P2 = "/workspace/ghost-dna/phase2"
OUT = "/workspace/ghost-dna/phase3"
GEN, MU, SEQ_LEN = 29.0, 1.25e-8, 400_000
N_SAN, N_YOR, N_OTH = 6, 22, 72
N_REPS = int(os.environ.get("TC_REPS", 800))
N_WORK = int(os.environ.get("TC_WORKERS", 8))

EMP_RATES = []
with open(f"{P2}/paper2_checks/part2_uncensored_54.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        EMP_RATES.append(max(0.05, float(r["span_cM_per_Mb"])) * 1e-8)
EMP_RATES = np.array(EMP_RATES)

MODELS = {
    "A_base": ("pulse", {"split_ka": 1300, "pulses": [(120, 0.05)], "ghost_ne": 15000, "mu": 1.25e-8}),
    "A_empMu": ("pulse", {"split_ka": 1300, "pulses": [(120, 0.05)], "ghost_ne": 15000, "mu": 1.74e-8}),
    "A_bigGhost": ("pulse", {"split_ka": 1300, "pulses": [(120, 0.05)], "ghost_ne": 40000, "mu": 1.74e-8}),
    "A_widePulse": ("pulse", {"split_ka": 1300, "pulses": [(100, 0.02), (130, 0.02), (160, 0.02)], "ghost_ne": 25000, "mu": 1.74e-8}),
}
REPS = {}

def build_dem(model):
    kind, p = MODELS[model]
    d = msprime.Demography()
    if kind == "pulse":
        # Model A skeleton: SAN/YOR split from AFR; pulse from GHOST into AFR; AFR/GHOST split.
        # Model E: same skeleton with split 1.5 Ma, 20% merger pulse at 300 ka, SAN/YOR split at 220 ka.
        d.add_population(name="SAN", initial_size=15000)
        d.add_population(name="YOR", initial_size=20000)
        d.add_population(name="AFR", initial_size=20000)
        d.add_population(name="GHOST", initial_size=p["ghost_ne"])
        d.add_population(name="ANC", initial_size=18000)
        sy = p.get("sy_split_ka", 120)
        d.add_population_split(time=sy * 1000 / GEN, derived=["SAN", "YOR"], ancestral="AFR")
        d.set_symmetric_migration_rate(["SAN", "YOR"], 1e-4)
        for pka, prop in p["pulses"]:
            d.add_mass_migration(time=pka * 1000 / GEN + 1, source="AFR", dest="GHOST", proportion=prop)
        d.add_population_split(time=p["split_ka"] * 1000 / GEN, derived=["AFR", "GHOST"], ancestral="ANC")
    else:
        d.add_population(name="AFR", initial_size=15000)
        d.add_population(name="STEM2", initial_size=15000)
        d.add_population(name="ANC", initial_size=18000)
        d.set_symmetric_migration_rate(["AFR", "STEM2"], p["m"])
        d.add_population_split(time=1200000 / GEN, derived=["AFR", "STEM2"], ancestral="ANC")
    d.sort_events()
    return d

def pw_diff(H, A, B, ind=None):
    """mean fraction of sites differing; if ind given, skip pairs from the same individual."""
    vals = []
    for a in A:
        for b in B:
            if a == b: continue
            if ind is not None and ind[a] == ind[b]: continue
            vals.append(np.mean(H[:, a] != H[:, b]))
    return float(np.mean(vals)) if vals else np.nan

def phased_stats(H, car, non, pop_h, ind_h):
    san_c = car[pop_h[car] == 0]; yor_c = car[pop_h[car] == 1]
    pi_w = pw_diff(H, car, car, ind_h)
    dxy = pw_diff(H, car, non)
    sy = pw_diff(H, san_c, yor_c, ind_h)
    yy = pw_diff(H, yor_c, yor_c, ind_h) if len(yor_c) >= 2 else np.nan
    return {"pi_within": pi_w, "dxy": dxy, "pi_over_dxy": pi_w / dxy if dxy and dxy > 0 else np.nan,
            "san_vs_yor_car": sy, "yor_vs_yor_car": yy,
            "san_vs_yor_over_yor_vs_yor": sy / yy if (yy and yy > 0 and not np.isnan(sy)) else np.nan,
            "n_san_car": int(len(san_c)), "n_yor_car": int(len(yor_c))}

# ---------------- exact HGDP unphased pipeline (from hgdp_common.py / track_c_empirical_tiebreaker.py) ----------
def derive_unphased(pos, G, s, e):
    inloc = (pos >= s) & (pos <= e)
    rows = []
    for i in np.where(inloc)[0]:
        g = G[i]
        af = g.mean() / 2.0
        if 0.02 <= af <= 0.45: rows.append(i)
    if len(rows) < 10: return None
    rows = np.array(rows)
    D0 = np.where(G[rows] > 0, 1, 0)
    top = int(np.argmax(D0.sum(axis=0)))
    if D0[:, top].sum() < 8: return None
    di = np.where(D0[:, top] == 1)[0]
    sim = D0[di, :].mean(axis=0)
    car, non = sim >= 0.70, sim <= 0.15
    if car.sum() < 3 or non.sum() < 20: return None
    def_i = np.where((D0[:, car].mean(axis=1) >= 0.75) & (D0[:, non].mean(axis=1) <= 0.05))[0]
    if len(def_i) < 8: return None
    def_rows = rows[def_i]
    deep_is_alt = D0[def_i][:, car].mean(axis=1) >= 0.5
    return {"def_rows": def_rows, "deep_is_alt": deep_is_alt}

def carrier_status_unphased(G, der):
    Gd = G[der["def_rows"]]
    deep = np.where(der["deep_is_alt"][:, None], Gd, 2 - Gd)
    frac_car = (deep >= 1).mean(axis=0)
    frac_hom = (deep == 2).mean(axis=0)
    status = np.full(G.shape[1], "other", dtype=object)
    status[(frac_car >= 0.70) & (frac_hom < 0.70)] = "het_carrier"
    status[frac_hom >= 0.70] = "hom_carrier"
    status[frac_car <= 0.15] = "non_carrier"
    return status

def build_copies(G, der, site_rows, pops_ind):
    st = carrier_status_unphased(G, der)
    Gs = G[site_rows].astype(float)
    car_ind = np.isin(st, ["hom_carrier", "het_carrier"]); non_ind = st == "non_carrier"
    if car_ind.sum() == 0 or non_ind.sum() == 0: return None
    deep_is_alt = (Gs[:, car_ind].mean(axis=1) / 2) >= 0.5
    def_map = {r: a for r, a in zip(der["def_rows"], der["deep_is_alt"])}
    for k, r in enumerate(site_rows):
        if r in def_map: deep_is_alt[k] = def_map[r]
    DG = np.where(deep_is_alt[:, None], Gs, 2 - Gs)
    pres = lambda M: (M >= 1).mean(axis=1)
    diagnostic = (pres(DG[:, non_ind]) <= 0.10) & (pres(DG[:, car_ind]) >= 0.70)
    copies = []
    for i in np.where(st == "hom_carrier")[0]:
        v = DG[:, i] / 2
        copies += [(i, pops_ind[i], v), (i, pops_ind[i], v)]
    for i in np.where(st == "het_carrier")[0]:
        x = DG[:, i]
        v = np.full(len(x), np.nan)
        v[x == 0] = 0.0; v[x == 2] = 1.0
        v[(x == 1) & diagnostic] = 1.0
        copies.append((i, pops_ind[i], v))
    non = [(i, pops_ind[i], DG[:, i] / 2) for i in np.where(non_ind)[0]]
    return copies, non, st

def pdiff(a, b):
    m = ~(np.isnan(a) | np.isnan(b))
    if m.sum() == 0: return np.nan
    return float((a[m] * (1 - b[m]) + b[m] * (1 - a[m])).mean())

def mpairs(A, B):
    vals = []
    for x in A:
        for y in B:
            if x[0] == y[0]: continue
            v = pdiff(x[2], y[2])
            if not np.isnan(v): vals.append(v)
    return float(np.mean(vals)) if vals else np.nan

def unphased_stats(G, der, site_rows, pops_ind):
    bc = build_copies(G, der, site_rows, pops_ind)
    if bc is None: return None
    copies, non, st = bc
    if len(copies) < 2: return None
    pi_w = mpairs(copies, copies)
    dx = [pdiff(c[2], n[2]) for c in copies for n in non]
    dx = [v for v in dx if not np.isnan(v)]
    dxy = float(np.mean(dx)) if dx else np.nan
    san = [c for c in copies if c[1] == 0]; yor = [c for c in copies if c[1] == 1]
    sy = mpairs(san, yor) if san and yor else np.nan
    yy = mpairs(yor, yor) if len(yor) >= 2 else np.nan
    hetc = [c for c in copies]
    return {"pi_within": pi_w, "dxy": dxy, "pi_over_dxy": pi_w / dxy if dxy and dxy > 0 else np.nan,
            "san_vs_yor_car": sy, "yor_vs_yor_car": yy,
            "san_vs_yor_over_yor_vs_yor": sy / yy if (yy and yy > 0 and not np.isnan(sy)) else np.nan,
            "n_hom_carriers": int((st == "hom_carrier").sum()), "n_het_carriers": int((st == "het_carrier").sum())}

def detect(pos, H):
    n_h = H.shape[1]
    found = []
    w = 50_000
    while w <= SEQ_LEN - 80_000:
        i0 = int(np.searchsorted(pos, w, side="left")); i1 = int(np.searchsorted(pos, w + 30_000, side="right"))
        if i1 - i0 >= 20:
            Hw = H[i0:i1]
            cnt = Hw.sum(axis=0); top = int(np.argmax(cnt))
            if cnt[top] >= 18:
                di = np.where(Hw[:, top] == 1)[0]
                sim = Hw[di, :].mean(axis=0)
                blk = sim >= 0.75; ord_m = sim <= 0.15
                if 4 <= blk.sum() <= int(0.40 * n_h) and ord_m.sum() >= 20:
                    p_blk = H[:, blk].mean(axis=1); p_ord = H[:, ord_m].mean(axis=1)
                    def_i = np.where((p_blk >= 0.75) & (p_ord <= 0.05))[0]
                    if len(def_i) >= 30:
                        dpos = pos[def_i]
                        in_core = np.where((dpos >= w - 5000) & (dpos <= w + 35000))[0]
                        if len(in_core) > 0:
                            li, ri = int(in_core[0]), int(in_core[-1])
                            while li > 0 and (dpos[li] - dpos[li-1]) <= 25000: li -= 1
                            while ri + 1 < len(dpos) and (dpos[ri+1] - dpos[ri]) <= 25000: ri += 1
                            span_bp = int(dpos[ri] - dpos[li]); n_def = int(ri - li + 1)
                            if span_bp >= 15000 and n_def >= 30 and n_def / (span_bp / 1000.0) >= 0.80:
                                s_bp, e_bp = int(dpos[li]), int(dpos[ri])
                                if not any(not (e_bp < ps - 25000 or s_bp > pe + 25000) for ps, pe, _ in found):
                                    found.append((s_bp, e_bp, def_i[li:ri + 1]))
        w += 30_000
    return found

def run_chunk(args):
    model, idx, n_reps, base_seed = args
    dem = build_dem(model)
    if MODELS[model][0] == "pulse":
        samples = [msprime.SampleSet(N_SAN, population="SAN", ploidy=2), msprime.SampleSet(N_YOR, population="YOR", ploidy=2),
                   msprime.SampleSet(N_OTH, population="YOR", ploidy=2)]
    else:
        samples = [msprime.SampleSet(N_SAN, population="STEM2", ploidy=2), msprime.SampleSet(N_YOR, population="AFR", ploidy=2),
                   msprime.SampleSet(N_OTH, population="AFR", ploidy=2)]
    n_ind = N_SAN + N_YOR + N_OTH
    pop_h = np.array([0] * (2 * N_SAN) + [1] * (2 * N_YOR) + [2] * (2 * N_OTH))
    ind_h = np.repeat(np.arange(n_ind), 2)
    pops_ind = np.array([0] * N_SAN + [1] * N_YOR + [2] * N_OTH)
    rng = np.random.default_rng(base_seed + idx)
    out = []
    for _ in range(n_reps):
        seed = int(rng.integers(1, 2**31 - 1))
        r_rate = float(rng.choice(EMP_RATES))
        ts = msprime.sim_ancestry(samples=samples, demography=dem, sequence_length=SEQ_LEN, recombination_rate=r_rate, random_seed=seed)
        mts = msprime.sim_mutations(ts, rate=MODELS[model][1]["mu"], random_seed=seed + 1)
        pos_l, G = [], []
        apos_l, AG = [], []
        for var in mts.variants():
            if len(var.alleles) != 2: continue
            g = var.genotypes
            apos_l.append(int(var.site.position)); AG.append(g)
            if 0.015 <= g.mean() <= 0.40:
                pos_l.append(int(var.site.position)); G.append(g)
        if len(pos_l) < 30: continue
        pos = np.array(pos_l, dtype=np.int64); H = np.vstack(G)
        apos = np.array(apos_l, dtype=np.int64); AH = np.vstack(AG)
        # unphased diploid dosages for all individuals, all sites
        AD = (AH[:, 0::2] + AH[:, 1::2]).astype(np.int8)
        for s_bp, e_bp, sel in detect(pos, H):
            Hd = H[sel]
            frac = Hd.mean(axis=0)
            car = np.where(frac >= 0.70)[0]; non = np.where(frac <= 0.05)[0]
            span = (apos >= s_bp) & (apos <= e_bp)
            rec = {"kb": (e_bp - s_bp) / 1000.0, "cM": (e_bp - s_bp) * r_rate * 100.0, "n_def": int(len(sel)),
                   "n_all_sites": int(span.sum())}
            rec["mode1d_phased_def"] = phased_stats(Hd, car, non, pop_h, ind_h)
            rec["mode1_phased_all"] = phased_stats(AH[span], car, non, pop_h, ind_h)
            L = e_bp - s_bp
            ns_all = int(span.sum())
            for key in ("pi_within", "dxy"):
                v = rec["mode1_phased_all"][key]
                rec[f"mode1_{key}_bp"] = v * ns_all / L if L > 0 else np.nan
            rec["snp_density_per_bp"] = ns_all / L if L > 0 else np.nan
            apos_span = apos[span]
            for frac_trim, tag in ((0.20, "inner60"), (0.30, "inner40")):
                lo, hi = s_bp + frac_trim * L, e_bp - frac_trim * L
                m_in = span.copy(); m_in[span] = (apos_span >= lo) & (apos_span <= hi)
                rec[f"mode1_phased_all_{tag}"] = phased_stats(AH[m_in], car, non, pop_h, ind_h) if m_in.sum() > 0 else {}
            # Mode H: homozygous carriers only (>=2 homozygous carrier individuals), phased truth, all SNPs
            ind_deep = np.zeros(n_ind, int)
            for h in car: ind_deep[ind_h[h]] += 1
            hom_inds = np.where(ind_deep == 2)[0]
            if len(hom_inds) >= 2:
                hcar = np.array([h for h in car if ind_deep[ind_h[h]] == 2])
                rec["modeH_hom_all"] = phased_stats(AH[span], hcar, non, pop_h, ind_h)
                rec["modeH_hom_def"] = phased_stats(Hd, hcar, non, pop_h, ind_h)
                for frac_trim, tag in ((0.20, "inner60"), (0.30, "inner40")):
                    lo, hi = s_bp + frac_trim * L, e_bp - frac_trim * L
                    m_in = span.copy(); m_in[span] = (apos_span >= lo) & (apos_span <= hi)
                    rec[f"modeH_hom_all_{tag}"] = phased_stats(AH[m_in], hcar, non, pop_h, ind_h) if m_in.sum() > 0 else {}
                    rec[f"modeH_{tag}_n_sites"] = int(m_in.sum())
                rec["span_bp"] = int(L)
                rec["modeH_n_hom_ind"] = int(len(hom_inds))
            # Unphased mirror: re-derive defining SNPs from unphased dosages within span (Paper 2 pipeline)
            der = derive_unphased(apos, AD, s_bp, e_bp)
            if der is not None:
                m2 = unphased_stats(AD, der, der["def_rows"], pops_ind)
                m3 = unphased_stats(AD, der, np.where(span)[0], pops_ind)
                if m2: rec["mode2_unph_def"] = m2
                if m3: rec["mode3_unph_all"] = m3
            out.append(rec)
    return out

def main():
    t0 = time.time()
    models = list(MODELS)
    sim = {}
    with ProcessPoolExecutor(max_workers=N_WORK) as ex:
        futs = {}
        for mi, m in enumerate(models):
            reps = REPS.get(m, N_REPS)
            per = max(1, reps // N_WORK)
            futs[m] = [ex.submit(run_chunk, (m, w, per, 70000 * (mi + 1) + w * 100)) for w in range(N_WORK)]
        for m in models:
            bl = []
            for f in futs[m]: bl.extend(f.result())
            sim[m] = bl
            print(f"[{m}] blocks={len(bl)} t={time.time()-t0:.0f}s", flush=True)
    import pickle
    os.makedirs(f"{OUT}/scratch", exist_ok=True)
    pickle.dump(sim, open(f"{OUT}/scratch/round4_sweep.pkl", "wb"))
    print("elapsed", round(time.time() - t0, 1))

if __name__ == "__main__":
    main()
