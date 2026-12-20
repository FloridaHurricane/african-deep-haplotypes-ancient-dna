#!/usr/bin/env python3
"""Phase 4 Track 1, part 3: coalescent showdown for the ~2x inner-core diversity gap.
Same framework/calibration as Paper 3 Round 4 (track_c_round4_sweep.py): 400 kb replicates, msprime 1.4.5,
recombination drawn per replicate from empirical span rates, Mode H = phased homozygous carriers (>=2 hom
carrier individuals), all SNPs, carrier labels from the detected stretch. Adds inner 30/20%, central 20/10 kb,
and inner-30% carrier genealogy stats (cluster split, silhouette).

Models (all on the A_widePulse skeleton: ghost split 1.3 Ma, pulses 100/130/160 ka x 0.02, ghost Ne 25,000, mu 1.74e-8):
  M1_widePulse        baseline
  M2_GC               + gene conversion, initiation 5.9e-6/300 = 1.9667e-8 per bp per generation, mean tract 300 bp
                      (=> ~5.9e-6 converted bp per bp per generation). M2_GC_high: initiation 5.9e-6 (sensitivity).
  M3_2demeGhost       ghost splits into G1/G2 (Ne 7,500 each) at 750 ka, symmetric migration 2e-5; each pulse
                      draws half its lineages from each deme.
  M4_twoWave          pulses at 250 ka (0.03) and 110 ka (0.03) from the same 1.3 Ma ghost.
  M4b_protracted      pulses every 10 ka from 80 to 250 ka (18 x 0.00333).
"""
import os, sys, time, json, pickle
import numpy as np
import msprime
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "/workspace/ghost-dna/phase3")
import track_c_round4_sweep as R

OUT = "/workspace/ghost-dna/phase4/track1_inner_core"
GEN = 29.0
N_REPS = int(os.environ.get("P4_REPS", 600))
N_WORK = int(os.environ.get("P4_WORKERS", 8))
GC_TRACT = 300.0

MODELS = {
    "M1_widePulse":   {"kind": "base", "gc": 0.0},
    "M2_GC":          {"kind": "base", "gc": 5.9e-6 / GC_TRACT},
    "M2_GC_high":     {"kind": "base", "gc": 5.9e-6},
    "M3_2demeGhost":  {"kind": "2deme", "gc": 0.0, "deme_split_ka": 750, "deme_ne": 7500, "m": 2e-5},
    "M4_twoWave":     {"kind": "pulses", "gc": 0.0, "pulses": [(250, 0.03), (110, 0.03)]},
    "M4b_protracted": {"kind": "pulses", "gc": 0.0, "pulses": [(t, 0.06 / 18) for t in range(80, 251, 10)]},
}
WIDE = [(100, 0.02), (130, 0.02), (160, 0.02)]

def build_dem(model):
    p = MODELS[model]
    d = msprime.Demography()
    d.add_population(name="SAN", initial_size=15000)
    d.add_population(name="YOR", initial_size=20000)
    d.add_population(name="AFR", initial_size=20000)
    d.add_population(name="ANC", initial_size=18000)
    d.add_population_split(time=120 * 1000 / GEN, derived=["SAN", "YOR"], ancestral="AFR")
    d.set_symmetric_migration_rate(["SAN", "YOR"], 1e-4)
    if p["kind"] == "2deme":
        d.add_population(name="GHOST", initial_size=25000)
        d.add_population(name="G1", initial_size=p["deme_ne"])
        d.add_population(name="G2", initial_size=p["deme_ne"])
        for pka, prop in WIDE:
            t = pka * 1000 / GEN + 1
            d.add_mass_migration(time=t, source="AFR", dest="G1", proportion=prop / 2)
            d.add_mass_migration(time=t + 0.01, source="AFR", dest="G2", proportion=(prop / 2) / (1 - prop / 2))
        d.set_symmetric_migration_rate(["G1", "G2"], p["m"])
        d.add_population_split(time=p["deme_split_ka"] * 1000 / GEN, derived=["G1", "G2"], ancestral="GHOST")
    else:
        d.add_population(name="GHOST", initial_size=25000)
        pulses = WIDE if p["kind"] == "base" else p["pulses"]
        for pka, prop in pulses:
            d.add_mass_migration(time=pka * 1000 / GEN + 1, source="AFR", dest="GHOST", proportion=prop)
    d.add_population_split(time=1300 * 1000 / GEN, derived=["AFR", "GHOST"], ancestral="ANC")
    d.sort_events()
    return d

WINDOWS = [(1.0, "full"), (0.6, "inner60"), (0.4, "inner40"), (0.3, "inner30"), (0.2, "inner20")]

def split_stats(M):
    from scipy.cluster import hierarchy
    from scipy.spatial.distance import squareform
    n = len(M)
    if n < 4: return None
    if np.allclose(M, 0): return {"between_over_within": np.nan, "silhouette_k2": np.nan, "deepest_over_second": np.nan}
    Z = hierarchy.linkage(squareform(M, checks=False), method="average")
    lab = hierarchy.fcluster(Z, 2, criterion="maxclust")
    within, between = [], []
    for i in range(n):
        for j in range(i + 1, n):
            (within if lab[i] == lab[j] else between).append(M[i, j])
    sil = []
    for i in range(n):
        same = [M[i, j] for j in range(n) if j != i and lab[j] == lab[i]]
        oth = [M[i, j] for j in range(n) if lab[j] != lab[i]]
        if same and oth:
            a, b = np.mean(same), np.mean(oth); sil.append((b - a) / max(a, b) if max(a, b) > 0 else 0)
    h = np.sort(Z[:, 2])[::-1]
    return {"between_over_within": float(np.mean(between) / np.mean(within)) if within and np.mean(within) > 0 else np.nan,
            "silhouette_k2": float(np.mean(sil)) if sil else np.nan,
            "deepest_over_second": float(h[0] / h[1]) if len(h) > 1 and h[1] > 0 else np.nan,
            "minor_cluster_size": int(min((lab == 1).sum(), (lab == 2).sum()))}

def run_chunk(args):
    model, idx, n_reps, base_seed = args
    p = MODELS[model]
    dem = build_dem(model)
    samples = [msprime.SampleSet(R.N_SAN, population="SAN", ploidy=2), msprime.SampleSet(R.N_YOR, population="YOR", ploidy=2),
               msprime.SampleSet(R.N_OTH, population="YOR", ploidy=2)]
    n_ind = R.N_SAN + R.N_YOR + R.N_OTH
    pop_h = np.array([0] * (2 * R.N_SAN) + [1] * (2 * R.N_YOR) + [2] * (2 * R.N_OTH))
    ind_h = np.repeat(np.arange(n_ind), 2)
    rng = np.random.default_rng(base_seed + idx)
    out = []
    for _ in range(n_reps):
        seed = int(rng.integers(1, 2**31 - 1))
        r_rate = float(rng.choice(R.EMP_RATES))
        kw = {}
        if p["gc"] > 0:
            kw = {"gene_conversion_rate": p["gc"], "gene_conversion_tract_length": GC_TRACT}
        ts = msprime.sim_ancestry(samples=samples, demography=dem, sequence_length=R.SEQ_LEN, recombination_rate=r_rate,
                                  random_seed=seed, **kw)
        mts = msprime.sim_mutations(ts, rate=1.74e-8, random_seed=seed + 1)
        pos_l, G, apos_l, AG = [], [], [], []
        for var in mts.variants():
            if len(var.alleles) != 2: continue
            g = var.genotypes
            apos_l.append(int(var.site.position)); AG.append(g)
            if 0.015 <= g.mean() <= 0.40:
                pos_l.append(int(var.site.position)); G.append(g)
        if len(pos_l) < 30: continue
        pos = np.array(pos_l, dtype=np.int64); H = np.vstack(G)
        apos = np.array(apos_l, dtype=np.int64); AH = np.vstack(AG)
        for s_bp, e_bp, sel in R.detect(pos, H):
            Hd = H[sel]
            frac = Hd.mean(axis=0)
            car = np.where(frac >= 0.70)[0]; non = np.where(frac <= 0.05)[0]
            span = (apos >= s_bp) & (apos <= e_bp)
            L = e_bp - s_bp
            rec = {"kb": L / 1000.0, "cM": L * r_rate * 100.0, "n_def": int(len(sel))}
            ind_deep = np.zeros(n_ind, int)
            for h in car: ind_deep[ind_h[h]] += 1
            hom_inds = np.where(ind_deep == 2)[0]
            rec["modeH"] = len(hom_inds) >= 2
            if rec["modeH"]:
                hcar = np.array([h for h in car if ind_deep[ind_h[h]] == 2])
                apos_span = apos[span]
                wins = list(WINDOWS)
                c = (s_bp + e_bp) / 2
                for w in (20000, 10000):
                    if L >= w: wins.append((w, f"central{w//1000}kb"))
                for f, tag in wins:
                    if isinstance(f, float):
                        t = (1 - f) / 2; lo, hi = s_bp + t * L, e_bp - t * L; wbp = f * L
                    else:
                        lo, hi = c - f / 2, c + f / 2; wbp = f
                    m_in = span.copy(); m_in[span] = (apos_span >= lo) & (apos_span <= hi)
                    ns = int(m_in.sum())
                    st = R.phased_stats(AH[m_in], hcar, non, pop_h, ind_h) if ns > 0 else {}
                    if st:
                        st["n_sites"] = ns
                        st["pi_within_bp"] = st["pi_within"] * ns / wbp if wbp > 0 else np.nan
                        st["dxy_bp"] = st["dxy"] * ns / wbp if wbp > 0 else np.nan
                    rec[tag] = st
                    if tag == "inner30" and ns > 0 and len(hom_inds) >= 4:
                        # one haplotype per homozygous individual (two identical copies)
                        inds = [h for h in hom_inds]
                        hap_idx = [2 * i for i in inds]  # first haplotype copy of each hom individual
                        # ensure the chosen copy is a carrier copy
                        cols = []
                        for i in inds:
                            hs = [h for h in hcar if ind_h[h] == i]
                            cols.append(hs[0])
                        Hm = AH[m_in][:, cols]
                        n = len(cols); M = np.zeros((n, n))
                        for a in range(n):
                            for b in range(a + 1, n):
                                M[a, b] = M[b, a] = np.mean(Hm[:, a] != Hm[:, b]) * ns / (0.3 * L)
                        rec["inner30_genealogy"] = split_stats(M)
                        pops_hom = [pop_h[c] for c in cols]
                        san = [k for k in range(n) if pops_hom[k] == 0]; yor = [k for k in range(n) if pops_hom[k] == 1]
                        if san and yor:
                            rec["inner30_san_vs_yor_bp"] = float(np.mean([M[a, b] for a in san for b in yor]))
                rec["n_hom_ind"] = int(len(hom_inds))
            out.append(rec)
    return out

def main():
    t0 = time.time()
    models = sys.argv[1].split(",") if len(sys.argv) > 1 else list(MODELS)
    sim = {}
    with ProcessPoolExecutor(max_workers=N_WORK) as ex:
        futs = {}
        for mi, m in enumerate(models):
            per = max(1, N_REPS // N_WORK)
            futs[m] = [ex.submit(run_chunk, (m, w, per, 91000 * (mi + 1) + w * 100)) for w in range(N_WORK)]
        for m in models:
            bl = []
            for f in futs[m]: bl.extend(f.result())
            sim[m] = bl
            print(f"[{m}] blocks={len(bl)} modeH={sum(b['modeH'] for b in bl)} t={time.time()-t0:.0f}s", flush=True)
    os.makedirs(f"{OUT}/sim_out", exist_ok=True)
    tag = "_".join(models) if len(models) < 6 else "all"
    pickle.dump(sim, open(f"{OUT}/sim_out/sim_{tag}.pkl", "wb"))
    print("elapsed", round(time.time() - t0, 1))

if __name__ == "__main__":
    main()
