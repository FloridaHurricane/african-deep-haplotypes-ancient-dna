#!/usr/bin/env python3
"""Phase 4 Track 1 confirmation, Step 2: targeted HGDP tabix fetch of held-out stretch intervals (catalog GRCh38
span, NO flanks). Same parsing as fetch_28_exact.py. Nothing raw is written to disk; only compact .npz.
Tracks exact downloaded bytes; aborts before a fetch that would exceed the 150 MB cap."""
import sys, os, json, time, csv
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tbi_http

OUT = "/workspace/ghost-dna/phase4/track1_confirmation"
NPZ = f"{OUT}/heldout_npz"; os.makedirs(NPZ, exist_ok=True)
CAP = 150_000_000
NSEL = int(sys.argv[1]) if len(sys.argv) > 1 else 20
POPS = ["San", "Mbuti", "Biaka", "Mandenka", "Yoruba", "BantuKenya", "BantuSouthAfrica"]
U = "https://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/hgdp_wgs.20190516.full.chr%s.vcf.gz"

pop = {}
with open("/workspace/ghost-dna/phase2/paper2_checks/final_3checks/hgdp_meta.txt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    i_s, i_p = hdr.index("sample"), hdr.index("population")
    for ln in f:
        p = ln.rstrip("\n").split("\t")
        if len(p) > max(i_s, i_p): pop[p[i_s]] = p[i_p]

cand = list(csv.DictReader(open(f"{OUT}/heldout_candidates_top30.tsv"), delimiter="\t"))
start = int(sys.argv[2]) if len(sys.argv) > 2 else 0
loci = [{"id": r["id"], "ch": str(r["ch"]), "s38": int(r["b38"]), "e38": int(r["e38"]), "cat": r["cat"], "f": float(r["f_blk_afr"])}
        for r in cand[start:start + NSEL]]

chroms = sorted(set(x["ch"] for x in loci), key=int)
tbis, cols, names, pops_of, dl_bytes = {}, {}, {}, {}, {}
def prep(ch):
    t, d1 = tbi_http.load_tbi((U % ch) + ".tbi")
    h, d2 = tbi_http.fetch_vcf_header(U % ch)
    s = h[9:]
    idx = [i for i, x in enumerate(s) if pop.get(x) in POPS]
    return ch, t, idx, [s[i] for i in idx], [pop[s[i]] for i in idx], d1 + d2
with ThreadPoolExecutor(8) as ex:
    for ch, t, idx, nm, pp, d in ex.map(prep, chroms):
        tbis[ch], cols[ch], names[ch], pops_of[ch] = t, idx, nm, pp
        dl_bytes[ch] = d
base = sum(dl_bytes.values())
print(f"index+header bytes {base:,} over {len(chroms)} chromosomes", flush=True)

def fetch(k_x):
    k, x = k_x
    ch = x["ch"]
    lines, dl = tbi_http.fetch_vcf_region(U % ch, tbis[ch], "chr" + ch, x["s38"], x["e38"])
    pos, ref, alt, anc, filt, G, GQ, DP = [], [], [], [], [], [], [], []
    idx = cols[ch]
    for ln in lines:
        p = ln.split("\t")
        if len(p[3]) != 1 or "," in p[4] or len(p[4]) != 1: continue
        aa = "."
        for kv in p[7].split(";"):
            if kv.startswith("AA_chimp="): aa = kv[9:]
        fmt = p[8].split(":")
        igq = fmt.index("GQ") if "GQ" in fmt else None
        idp = fmt.index("DP") if "DP" in fmt else None
        g = np.empty(len(idx), np.int8); q = np.full(len(idx), -1, np.int16); dp = np.full(len(idx), -1, np.int16)
        for j, i in enumerate(idx):
            f = p[9 + i].split(":")
            gt = f[0]
            a, b = gt[0], gt[2] if len(gt) > 2 else "."
            g[j] = -1 if (a == "." or b == ".") else (a != "0") + (b != "0")
            if igq is not None and len(f) > igq and f[igq] not in (".", ""): q[j] = min(int(f[igq]), 32000)
            if idp is not None and len(f) > idp and f[idp] not in (".", ""): dp[j] = min(int(f[idp]), 32000)
        pos.append(int(p[1])); ref.append(p[3]); alt.append(p[4]); anc.append(aa); filt.append(p[6])
        G.append(g); GQ.append(q); DP.append(dp)
    del lines
    n = len(idx)
    np.savez_compressed(f"{NPZ}/heldout_{k:02d}.npz", pos=np.array(pos), ref=np.array(ref), alt=np.array(alt),
                        anc=np.array(anc), filt=np.array(filt),
                        G=np.vstack(G) if G else np.zeros((0, n), np.int8),
                        GQ=np.vstack(GQ) if GQ else np.zeros((0, n), np.int16),
                        DP=np.vstack(DP) if DP else np.zeros((0, n), np.int16),
                        samples=np.array(names[ch]), pops=np.array(pops_of[ch]),
                        meta=np.array([x["id"], ch, x["s38"], x["e38"]], dtype=object))
    return k, x["id"], ch, len(pos), dl

t0 = time.time()
tot = base
res = []
aborted = False
# sequential so the cap is enforced before each request; bytes counted exactly
for kx in enumerate(loci):
    if tot > CAP - 12_000_000:   # leave margin for one locus (~6-8 MB); hard cap 150 MB
        print("STOP: approaching 150 MB cap", tot, flush=True); aborted = True; break
    r = fetch(kx); res.append(r); tot += r[4]
    print(r, "cumulative", tot, flush=True)
    if tot > CAP:
        print("ABORT: cap exceeded", flush=True); aborted = True; break
print(f"TOTAL downloaded {tot:,} bytes = {tot/1e6:.2f} MB | {time.time()-t0:.0f}s")
json.dump({"total_bytes": tot, "total_MB": tot / 1e6, "index_header_bytes": base, "flank_bp_each_side": 0,
           "per_locus": sorted(res), "n_chromosomes": len(chroms), "n_requested": len(loci), "stopped_early": aborted,
           "cap_bytes": CAP}, open(f"{OUT}/heldout_fetch_log.json", "w"), indent=1)
