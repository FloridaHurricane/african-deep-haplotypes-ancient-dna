#!/usr/bin/env python3
"""Sensitivity: inner-30% pi_within/bp among >=90% intact carriers using PASS-filter sites only vs all sites. 0 MB."""
import sys, json, numpy as np
sys.path.insert(0, ".")
from real_ge90 import *
r = json.load(open("real_ge90_results.json"))
out = []
for d in all_stretches():
    x = r[d["id"]]
    if not x["derive_ok"] or not x["ge90"]["kept"]: continue
    keep = x["ge90"]["kept_idx"]; s, e = d["s38"], d["e38"]; L = e - s
    res = {"id": d["id"], "source": x["source"], "n_intact90": len(keep), "inner30_all": x["ge90"]["inner30_pi_within_bp"]}
    for nm, (lo, hi, wbp) in {"inner30": (s + 0.35 * L, e - 0.35 * L, 0.3 * L), "full": (s, e, L)}.items():
        for pf in (False, True):
            m = (d["pos"] >= lo) & (d["pos"] <= hi)
            if pf: m &= d["filt"] == "PASS"
            rows = np.where(m)[0]
            G = d["G"][np.ix_(rows, keep)].astype(float); G[G < 0] = np.nan; P = (G / 2).T
            vals = []
            for a in range(len(keep)):
                for b in range(a + 1, len(keep)):
                    xx, yy = P[a], P[b]; ok = ~(np.isnan(xx) | np.isnan(yy))
                    if ok.sum(): vals.append(np.mean(xx[ok] * (1 - yy[ok]) + yy[ok] * (1 - xx[ok])))
            res[f"{nm}_{'pass' if pf else 'all'}_recalc"] = float(np.mean(vals) * len(rows) / wbp) if vals else np.nan
            res[f"{nm}_{'pass' if pf else 'all'}_nsites"] = int(len(rows))
    out.append(res)
json.dump(out, open("passonly_sensitivity.json", "w"), indent=1)
for o in out:
    flag = "OUT" if o["inner30_all"] > 4e-4 else "   "
    print(flag, o["id"][18:].ljust(16), "i30 all %.2f (recalc %.2f) PASS-only %.2f  sites %d->%d | full all %.2f PASS %.2f" % (
        o["inner30_all"] * 1e4, o["inner30_all_recalc"] * 1e4, o["inner30_pass_recalc"] * 1e4, o["inner30_all_nsites"], o["inner30_pass_nsites"],
        o["full_all_recalc"] * 1e4, o["full_pass_recalc"] * 1e4))
for src in ("original28", "heldout20", None):
    oo = [o for o in out if src is None or o["source"] == src]
    print(src, "n", len(oo), "median inner30 all %.2f  PASS-only %.2f" % (np.median([o["inner30_all_recalc"] for o in oo]) * 1e4, np.median([o["inner30_pass_recalc"] for o in oo]) * 1e4),
          "n>4e-4 all", sum(o["inner30_all_recalc"] > 4e-4 for o in oo), "PASS", sum(o["inner30_pass_recalc"] > 4e-4 for o in oo))
