#!/usr/bin/env python3
"""Phase 4 Track 1 diagnostic: are the 'homozygous carriers' intact deep copies across the stretch,
or partial/truncated (mosaic) copies? For each homozygous carrier, fraction of full-stretch defining SNPs
at which it is homozygous for the deep allele, and whether non-deep defining SNPs cluster at one end.
Then recompute the inner-core curve using only stretches whose homozygous carriers are all >=90% intact."""
import json
import numpy as np
from inner_core_common import *

OUT = "/workspace/ghost-dna/phase4/track1_inner_core"
curve = json.load(open(f"{OUT}/inner_core_curve.json"))["per_stretch"]
rows = []
for k in range(28):
    d = load(k); der, st = labels(d)
    hom = np.where(st == "hom_carrier")[0]; dr = der["def_rows"]
    deep = np.where(d["G"][dr] < 0, -1, np.where(der["deep_is_alt"][:, None], d["G"][dr], 2 - d["G"][dr]))
    per = []
    for i in hom:
        v = deep[:, i]; ok = v >= 0
        frac = float((v[ok] == 2).mean())
        # edge clustering: fraction of non-deep sites that lie in the outer 20% of defining sites at either end
        nd = np.where(ok & (v < 2))[0]
        n = len(v)
        edge = float(np.mean((nd < 0.2 * n) | (nd >= 0.8 * n))) if len(nd) else np.nan
        per.append({"sample": str(d["samples"][i]), "pop": str(d["pops"][i]), "frac_def_hom_deep": frac, "nondeep_edge_frac": edge})
    rows.append({"id": d["id"], "n_hom": len(hom), "min_frac_intact": min(p["frac_def_hom_deep"] for p in per),
                 "carriers": per, "all_intact_ge90": bool(all(p["frac_def_hom_deep"] >= 0.90 for p in per)),
                 "all_intact_ge95": bool(all(p["frac_def_hom_deep"] >= 0.95 for p in per))})

byid = {r["id"]: r for r in rows}
res = {}
for thr, key in ((0.90, "all_intact_ge90"), (0.95, "all_intact_ge95")):
    keep = [c for c in curve if byid[c["id"]][key]]
    S = {"n_stretches": len(keep)}
    for tag in ("full", "inner60", "inner40", "inner30", "inner20", "central10kb"):
        v = [c[f"{tag}_pi_within_bp"] for c in keep if f"{tag}_pi_within_bp" in c and not np.isnan(c[f"{tag}_pi_within_bp"])]
        dx = [c[f"{tag}_dxy_bp"] for c in keep if f"{tag}_dxy_bp" in c and not np.isnan(c[f"{tag}_dxy_bp"])]
        S[tag] = {"median_pi_within_bp": float(np.median(v)), "mean_pi_within_bp": float(np.mean(v)), "median_dxy_bp": float(np.median(dx)), "n": len(v)}
    res[f"intact_{int(thr*100)}"] = S
drop = [c for c in curve if not byid[c["id"]]["all_intact_ge90"]]
res["excluded_lt90"] = [c["id"] for c in drop]

json.dump({"per_stretch": rows, "curves_intact_only": res}, open(f"{OUT}/carrier_integrity_diagnostic.json", "w"), indent=1, default=float)
for r in rows:
    print(("OK " if r["all_intact_ge90"] else "** ") + r["id"].ljust(34), f"min={r['min_frac_intact']:.2f}",
          " ".join(f"{c['pop'][:5]}:{c['frac_def_hom_deep']:.2f}" + (f"(edge{c['nondeep_edge_frac']:.2f})" if not np.isnan(c['nondeep_edge_frac']) else "") for c in r["carriers"]))
print(json.dumps(res, indent=1))
