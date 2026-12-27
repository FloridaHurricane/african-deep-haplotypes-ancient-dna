#!/usr/bin/env python3
"""Phase 4 Track 1 confirmation, Step 1: CARRIER-LEVEL re-filtering of the 28 homozygous-carrier stretches.
Instead of dropping whole stretches, drop individual homozygous carriers whose own copy is not intact.
Integrity of a homozygous carrier = fraction of full-stretch defining SNPs at which it is homozygous for the
deep allele (same measure as carrier_integrity_diagnostic.py). Cutoffs: >=70% (old Round-4 rule),
>=85%, >=90%, >=95%, and >=90% with <=5% of defining sites heterozygous for the deep allele.
A stretch is kept at a cutoff if it retains >=2 qualifying homozygous carriers. 0 MB download."""
import json, csv
import numpy as np
from scipy import stats
from inner_core_common import *

OUT = "/workspace/ghost-dna/phase4/track1_confirmation"
TAGS = ["full", "inner60", "inner40", "inner30", "inner20", "central10kb"]
CUTS = {"ge70_old": (0.70, None), "ge85": (0.85, None), "ge90": (0.90, None), "ge95": (0.95, None),
        "ge90_het5": (0.90, 0.05)}
rng = np.random.default_rng(20261220)

per_carrier, per_stretch = [], {}
for k in range(28):
    d = load(k); der, st = labels(d)
    hom = np.where(st == "hom_carrier")[0]; dr = der["def_rows"]
    deep = np.where(d["G"][dr] < 0, -1, np.where(der["deep_is_alt"][:, None], d["G"][dr], 2 - d["G"][dr]))
    info = {}
    for i in hom:
        v = deep[:, i]; ok = v >= 0
        intact = float((v[ok] == 2).mean()); het = float((v[ok] == 1).mean())
        info[i] = (intact, het)
        per_carrier.append({"id": d["id"], "sample": str(d["samples"][i]), "pop": str(d["pops"][i]),
                            "frac_def_hom_deep": intact, "frac_def_het": het, "frac_def_hom_nondeep": float((v[ok] == 0).mean())})
    per_stretch[d["id"]] = {"k": k, "n_hom_old": int(len(hom)), "carriers": info}

def stats_for(k, keep_idx):
    d = load(k); der, st = labels(d)
    st2 = st.copy()
    for i in np.where(st == "hom_carrier")[0]:
        if i not in keep_idx: st2[i] = "excluded_partial"
    W = windows(d); out = {}
    for tag in TAGS:
        if tag not in W: continue
        sel, sp = W[tag]
        s = window_stats(d, st2, sel, sp)
        out[tag] = {"pi_within_bp": s["pi_within_bp"], "dxy_bp": s["dxy_bp"], "pi_over_dxy": s["pi_over_dxy"]}
    return out

res = {"rules": {}}
for cname, (thr, hetmax) in CUTS.items():
    rows = []
    for sid, ps in per_stretch.items():
        keep = [i for i, (a, h) in ps["carriers"].items() if a >= thr - 1e-12 and (hetmax is None or h <= hetmax + 1e-12)]
        row = {"id": sid, "n_hom_old": ps["n_hom_old"], "n_hom_kept": len(keep), "kept": len(keep) >= 2}
        if len(keep) >= 2:
            s = stats_for(ps["k"], set(keep))
            for tag, v in s.items():
                for kk, vv in v.items(): row[f"{tag}_{kk}"] = vv
        rows.append(row)
    kept = [r for r in rows if r["kept"]]
    S = {"n_stretches_kept": len(kept), "n_carriers_kept": int(sum(r["n_hom_kept"] for r in rows)),
         "n_carriers_total_old": int(sum(r["n_hom_old"] for r in rows)),
         "kept_ids": [r["id"] for r in kept], "dropped_ids": [r["id"] for r in rows if not r["kept"]]}
    for tag in TAGS:
        v = np.array([r[f"{tag}_pi_within_bp"] for r in kept if f"{tag}_pi_within_bp" in r and not np.isnan(r[f"{tag}_pi_within_bp"])])
        dx = np.array([r[f"{tag}_dxy_bp"] for r in kept if f"{tag}_dxy_bp" in r and not np.isnan(r[f"{tag}_dxy_bp"])])
        if len(v) == 0: continue
        bs = [np.median(rng.choice(v, len(v))) for _ in range(5000)]
        S[tag] = {"n": int(len(v)), "median_pi_within_bp": float(np.median(v)), "mean_pi_within_bp": float(np.mean(v)),
                  "boot95_median_pi_within_bp": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                  "median_dxy_bp": float(np.median(dx)) if len(dx) else np.nan}
    res["rules"][cname] = S
    with open(f"{OUT}/carrier_refilter_per_stretch_{cname}.tsv", "w", newline="") as f:
        cols = sorted(set().union(*[r.keys() for r in rows]), key=lambda c: (c != "id", c))
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(rows)

paired = []
for sid, ps in per_stretch.items():
    allc = set(ps["carriers"])
    keep = set(i for i, (a, h) in ps["carriers"].items() if a >= 0.90 - 1e-12)
    if len(keep) >= 2 and len(keep) < len(allc):
        a = stats_for(ps["k"], allc); b = stats_for(ps["k"], keep)
        paired.append({"id": sid, "n_old": len(allc), "n_intact90": len(keep),
                       **{f"before_{t}": a[t]["pi_within_bp"] for t in a}, **{f"after_{t}": b[t]["pi_within_bp"] for t in b}})
res["paired_partial_removed_within_stretch_ge90"] = paired
for t in TAGS:
    bb = np.array([p[f"before_{t}"] for p in paired if f"before_{t}" in p]); aa = np.array([p[f"after_{t}"] for p in paired if f"after_{t}" in p])
    m = ~(np.isnan(aa) | np.isnan(bb))
    if m.sum() >= 3:
        res.setdefault("paired_summary", {})[t] = {"n": int(m.sum()), "median_before": float(np.median(bb[m])),
            "median_after": float(np.median(aa[m])), "n_decreased": int((aa[m] < bb[m]).sum()),
            "wilcoxon_p": float(stats.wilcoxon(aa[m], bb[m]).pvalue) if np.any(aa[m] != bb[m]) else 1.0}

with open(f"{OUT}/carrier_refilter_per_carrier.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(per_carrier[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(per_carrier)
fr = np.array([c["frac_def_hom_deep"] for c in per_carrier])
res["carrier_integrity_distribution"] = {"n_hom_carriers_total": int(len(fr)),
    **{f"n_intact_{int(t*100)}": int((fr >= t - 1e-12).sum()) for t in (0.70, 0.85, 0.90, 0.95)},
    "n_ge90_but_het_gt5": int(sum(1 for c in per_carrier if c["frac_def_hom_deep"] >= 0.90 and c["frac_def_het"] > 0.05))}
json.dump(res, open(f"{OUT}/carrier_refilter_results.json", "w"), indent=1, default=float)

print(json.dumps(res["carrier_integrity_distribution"]))
print("rule\tn\t" + "\t".join(TAGS))
for cname, S in res["rules"].items():
    print(cname, S["n_stretches_kept"], S["n_carriers_kept"], "/", S["n_carriers_total_old"],
          " ".join(f"{S[t]['median_pi_within_bp']*1e4:.2f}[{S[t]['boot95_median_pi_within_bp'][0]*1e4:.2f}-{S[t]['boot95_median_pi_within_bp'][1]*1e4:.2f}]" for t in TAGS if t in S), sep="\t")
    print("   dropped:", S["dropped_ids"])
print(json.dumps(res.get("paired_summary", {}), indent=1))
for p in paired: print(p["id"], p["n_old"], p["n_intact90"], *[f"{p.get('before_'+t, np.nan)*1e4:.2f}->{p.get('after_'+t, np.nan)*1e4:.2f}" for t in TAGS])
