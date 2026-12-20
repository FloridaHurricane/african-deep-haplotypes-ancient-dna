#!/usr/bin/env python3
"""Phase 4 Track 1 confirmation, Step 2: apply the SAME carrier definitions and the pre-registered carrier-level
>=90% intact rule (vs old >=70%) to the 20 held-out stretches. Identical code path to carrier_refilter.py."""
import json, csv, glob
import numpy as np
from scipy import stats
import inner_core_common as ic
from inner_core_common import labels, windows, window_stats

OUT = "/workspace/ghost-dna/phase4/track1_confirmation"
NPZ = f"{OUT}/heldout_npz"
TAGS = ["full", "inner60", "inner40", "inner30", "inner20", "central10kb"]
CUTS = {"ge70_old": (0.70, None), "ge85": (0.85, None), "ge90": (0.90, None), "ge95": (0.95, None), "ge90_het5": (0.90, 0.05)}
rng = np.random.default_rng(20261221)

def load(path):
    z = np.load(path, allow_pickle=True); m = list(z["meta"])
    return {"id": str(m[0]), "ch": str(m[1]), "s38": int(m[2]), "e38": int(m[3]), "pos": z["pos"],
            "ref": z["ref"], "alt": z["alt"], "anc": z["anc"], "filt": z["filt"],
            "G": z["G"].astype(np.int16), "GQ": z["GQ"].astype(np.int32), "DP": z["DP"].astype(np.int32),
            "samples": z["samples"], "pops": z["pops"]}

files = sorted(glob.glob(f"{NPZ}/heldout_*.npz"))
data = {}; per_carrier = []; status_rows = []
for p in files:
    d = load(p)
    der = ic.hc.derive(d)
    if der is None:
        status_rows.append({"id": d["id"], "derive_ok": False}); continue
    st, fc, fh, deep_all = ic.hc.carrier_status(d, der)
    hom = np.where(st == "hom_carrier")[0]
    dr = der["def_rows"]
    deep = np.where(d["G"][dr] < 0, -1, np.where(der["deep_is_alt"][:, None], d["G"][dr], 2 - d["G"][dr]))
    info = {}
    for i in hom:
        v = deep[:, i]; ok = v >= 0
        intact = float((v[ok] == 2).mean()); het = float((v[ok] == 1).mean())
        info[int(i)] = (intact, het)
        per_carrier.append({"id": d["id"], "sample": str(d["samples"][i]), "pop": str(d["pops"][i]),
                            "frac_def_hom_deep": intact, "frac_def_het": het})
    data[d["id"]] = {"d": d, "st": st, "carriers": info}
    status_rows.append({"id": d["id"], "derive_ok": True, "n_def": int(len(dr)), "n_hom_carrier_ge70": int(len(hom)),
                        "n_het_carrier": int((st == "het_carrier").sum()), "n_non_carrier": int((st == "non_carrier").sum()),
                        "hom_pops": ",".join(str(d["pops"][i]) for i in hom),
                        "min_intact": min((a for a, h in info.values()), default=np.nan)})

def stats_for(sid, keep):
    D = data[sid]; d = D["d"]; st = D["st"].copy()
    for i in np.where(D["st"] == "hom_carrier")[0]:
        if i not in keep: st[i] = "excluded_partial"
    W = windows(d); out = {}
    for tag in TAGS:
        if tag not in W: continue
        sel, sp = W[tag]
        s = window_stats(d, st, sel, sp)
        out[tag] = {"pi_within_bp": s["pi_within_bp"], "dxy_bp": s["dxy_bp"]}
    return out

res = {"n_fetched": len(files), "status": status_rows, "rules": {}}
per_stretch_rows = []
for cname, (thr, hetmax) in CUTS.items():
    rows = []
    for sid, D in data.items():
        keep = set(i for i, (a, h) in D["carriers"].items() if a >= thr - 1e-12 and (hetmax is None or h <= hetmax + 1e-12))
        row = {"rule": cname, "id": sid, "n_hom_old": len(D["carriers"]), "n_hom_kept": len(keep), "kept": len(keep) >= 2}
        if len(keep) >= 2:
            for tag, v in stats_for(sid, keep).items():
                for kk, vv in v.items(): row[f"{tag}_{kk}"] = vv
        rows.append(row)
    per_stretch_rows += rows
    kept = [r for r in rows if r["kept"]]
    S = {"n_stretches_ge2_hom_old": sum(1 for r in rows if r["n_hom_old"] >= 2), "n_stretches_kept": len(kept),
         "kept_ids": [r["id"] for r in kept]}
    for tag in TAGS:
        v = np.array([r[f"{tag}_pi_within_bp"] for r in kept if f"{tag}_pi_within_bp" in r and not np.isnan(r[f"{tag}_pi_within_bp"])])
        dx = np.array([r[f"{tag}_dxy_bp"] for r in kept if f"{tag}_dxy_bp" in r and not np.isnan(r[f"{tag}_dxy_bp"])])
        if len(v) == 0: continue
        bs = [np.median(rng.choice(v, len(v))) for _ in range(5000)] if len(v) > 1 else [v[0]]
        S[tag] = {"n": int(len(v)), "median_pi_within_bp": float(np.median(v)), "mean_pi_within_bp": float(np.mean(v)),
                  "boot95_median_pi_within_bp": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                  "median_dxy_bp": float(np.median(dx)) if len(dx) else np.nan,
                  "values": [float(x) for x in v]}
    res["rules"][cname] = S

# paired within-stretch: stretches with >=2 intact(>=90%) carriers that lost >=1 partial carrier
paired = []
for sid, D in data.items():
    allc = set(D["carriers"]); keep = set(i for i, (a, h) in D["carriers"].items() if a >= 0.90 - 1e-12)
    if len(keep) >= 2 and len(keep) < len(allc):
        a = stats_for(sid, allc); b = stats_for(sid, keep)
        paired.append({"id": sid, "n_old": len(allc), "n_intact90": len(keep),
                       **{f"before_{t}": a[t]["pi_within_bp"] for t in a}, **{f"after_{t}": b[t]["pi_within_bp"] for t in b}})
res["paired_ge90"] = paired

with open(f"{OUT}/heldout_per_stretch_by_rule.tsv", "w", newline="") as f:
    cols = ["rule", "id", "n_hom_old", "n_hom_kept", "kept"] + [f"{t}_{k}" for t in TAGS for k in ("pi_within_bp", "dxy_bp")]
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore"); w.writeheader(); w.writerows(per_stretch_rows)
with open(f"{OUT}/heldout_status.tsv", "w", newline="") as f:
    cols = sorted(set().union(*[r.keys() for r in status_rows]), key=lambda c: (c != "id", c))
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(status_rows)
if per_carrier:
    with open(f"{OUT}/heldout_per_carrier.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per_carrier[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(per_carrier)
json.dump(res, open(f"{OUT}/heldout_replication_results.json", "w"), indent=1, default=float)

for r in status_rows: print(r)
for cname, S in res["rules"].items():
    print(cname, "kept", S["n_stretches_kept"], " | ".join(f"{t} {S[t]['median_pi_within_bp']*1e4:.2f} (n={S[t]['n']})" for t in TAGS if t in S))
for p in paired: print(p["id"], p["n_old"], p["n_intact90"], *[f"{p.get('before_'+t, np.nan)*1e4:.2f}->{p.get('after_'+t, np.nan)*1e4:.2f}" for t in TAGS])
for c in per_carrier: print("  carrier", c["id"], c["pop"], f"{c['frac_def_hom_deep']:.2f}", f"het {c['frac_def_het']:.2f}")
