#!/usr/bin/env python3
"""Annotation overlap (hg19 coords from catalog203) for pooled >=90% stretches: segdups, gaps, simple repeats,
microsat, RefSeq genes, 1000G phase3 SVs (+/-25 kb). 0 MB download."""
import csv, gzip, json, collections
A = "/workspace/ghost-dna/phase2/paper2_checks/annotations/"
M = "/workspace/ghost-dna/phase2/paper2_checks/masks/"
cat = {r["id"]: r for r in csv.DictReader(open("/workspace/ghost-dna/phase2/phase1_ref/catalog203.tsv"), delimiter="\t")}

def load_iv(path, cc, sc, ec, extra=None):
    d = collections.defaultdict(list)
    with gzip.open(path, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            try: d[p[cc]].append((int(p[sc]), int(p[ec]), extra(p) if extra else None))
            except (ValueError, IndexError): continue
    for c in d: d[c].sort()
    return d

def ov(iv, a, b):
    tot = 0; hits = []
    for s, e, x in iv:
        if e <= a or s >= b: continue
        tot += min(e, b) - max(s, a); hits.append((s, e, x))
    return tot, hits

seg = load_iv(A + "genomicSuperDups.txt.gz", 1, 2, 3, lambda p: p[7] + ":" + p[27] if len(p) > 27 else p[7])
gap = load_iv(M + "gap.txt.gz", 1, 2, 3)
sr = load_iv(M + "simpleRepeat.txt.gz", 1, 2, 3)
ms = load_iv(M + "microsat.txt.gz", 1, 2, 3)
def genes(p):
    return p[12]
gn = collections.defaultdict(list)
with gzip.open(A + "refGene.txt.gz", "rt") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        gn[p[2]].append((int(p[4]), int(p[5]), p[12] + "(" + p[1] + ")"))
for c in gn: gn[c].sort()
sv = collections.defaultdict(list)
with gzip.open(A + "1kg_phase3_sv.vcf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"): continue
        p = line.split("\t", 8)
        info = dict(kv.split("=", 1) for kv in p[7].split(";") if "=" in kv)
        pos = int(p[1]); end = int(info.get("END", pos))
        sv["chr" + p[0].replace("chr", "")].append((pos, max(end, pos + 1), info.get("SVTYPE", p[4]) + ":" + p[2]))
for c in sv: sv[c].sort()

def audit(sid):
    c = cat[sid]; ch = "chr" + c["ch"]; a, b = int(c["pos0"]), int(c["pos1"]); L = b - a
    o = {"hg19": f"{ch}:{a}-{b}"}
    t, h = ov(seg[ch], a, b); o["segdup_bp"] = t; o["segdup_frac"] = t / L; o["segdup_hits"] = [f"{x[2]} {x[0]}-{x[1]}" for x in h][:6]
    t, h = ov(seg[ch], a - 25000, b + 25000); o["segdup_bp_flank25kb"] = t
    for name, D in (("gap", gap), ("simpleRepeat", sr), ("microsat", ms)):
        t, h = ov(D[ch], a, b); o[f"{name}_bp"] = t; o[f"{name}_frac"] = t / L
    t, h = ov(gn[ch], a, b); o["genes"] = sorted(set(x[2] for x in h))
    t, h = ov(sv[ch], a, b); o["sv_overlapping"] = [f"{x[2]} {x[0]}-{x[1]}" for x in h]
    t, h = ov(sv[ch], a - 25000, b + 25000); o["sv_within_25kb"] = [f"{x[2]} {x[0]}-{x[1]}" for x in h]
    return o

if __name__ == "__main__":
    r = json.load(open("real_ge90_results.json"))
    out = {}
    for sid, x in r.items():
        if not x["derive_ok"] or not x["ge90"]["kept"]: continue
        out[sid] = audit(sid)
        o = out[sid]
        print(sid, o["hg19"], "i30=%.2f" % (x["ge90"].get("inner30_pi_within_bp", float('nan')) * 1e4),
              "segdup %.3f" % o["segdup_frac"], "flank", o["segdup_bp_flank25kb"], "gap", o["gap_bp"], "sr %.3f" % o["simpleRepeat_frac"],
              "genes", ",".join(o["genes"]), "SV", o["sv_overlapping"], "SV25", o["sv_within_25kb"])
    json.dump(out, open("annotation_overlap_ge90.json", "w"), indent=1)
