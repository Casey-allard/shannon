"""Single-column destroy-and-repair scan for the d10 fibre column set.
For each occupied first-layer coset c, remove its column, recompute allowed sets
of every coset in the 3^5 box around c (the only affected cosets), and record
the growth of allowed sets. Exact MIS is solved for all small allowed sets;
large new allowed masks are collected for separate MILP/heuristic treatment.
No floats.
"""
import json, sys, time, collections, itertools
from pathlib import Path
HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "scripts"))
from z7lib import OFF5, enc, dec, conf_pts
import numpy as np

ALL = (1 << 16807) - 1

def tk(s):
    s = s.strip()
    if s.startswith("["): s = "(" + s[1:-1] + ")"
    return tuple(int(x) for x in s.strip("()").split(", "))

def mis_exact_mask(mask):
    """Exact MIS on induced subgraph of C7^5 on the bitmask (small sets only)."""
    pts = []
    m = mask
    while m:
        b = m & -m; pts.append(dec(b.bit_length()-1)); m ^= b
    n = len(pts)
    if n == 0: return 0
    nb = [0]*n
    for i in range(n):
        pi = pts[i]
        for j in range(i+1, n):
            pj = pts[j]
            if all(min((pi[k]-pj[k]) % 7, (pj[k]-pi[k]) % 7) <= 1 for k in range(5)):
                nb[i] |= 1 << j; nb[j] |= 1 << i
    best = 0
    def rec(cand, chosen):
        nonlocal best
        if chosen + cand.bit_count() <= best: return
        if cand == 0:
            if chosen > best: best = chosen
            return
        # pick max-degree vertex in cand
        v = -1; md = -1; cc = cand
        while cc:
            b = cc & -cc; i = b.bit_length()-1; cc ^= b
            d = (nb[i] & cand).bit_count()
            if d > md: md = d; v = i
        rec(cand & ~(1 << v), chosen)
        rec(cand & ~(1 << v) & ~nb[v], chosen + 1)
    rec((1 << n) - 1, 0)
    return best

def main():
    t0 = time.time()
    with open(HERE / "outputs" / "fiber_struct_first5.json") as fh:
        S = json.load(fh)
    classes = [[tuple(y) for y in cl] for cl in S["classes"]]
    cls = {tk(k): v for k, v in S["cls"].items()}
    adj = {tk(k): [tuple(int(z) for z in x) for x in v] for k, v in S["adj"].items()}
    occ = sorted(adj)
    occ_set = set(occ)
    sizes = [len(c) for c in classes]
    cl = []
    for F in classes:
        m = 0
        for y in F:
            for off in OFF5:
                z = tuple((y[k] + off[k]) % 7 for k in range(5))
                m |= 1 << enc(z)
        cl.append(m)
    # conf_list for every coset: occupied cosets confusable with c'
    conf = collections.defaultdict(list)
    for c in occ:
        for off in OFF5:
            cp = tuple((c[k] + off[k]) % 7 for k in range(5))
            conf[cp].append(c)
    cur_size = {c: sizes[cls[c]] for c in occ}
    # current allowed for occupied (exclude own contribution)
    allowed_cur = {}
    for c in occ:
        b = 0
        for x in adj[c]: b |= cl[cls[x]]
        allowed_cur[c] = ALL & ~b
    print("precomputed", round(time.time()-t0, 2), "s", flush=True)
    # scan
    new_big_masks = collections.Counter()
    new_masks_meta = {}
    total_delta_lb = 0
    improvements = []
    per_class_stats = collections.Counter()
    small_mis_cache = {}
    for c in occ:
        box = [tuple((c[k] + off[k]) % 7 for k in range(5)) for off in OFF5]
        delta = 0
        for cp in box:
            if cp == c:
                continue
            lst = conf.get(cp, [])
            if c not in lst: continue
            rest = [x for x in lst if x != c]
            b = 0
            for x in rest: b |= cl[cls[x]]
            al = ALL & ~b
            bits = al.bit_count()
            cur = cur_size.get(cp, 0)
            if bits <= 16:
                if al not in small_mis_cache:
                    small_mis_cache[al] = mis_exact_mask(al)
                best = small_mis_cache[al]
                delta += best - cur
            else:
                # large new allowed set; record mask
                new_big_masks[al] += 1
                if al not in new_masks_meta:
                    new_masks_meta[al] = {"bits": bits, "examples": [], "cur_sizes": set()}
                if len(new_masks_meta[al]["examples"]) < 3:
                    new_masks_meta[al]["examples"].append((cp, cp in occ_set, cur))
                new_masks_meta[al]["cur_sizes"].add(cur)
                # lower bound: keep current fibre (if occupied) => gain >=0
        # own reoptimisation after removing c: allowed_cur[c] unchanged; best = cur_size[c]
        # delta currently = sum gains at other affected cosets - loss of own column
        delta -= cur_size[c]
        per_class_stats[(cls[c], delta)] += 1
        if delta > 0:
            improvements.append((c, delta))
        total_delta_lb += delta
        if total_delta_lb < 0: pass  # informational
    print("scan done", round(time.time()-t0, 1), "s; #large new masks", len(new_big_masks), flush=True)
    print("distinct delta by class:", {k: v for k, v in sorted(per_class_stats.items(), key=lambda kv: (kv[0][0], -kv[0][1])) if k[1] > -100})
    print("delta>0 count:", len(improvements), "max delta:", max([d for _, d in improvements], default=None))
    print("large new masks:")
    arr = []
    for al, cnt in sorted(new_big_masks.items(), key=lambda kv: -kv[0].bit_count()):
        meta = new_masks_meta[al]
        arr.append({"bits": al.bit_count(), "occurrences": cnt,
                    "examples": [(list(cp), bool(inocc), cur) for cp, inocc, cur in meta["examples"]],
                    "cur_sizes": sorted(meta["cur_sizes"]), "mask_hex": hex(al)})
        print("  bits", al.bit_count(), "occ", cnt, "cur_sizes", sorted(meta["cur_sizes"]), "examples", arr[-1]["examples"][:2], flush=True)
    out = {"distinct_large_new_masks": len(new_big_masks),
           "large_new_masks": arr,
           "delta_by_class": {f"{k[0]}": v for k, v in []},
           "improvements": [[list(c), d] for c, d in improvements],
           "per_class_delta_hist": {str(k): v for k, v in per_class_stats.items()}}
    (HERE / "outputs" / "one_removal_scan.json").write_text(json.dumps(out, indent=1))
    print("wrote one_removal_scan.json")

if __name__ == "__main__":
    main()
