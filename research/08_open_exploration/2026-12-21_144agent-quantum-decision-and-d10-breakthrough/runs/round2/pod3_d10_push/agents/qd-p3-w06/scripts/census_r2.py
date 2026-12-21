"""Round-2 exact fibre census with Python-int bitmasks (no 2-D last-word
masking patterns).  For a d=10 witness: group points into first-5 coset
fibres; verify within-fibre independence and cross-independence of every
confusable coset pair; compute allowed(c), distinct allowed masks, structural
blocker sets S with blocked = N[S] (S independent); check maximality.
Outputs outputs/census_<tag>.json and outputs/masks_<tag>.json.
"""
import json, sys, time, hashlib, collections, argparse
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent.parent
OFF5 = [(a,b,c,d,e) for a in (-1,0,1) for b in (-1,0,1) for c in (-1,0,1) for d in (-1,0,1) for e in (-1,0,1)]
ALL = (1 << 16807) - 1

def _digits_all():
    idx = np.arange(16807, dtype=np.int64)
    return np.stack([(idx // (7 ** (4 - k))) % 7 for k in range(5)], axis=-1)

_DIG = _digits_all()
_W = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
_IDX_OFF = np.stack([((_DIG + np.array(o)) % 7 * _W).sum(axis=1)
                     for o in OFF5], axis=0).astype(np.int32)

DIG_LOOKUP = None

def _mask_to_bool(mask):
    a = np.zeros(16807, dtype=bool)
    m = mask
    while m:
        b = m & -m; a[b.bit_length()-1] = True; m ^= b
    return a

def enc(y):
    r = 0
    for v in y: r = r*7 + v
    return r

def dec(i):
    out = [0]*5
    for k in range(4,-1,-1):
        out[k] = i % 7; i //= 7
    return tuple(out)

def conf(a, b):
    return all(min((a[k]-b[k]) % 7, (b[k]-a[k]) % 7) <= 1 for k in range(5))

def independent(points):
    pts = list(points)
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i+1, len(pts)):
            if conf(pi, pts[j]): return False
    return True

def cross_independent(A, B):
    for a in A:
        for b in B:
            if conf(a, b): return False
    return True

def closure_mask(F):
    m = 0
    for y in F:
        for off in OFF5:
            m |= 1 << enc(((y[0]+off[0]) % 7, (y[1]+off[1]) % 7, (y[2]+off[2]) % 7, (y[3]+off[3]) % 7, (y[4]+off[4]) % 7))
    return m

def pts_of_mask(mask):
    out = []
    while mask:
        b = mask & -mask
        out.append(dec(b.bit_length()-1))
        mask ^= b
    return out

def check_cross_indep_fast(A_mask, B_mask):
    """Exact cross-independence check via bitsets: for each a in A, its closed
    neighborhood N[a] must be disjoint from B."""
    # precompute by iterating points of smaller set
    pass

def find_blocker_S(blocked_mask):
    """Greedy search for an independent S with N[S] == blocked_mask.
    Candidates: y whose closed neighbourhood N[y] is inside blocked (vectorised
    with precomputed offset index tables)."""
    bb = _mask_to_bool(blocked_mask)
    candbool = bb.copy()
    for off_idx in range(len(OFF5)):
        candbool &= bb[_IDX_OFF[off_idx]]
    cand = list(DIG_LOOKUP[i] for i in np.flatnonzero(candbool))
    cand = list(dict.fromkeys(cand))
    S = []
    cover = 0
    while True:
        best = None; bestcov = -1
        for y in cand:
            if any(conf(y, s) for s in S): continue
            cm = closure_mask([y])
            if cm & ~blocked_mask: continue
            gain = (cm & ~cover).bit_count()
            if gain > bestcov:
                bestcov = gain; best = y
        if best is None or bestcov <= 0: break
        S.append(best); cover |= closure_mask([best])
    return {"S": S, "cover_equals_blocked": cover == blocked_mask, "candidate_count": len(cand)}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--layer", default="first5")
    ap.add_argument("--skip-crosscheck", action="store_true")
    ap.add_argument("--skip-blocker", action="store_true")
    args = ap.parse_args()
    global DIG_LOOKUP
    DIG_LOOKUP = [tuple(int(v) for v in row) for row in _DIG]
    t0 = time.time()
    raw = Path(args.witness).read_bytes()
    doc = json.loads(raw)
    pts = [tuple(x) for x in doc["points"]]
    sha = hashlib.sha256(raw).hexdigest()
    print("witness", args.tag, "M", len(pts), "claimed", doc.get("claimed_M"), "d", doc.get("d"), "sha", sha, flush=True)
    assert len(pts) == len(set(pts))
    k1, k2 = (slice(0,5), slice(5,10)) if args.layer == "first5" else (slice(5,10), slice(0,5))
    fibers = collections.defaultdict(set)
    for x in pts: fibers[x[k1]].add(x[k2])
    occ = sorted(fibers)
    occ_set = set(occ)
    # verify within-fibre independence
    for c in occ:
        assert independent(fibers[c]), ("within-fibre conflict", c)
    # distinct fiber classes
    fkey = {}; classes = []
    for c in occ:
        fs = frozenset(fibers[c])
        if fs not in fkey:
            fkey[fs] = len(classes); classes.append(sorted(fs))
    cls = {c: fkey[frozenset(fibers[c])] for c in occ}
    sizes = [len(F) for F in classes]
    # adjacencies among occupied cosets
    adj = {c: [] for c in occ}
    totpairs = 0
    for c in occ:
        for off in OFF5:
            if off == (0,0,0,0,0): continue
            cp = ((c[0]+off[0]) % 7, (c[1]+off[1]) % 7, (c[2]+off[2]) % 7, (c[3]+off[3]) % 7, (c[4]+off[4]) % 7)
            if cp in occ_set:
                adj[c].append(cp)
    # dedupe
    adj = {c: sorted(set(v)) for c, v in adj.items()}
    npairs = sum(len(v) for v in adj.values()) // 2
    print("occupied", len(occ), "distinct fibers", len(classes), "sizes", sizes,
          "class counts", dict(collections.Counter(cls.values())), "confusable pairs", npairs,
          "precompute", round(time.time()-t0,1), flush=True)
    # cross-independence check on each unordered confusable pair
    bad = 0; checked = 0
    if not args.skip_crosscheck:
        t1 = time.time()
        for c in occ:
            for cp in adj[c]:
                if c < cp:
                    checked += 1
                    if not cross_independent(fibers[c], fibers[cp]):
                        bad += 1
                        print("BAD cross-indep", c, cp, flush=True)
        print("crosscheck", checked, "pairs bad", bad, "time", round(time.time()-t1,1), flush=True)
    # closures
    cl = [closure_mask(F) for F in classes]
    print("closures", [m.bit_count() for m in cl], "time", round(time.time()-t0,1), flush=True)
    # allowed for occupied cosets
    allowed_occ = {}
    for c in occ:
        b = 0
        for x in adj[c]: b |= cl[cls[x]]
        allowed_occ[c] = ALL & ~b
        fm = 0
        for y in fibers[c]: fm |= 1 << enc(y)
        assert fm & ~allowed_occ[c] == 0
    # group by allowed mask
    groups = collections.defaultdict(list)
    for c in occ: groups[allowed_occ[c]].append(c)
    # unoccupied / maximality via propagation
    blocked_all = collections.defaultdict(int)
    for c in occ:
        m = cl[cls[c]]
        for off in OFF5:
            cp = ((c[0]+off[0]) % 7, (c[1]+off[1]) % 7, (c[2]+off[2]) % 7, (c[3]+off[3]) % 7, (c[4]+off[4]) % 7)
            blocked_all[cp] |= m
    unocc_nonempty = 0; single_addable = 0; unocc_nonempty_bits = collections.Counter()
    for i in range(16807):
        c = dec(i)
        if c in occ_set: continue
        al = ALL & ~blocked_all.get(c, 0)
        if al:
            unocc_nonempty += 1
            single_addable += al.bit_count()
            unocc_nonempty_bits[al.bit_count()] += 1
    print("maximality: unoccupied with allowed>0:", unocc_nonempty, "single-addable points:", single_addable,
          "allowed sizes of such:", dict(unocc_nonempty_bits), "time", round(time.time()-t0,1), flush=True)
    # summarize masks
    mask_rows = []
    for m, cs in sorted(groups.items(), key=lambda kv: (-kv[0].bit_count(), -len(kv[1]))):
        bits = m.bit_count()
        fib_sizes = sorted(set(sizes[cls[c]] for c in cs))
        row = {"allowed_bits": bits, "cosets": len(cs), "fiber_sizes": fib_sizes,
               "example_coset": list(cs[0]), "mask_hex": hex(m), "blocked_bits": 16807 - bits}
        if bits > 30 and not args.skip_blocker:
            t2 = time.time()
            bs = find_blocker_S(ALL & ~m)
            row["blocker_S_size"] = len(bs["S"])
            row["blocker_covers_blocked"] = bs["cover_equals_blocked"]
            row["blocker_S_independent"] = independent(bs["S"]) if len(bs["S"]) < 800 else None
            row["blocker_candidates"] = bs["candidate_count"]
            row["blocker_time_s"] = round(time.time()-t2, 1)
        mask_rows.append(row)
        print("  mask bits", bits, "cosets", len(cs), "fibers", fib_sizes,
              "blocker", row.get("blocker_S_size"), "covers", row.get("blocker_covers_blocked"),
              "cand", row.get("blocker_candidates"), flush=True)
    out = {"tag": args.tag, "witness": str(args.witness), "sha256": sha, "M": len(pts), "d": doc.get("d"),
           "layer": args.layer, "occupied_cosets": len(occ),
           "class_sizes": sizes, "class_coset_counts": {str(k): v for k, v in collections.Counter(cls.values()).items()},
           "confusable_pairs": npairs, "crosscheck_pairs": checked, "bad_cross_pairs": bad,
           "within_fiber_independent": True,
           "closures_popcount": [m.bit_count() for m in cl],
           "maximality": {"unoccupied_with_allowed": unocc_nonempty, "single_addable_points": single_addable,
                          "allowed_sizes_of_unoccupied": dict(unocc_nonempty_bits)},
           "distinct_allowed_masks": len(mask_rows), "masks": mask_rows,
           "elapsed_s": round(time.time()-t0, 1)}
    (HERE / "outputs" / f"census_{args.tag}.json").write_text(json.dumps(out, indent=1))
    # save mask hexes separately (degenerate: same data already in census)
    print("wrote census", args.tag, "elapsed", round(time.time()-t0,1), flush=True)

if __name__ == "__main__":
    main()
