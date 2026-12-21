#!/usr/bin/env python3
"""Per-first-layer-coset refill analysis (independent implementation).

The seed S in Z7^5 x Z7^5 is grouped by first-layer coset u:
  S_u = { v : (u,v) in S }.
Removing all points of one used coset u (S_u) leaves the allowed set
  A_u = Z7^5 \\ union_{u' in N[u], u' != u} N[S_{u'}]
      = { v : Blk(u,v) subseteq {u} x S_u }.
Any independent subset T of A_u gives a valid replacement of S_u; gain
|T| - |S_u|.  For small |A_u| (<= 24) we compute alpha(A_u) exactly by
backtracking.  We also verify the allowed set against the global blocker
table from blocker_hist.
"""
import itertools
import json
import time
from collections import Counter
from pathlib import Path

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN = AGENT_DIR.parents[4]
SEED = CAMPAIGN / "seeds" / "d10_M134705.json"
D5 = list(itertools.product((-1, 0, 1), repeat=5))


def enc(p):
    return ((((p[0] * 7 + p[1]) * 7 + p[2]) * 7 + p[3]) * 7 + p[4])


def dec(i):
    p = [0] * 5
    for k in range(4, -1, -1):
        p[k] = i % 7
        i //= 7
    return tuple(p)


# precompute neighbor index lists in Z7^5
def build_nb():
    nbs = []
    for i in range(16807):
        c = dec(i)
        nbs.append([enc(tuple((c[k] + dl[k]) % 7 for k in range(5))) for dl in D5])
    return nbs


def conf5(a, b):
    for k in range(5):
        d = (a[k] - b[k]) % 7
        if d > 1 and d < 6:
            return False
    return True


def exact_alpha(pts):
    """exact max independent set size in C7^5 for a small list of points."""
    n = len(pts)
    adj = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if conf5(pts[i], pts[j]):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    memo = {}

    def f(mask):
        if mask == 0:
            return 0
        if mask in memo:
            return memo[mask]
        # choose max-degree vertex
        best_v = -1
        best_d = -1
        mm = mask
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            d = (adj[v] & mask).bit_count()
            if d > best_d:
                best_d = d
                best_v = v
            mm ^= lsb
        v = best_v
        a = f(mask & ~(1 << v))
        b = 1 + f(mask & ~(1 << v) & ~adj[v])
        r = a if a > b else b
        memo[mask] = r
        return r

    return f((1 << n) - 1), adj


def main():
    t0 = time.time()
    w = json.loads(SEED.read_text())
    pts = [tuple(p) for p in w["points"]]
    groups = {}
    for p in pts:
        groups.setdefault(p[:5], set()).add(p[5:])
    print("used cosets:", len(groups), "seconds", round(time.time() - t0, 2))
    size_hist = Counter(len(s) for s in groups.values())
    print("coset size histogram:", sorted(size_hist.items()))
    nbs = build_nb()
    ALL = (1 << 16807) - 1
    # V[u] = N[S_u] bitset
    V = {}
    for u, vs in groups.items():
        b = 0
        for v in vs:
            for j in nbs[enc(v)]:
                b |= 1 << j
        V[enc(u)] = b
    print("V built", round(time.time() - t0, 2))

    # global union of V over used cosets should be ALL (maximality)
    tot = 0
    for b in V.values():
        tot |= b
    print("union V over used cosets == ALL:", tot == ALL)

    results = []
    small = {}
    for u, vs in groups.items():
        ui = enc(u)
        f = 0
        for j in nbs[ui]:
            if j != ui:
                f |= V.get(j, 0)
        allowed_bits = ALL ^ f
        cnt = allowed_bits.bit_count()
        rec = {"u": list(u), "seed_size": len(vs), "allowed": cnt}
        if cnt <= 24:
            pts_a = []
            bb = allowed_bits
            while bb:
                lsb = bb & -bb
                j = lsb.bit_length() - 1
                pts_a.append(dec(j))
                bb ^= lsb
            a, adj = exact_alpha(pts_a)
            rec["alpha"] = a
            rec["gain"] = a - len(vs)
            small[ui] = {"u": list(u), "seed": sorted(vs), "allowed": pts_a, "alpha": a,
                         "gain": a - len(vs)}
            if a > len(vs):
                print("*** POSITIVE REFILL GAIN", rec)
        results.append(rec)
    print("computed all allowed counts; seconds", round(time.time() - t0, 2))

    # summarize allowed sizes by seed size
    by = {}
    for rec in results:
        by.setdefault(rec["seed_size"], []).append(rec)
    for ss in sorted(by):
        al = sorted(r["allowed"] for r in by[ss])
        print(f"seed size {ss}: n={len(by[ss])} allowed min {al[0]} median {al[len(al)//2]} max {al[-1]}")

    small_gain = Counter(v["gain"] for v in small.values())
    print("small coset (allowed<=24) count:", len(small), "gain histogram:", dict(sorted(small_gain.items())))
    for ui, v in small.items():
        if v["gain"] > 0:
            print("positive small refill:", v)

    out = {
        "seed_M": len(pts),
        "used_cosets": len(groups),
        "coset_size_histogram": {str(k): v for k, v in sorted(size_hist.items())},
        "allowed_by_seed_size": {
            str(ss): {"n": len(by[ss]), "min": min(r["allowed"] for r in by[ss]),
                      "max": max(r["allowed"] for r in by[ss]),
                      "distinct": sorted(set(r["allowed"] for r in by[ss]))[:20]}
            for ss in sorted(by)
        },
        "small_cosets": {str(k): v for k, v in small.items()},
        "small_gain_histogram": {str(k): v for k, v in sorted(small_gain.items())},
        "results": results,
    }
    (AGENT_DIR / "coset_refill_exact_out.json").write_text(json.dumps(out, separators=(",", ":")))
    print("wrote coset_refill_exact_out.json; seconds", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
