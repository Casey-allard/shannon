"""Analyze the Round-2 d=6 M=1120 seed: independence, coverage, cover-set
structure and freed-pool sizes for single-cover-set destroy moves.

Uses submask enumeration over the cover-set dictionary (fast, exact) instead of
scanning all 117,649 vertices per R."""
import json
import os
import sys
import time
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d6lib as L

START = os.path.abspath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))


def main():
    t0 = time.time()
    pts, obj, sha = L.load_witness_points(START)
    pts = [tuple(int(x) for x in p) for p in pts]
    M = len(pts)
    print(f"start={START} sha256={sha}", flush=True)
    print(f"M={M} claimed={obj.get('claimed_M')} d={len(pts[0])} kind={obj.get('kind')} witness_id={obj.get('witness_id')}", flush=True)
    assert sha.startswith("ed86c4fe")
    ids = sorted(L.encode(p) for p in pts)
    assert len(set(ids)) == M
    bad = 0
    for i in range(M):
        a = pts[i]
        for j in range(i + 1, M):
            b = pts[j]
            ok = False
            for k in range(L.D):
                diff = abs(a[k] - b[k])
                diff = min(diff, L.BASE - diff)
                if diff >= 2:
                    ok = True
                    break
            if not ok:
                bad += 1
    print(f"direct pairwise conflicting pairs={bad} (pairs={M*(M-1)//2}) elapsed={time.time()-t0:.2f}s", flush=True)
    assert bad == 0

    t1 = time.time()
    covers = L.build_covers(ids)
    print(f"covers built shape={covers.shape} in {time.time()-t1:.2f}s", flush=True)
    dt, _ = L.get_dt()
    # coverage counts: popcount of cover bitmask per vertex; quick via unpackbits on uint8 view
    cov_bytes = covers.view(np.uint8).reshape(L.N, -1)
    cnt = np.unpackbits(cov_bytes, axis=1).sum(axis=1).astype(np.int16)
    print("sum(cnt)=%d expected M*729=%d match=%s" % (int(cnt.sum()), M * L.BALL, int(cnt.sum()) == M * L.BALL), flush=True)
    hist = {int(k): int(v) for k, v in enumerate(np.bincount(cnt.astype(np.int64))) if v}
    print("coverage histogram:", hist, flush=True)
    free = np.flatnonzero(cnt == 0)
    print("free vertices cnt==0:", len(free), "max cnt:", int(cnt.max()), flush=True)

    t2 = time.time()
    by_cover = {}
    cw = covers
    for v in range(L.N):
        row = cw[v]
        key = 0
        for w in range(cw.shape[1]):
            key |= int(row[w]) << (64 * w)
        lst = by_cover.get(key)
        if lst is None:
            by_cover[key] = [v]
        else:
            lst.append(v)
    print(f"grouped {L.N} vertices into {len(by_cover)} distinct cover sets in {time.time()-t2:.2f}s", flush=True)
    sizes = Counter(k.bit_count() for k in by_cover)
    print("distinct cover sets by size:", dict(sorted(sizes.items())), flush=True)
    gcount = Counter(len(vs) for vs in by_cover.values())
    print("group-size histogram:", dict(sorted(gcount.items())[:20]), flush=True)
    weighted = Counter()
    for k, vs in by_cover.items():
        weighted[k.bit_count()] += len(vs)
    print("vertex-weighted cover size histogram:", dict(sorted(weighted.items())), flush=True)

    # Freed-pool extras for each distinct cover set R via submask enumeration.
    t3 = time.time()
    ex_hist = {}
    skipped = []
    n_done = 0
    for Rint in by_cover:
        c = Rint.bit_count()
        if c > 12:
            skipped.append((Rint, c))
            continue
        tot = 0
        sub = Rint
        while sub:
            lst = by_cover.get(sub)
            if lst is not None:
                tot += len(lst)
            sub = (sub - 1) & Rint
        ex = tot - c
        ex_hist.setdefault(c, Counter())[ex] += 1
        n_done += 1
    print(f"extras computed for {n_done} cover sets (c<=12) in {time.time()-t3:.2f}s; skipped c>12: {len(skipped)} {Counter(c for _,c in skipped)}", flush=True)
    for c in sorted(ex_hist):
        h = ex_hist[c]
        print(f"  c={c}: n={sum(h.values())} max_extra={max(h)} top={sorted(h.items(), key=lambda kv:-kv[1])[:10]}", flush=True)
    out = {
        "start": START,
        "start_sha256": sha,
        "M": M,
        "d": L.D,
        "conflicts_direct": bad,
        "pairs": M * (M - 1) // 2,
        "coverage_histogram": hist,
        "free_vertices_cnt0": int(len(free)),
        "max_coverage_count": int(cnt.max()),
        "distinct_cover_sets": len(by_cover),
        "distinct_cover_sets_by_size": {int(k): int(v) for k, v in sorted(sizes.items())},
        "group_size_histogram": {int(k): int(v) for k, v in sorted(gcount.items())},
        "freed_extras_by_cover_size": {
            str(c): {"count_cover_sets": sum(ex_hist[c].values()), "max_extra": max(ex_hist[c]), "hist": {int(k): int(v) for k, v in sorted(ex_hist[c].items())}}
            for c in sorted(ex_hist)
        },
        "skipped_cover_sets_c_gt_12": [[int(R), int(c)] for R, c in skipped],
        "elapsed_sec": time.time() - t0,
    }
    with open(os.path.join(HERE, "outputs", "seed6_analysis.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(f"elapsed {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
