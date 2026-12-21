#!/usr/bin/env python3
"""Twisted-union search: S union g(S) for automorphisms g of C7^{⊠4}.

S and g(S) are each independent of size 108.  Their union's conflict graph is
bipartite (edges only between the two copies, after removing the intersection),
so alpha(S union g(S)) is computed exactly by Konig's theorem:
    alpha = |S union g(S)| - maximum_matching.
If the union is larger than 108, the exact set is extracted from a maximum
matching / minimum vertex cover, then double-verified.

Aut group used: each coordinate independently may be reflected and translated,
and the four coordinates may be arbitrarily permuted:
  (x_0..x_3) -> (eps_j * x_{perm[j]} + t_j) mod 7.
"""
from __future__ import annotations

import argparse
import datetime as dt
import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

import z7lib as z

sys.setrecursionlimit(10000)


def max_matching_and_cover(L: list[int], R: list[int], closed: list[int]):
    """Exact maximum matching in bipartite conflict graph (L,R)."""
    nr = len(R)
    rpos = {g: j for j, g in enumerate(R)}
    nbr: list[list[int]] = []
    for a in L:
        gm = closed[a]
        row = []
        for j, b in enumerate(R):
            if (gm >> b) & 1:
                row.append(j)
        nbr.append(row)
    matchR = [-1] * nr
    matchL = [-1] * len(L)
    seen = [0] * nr
    epoch = 0

    def dfs(i: int) -> bool:
        for j in nbr[i]:
            if seen[j] == epoch:
                continue
            seen[j] = epoch
            old = matchR[j]
            if old == -1 or dfs(old):
                matchR[j] = i
                matchL[i] = j
                return True
        return False

    matching = 0
    for i in range(len(L)):
        epoch += 1
        if dfs(i):
            matching += 1
    # Konig alternating reachability: unmatched L -> nonmatching edges R -> matching edges L.
    ZL = [False] * len(L)
    ZR = [False] * nr
    stack = []
    for i in range(len(L)):
        if matchL[i] == -1:
            ZL[i] = True
            stack.append(i)
    while stack:
        i = stack.pop()
        for j in nbr[i]:
            if matchL[i] == j:
                continue
            if not ZR[j]:
                ZR[j] = True
                k = matchR[j]
                if k != -1 and not ZL[k]:
                    ZL[k] = True
                    stack.append(k)
    # Complement of min vertex cover {(L\ZL) U (R intersect ZR)} is maximum independent set.
    indep = [L[i] for i in range(len(L)) if ZL[i]] + [R[j] for j in range(nr) if not ZR[j]]
    assert len(indep) == len(L) + nr - matching
    return matching, indep, nbr, matchL, matchR, ZL, ZR


def image_ids(seed_pts, signs, perm, trans, closed=None):
    ids = []
    for p in seed_pts:
        q = tuple((signs[j] * p[perm[j]] + trans[j]) % z.N for j in range(z.D))
        ids.append(z.encode(q))
    return ids


def evaluate_image(seed_ids, seed_set, img_ids, closed):
    img_set = set(img_ids)
    overlap = seed_set & img_set
    L = [v for v in seed_ids if v not in overlap]
    R = [v for v in img_ids if v not in overlap]
    matching, indep, nbr, matchL, matchR, ZL, ZR = max_matching_and_cover(L, R, closed)
    union_common = list(overlap)
    full_indep = sorted(set(union_common + indep))
    assert len(full_indep) == 108 + len(R) - matching
    return {
        "image_size": len(img_ids),
        "overlap": len(overlap),
        "left_unique": len(L),
        "right_unique": len(R),
        "max_matching": matching,
        "union_alpha": len(full_indep),
        "full_independent_ids": full_indep,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["translations", "sampled_autos"], default="translations")
    ap.add_argument("--sample-count", type=int, default=20000)
    ap.add_argument("--rng-seed", type=int, default=20261221)
    ap.add_argument("--input", default=None, help="Optional witness JSON to use instead of seed")
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()
    t0 = time.time()
    ts = dt.datetime.now(dt.timezone.utc).isoformat()
    closed = z.build_closed_masks()
    if args.input:
        w = json.loads(Path(args.input).read_text(encoding="utf-8"))
        pts = [tuple(p) for p in w["points"]]
        base_ids = [z.encode(p) for p in pts]
        base_label = args.input
    else:
        pts = z.parse_seed()
        base_ids = [z.encode(p) for p in pts]
        base_label = "seeds/d4_M108.txt"
    base_set = set(base_ids)
    assert len(base_set) == len(base_ids)
    base_ver = z.verify_ids_double(base_ids, closed)
    assert base_ver["both_zero_conflict"]

    best_alpha = len(base_ids)
    best_ids = base_ids[:]
    best_desc = None
    hist_alpha = Counter()
    tested = 0
    improved_examples = []
    if args.mode == "translations":
        params = [((1, 1, 1, 1), (0, 1, 2, 3), t) for t in itertools.product(range(z.N), repeat=z.D)]
    else:
        import random
        rng = random.Random(args.rng_seed)
        signs_all = list(itertools.product((1, -1), repeat=z.D))
        perms_all = list(itertools.permutations(range(z.D)))
        for _ in range(args.sample_count):
            signs = rng.choice(signs_all)
            perm = rng.choice(perms_all)
            trans = tuple(rng.randrange(z.N) for _ in range(z.D))
            params.append((signs, perm, trans))
    for signs, perm, trans in params:
        img_ids = image_ids(pts, signs, perm, trans, closed)
        if len(set(img_ids)) != len(img_ids):
            continue
        ev = evaluate_image(base_ids, base_set, img_ids, closed)
        tested += 1
        a = ev["union_alpha"]
        hist_alpha[a] += 1
        if a > best_alpha:
            best_alpha = a
            best_ids = ev["full_independent_ids"]
            best_desc = {
                "signs": list(signs), "perm": list(perm), "translation": list(trans),
                "overlap": ev["overlap"], "max_matching": ev["max_matching"],
                "left_unique": ev["left_unique"], "right_unique": ev["right_unique"],
            }
            ver = z.verify_ids_double(best_ids, closed)
            assert ver["both_zero_conflict"], ver
            improved_examples.append({"alpha": a, "automorphism": best_desc, "verification": ver})
            print(f"IMPROVED alpha={a} after {tested} tests: {best_desc}", flush=True)
        elif a > len(base_ids):
            improved_examples.append({"alpha": a, "automorphism": {"signs": list(signs), "perm": list(perm), "translation": list(trans)}, "overlap": ev["overlap"], "max_matching": ev["max_matching"]})
    final_ver = z.verify_ids_double(best_ids, closed)
    assert final_ver["both_zero_conflict"]
    tag = args.tag or args.mode
    out = {
        "script": "scan_twisted.py",
        "timestamp_utc": ts,
        "mode": args.mode,
        "base": base_label,
        "base_M": len(base_ids),
        "base_sha256_or_seed": z.seed_sha256() if not args.input else None,
        "automorphisms_tested": tested,
        "rng_seed": args.rng_seed if args.mode == "sampled_autos" else None,
        "sample_count": args.sample_count if args.mode == "sampled_autos" else None,
        "histogram_union_alpha": {str(k): v for k, v in sorted(hist_alpha.items())},
        "best_M": best_alpha,
        "best_over_108": best_alpha > 108,
        "best_ge_113": best_alpha >= 113,
        "best_automorphism": best_desc,
        "improved_examples_first_20": improved_examples[:20],
        "final_verification": final_ver,
        "elapsed_s": time.time() - t0,
    }
    if best_alpha > len(base_ids):
        pts_out = [list(z.decode(i)) for i in best_ids]
        wf = z.HERE / f"lq-p3-w20-discrete_z7-d4-M{best_alpha}-v1.json"
        out["witness_file"] = str(wf)
        z.write_json(wf, {
            "witness_id": f"lq-p3-w20-d4-M{best_alpha}-v1",
            "kind": "discrete_z7",
            "d": 4,
            "claimed_M": best_alpha,
            "points": pts_out,
            "source": {"pod": "pod3_blowup", "agent": "lq-p3-w20", "method": "twisted union with automorphic image; exact bipartite matching (Konig) maximum independent set"},
            "notes": f"Best exact independent set in S union g(S), g={best_desc}; verified by centers-bitset closed-neighborhood and direct pairwise methods.",
        })
    outp = z.HERE / f"twisted_{tag}.json"
    z.write_json(outp, out)
    print(json.dumps({k: v for k, v in out.items() if k not in ("final_verification", "improved_examples_first_20")}, indent=2))
    print("final_verification:", final_ver["both_zero_conflict"], "M=", final_ver["M"])


if __name__ == "__main__":
    main()
