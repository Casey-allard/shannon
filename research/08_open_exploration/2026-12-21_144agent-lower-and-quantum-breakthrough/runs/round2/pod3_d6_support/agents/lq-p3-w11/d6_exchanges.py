"""Exact local exchanges / blocker-set repairs around d6 M=1120.

Given a blocker set R of codewords to delete, the candidate pool is
  C_R = { q not in I : B(q) subset R },
where B(q) = {x in I : x confusable with q} is the blocker set.
If alpha(C_R) > |R|, then (I \\ R) union Q (Q an independent set in C_R of size
alpha(C_R)) has size M - |R| + alpha(C_R) > M.
We solve this exactly for |R|=1,2,3 (exhaustive over all R with a nonempty pool)
and for selected |R|=4 families, using exact bitset MIS.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lib_r2 as L


def main():
    t0 = time.time()
    pts = L.load_points(L.BASE_WITNESS)
    M = len(pts)
    bl = json.loads((L.AGENT_DIR / "d6_blockers.json").read_text())
    small = bl["small_candidates"]
    ns = len(small)
    Q = np.asarray([e["q"] for e in small], dtype=np.int16)
    B = [tuple(e["blockers"]) for e in small]
    by_set = defaultdict(list)
    for i, b in enumerate(B):
        by_set[b].append(i)
    privdeg = np.zeros(M, dtype=np.int64)
    pair_freq = Counter()
    triple_freq = Counter()
    quad_freq = Counter()
    for b in B:
        if len(b) == 1:
            privdeg[b[0]] += 1
        elif len(b) == 2:
            pair_freq[b] += 1
        elif len(b) == 3:
            triple_freq[b] += 1
        elif len(b) == 4:
            quad_freq[b] += 1
    assert all(len(b) <= 4 for b in B)
    print(f"M={M} small_candidates={ns} privdeg>0={int((privdeg>0).sum())} "
          f"pair_sets={len(pair_freq)} triple_sets={len(triple_freq)} quad_sets={len(quad_freq)}", flush=True)

    # maps for pruning / generation
    # (already have by_set)

    def pool_ids(R):
        out = []
        r = len(R)
        for k in range(1, r + 1):
            for sub in itertools.combinations(R, k):
                out.extend(by_set.get(tuple(sub), ()))
        return out

    def pool_weight(R):
        w = sum(int(privdeg[x]) for x in R)
        for a, b in itertools.combinations(R, 2):
            w += pair_freq.get(tuple(sorted((a, b))), 0)
        for tri in itertools.combinations(R, 3):
            w += triple_freq.get(tuple(sorted(tri)), 0)
        if len(R) == 4:
            w += quad_freq.get(tuple(sorted(R)), 0)
        return w

    def alpha_pool(ids):
        n = len(ids)
        if n == 0:
            return 0, []
        if n <= 1:
            return n, list(ids)
        P = Q[np.asarray(ids, dtype=np.int64)]
        diff = np.abs(P[:, None, :] - P[None, :, :]).astype(np.int16)
        diff = np.minimum(diff, 7 - diff)
        A = diff.max(axis=2) <= 1
        np.fill_diagonal(A, False)
        masks = [0] * n
        for i in range(n):
            m = 0
            for j in np.flatnonzero(A[i]):
                m |= 1 << int(j)
            # map local bit back to global candidate index
            masks[i] = m
        sel_local, a = L.mis_exact(masks, n)
        return a, [ids[i] for i in sel_local]

    results = {}
    improvements = []

    def check_family(name, R_iter, r, require_pool_gt_r=True):
        nonlocal improvements
        seen = set()
        tested = 0
        skipped = 0
        outcomes = Counter()
        best = {"gain": -10 ** 9, "R": None, "alpha": None, "pool": None}
        ties = 0
        for R in R_iter:
            R = tuple(sorted(R))
            if R in seen:
                continue
            seen.add(R)
            ids = pool_ids(R)
            if require_pool_gt_r and len(ids) <= r:
                skipped += 1
                continue
            a, sel = alpha_pool(ids)
            tested += 1
            outcomes[f"alpha={a}"] += 1
            gain = a - r
            if gain > best["gain"]:
                best = {"gain": gain, "R": list(R), "alpha": a, "pool": len(ids)}
                ties = 1
            elif gain == best["gain"]:
                ties += 1
            if gain > 0:
                improvements.append({
                    "r": r, "R": list(R), "pool_size": len(ids), "alpha": a,
                    "gain": gain,
                    "Q_indices": [small[i]["q"] for i in sel],
                    "Q": [small[i]["q"] for i in sel],
                    "Q_blockers": [list(B[i]) for i in sel],
                })
        results[name] = {
            "r": r,
            "candidate_R_considered": len(seen),
            "tested_pool_gt_r": tested,
            "skipped_pool_le_r": skipped,
            "alpha_distribution": dict(sorted(outcomes.items())),
            "best": best,
            "num_violations_gain_gt0": int(outcomes.total() - sum(v for k, v in outcomes.items() if int(k.split("=")[1]) <= r)),
        }
        print(f"[{name}] r={r} considered={len(seen)} tested={tested} best={best} "
              f"alpha_dist={dict(sorted(outcomes.items()))} elapsed={time.time()-t0:.1f}s", flush=True)

    # ---- r = 1: all centres with private neighbours ----
    R1 = [(int(x),) for x in np.flatnonzero(privdeg > 0)]
    check_family("r1_all_single_centres", R1, 1)

    # ---- r = 2: pair blocker sets + pairs with combined private degree >=3 ----
    rel2 = set(pair_freq.keys())
    centers_priv = np.flatnonzero(privdeg > 0).tolist()
    deg2 = [x for x in centers_priv if privdeg[x] >= 2]
    for x in deg2:
        for y in centers_priv:
            if x < y:
                rel2.add((int(x), int(y)))
    check_family("r2_all_relevant_pairs", sorted(rel2), 2)

    # ---- r = 3: exhaustive generation of triples with pool_weight >= 4 ----
    # Any improving triple must have a candidate with |B|>=2 (otherwise pool is
    # private cliques over at most 3 centres => alpha<=3).  So it contains a
    # pair-blocker set or is an exact triple blocker set.
    pair_neighbors = defaultdict(set)
    for (x, y) in pair_freq:
        pair_neighbors[x].add(y)
        pair_neighbors[y].add(x)
    triple_ext = defaultdict(set)  # (x,y) -> z where {x,y,z} is exact triple blocker set
    for tri in triple_freq:
        a, b, c = tri
        triple_ext[(a, b)].add(c)
        triple_ext[(a, c)].add(b)
        triple_ext[(b, c)].add(a)
    centers_priv_set = set(centers_priv)
    rel3 = set(triple_freq.keys())
    # candidates z that contribute any weight with pair (x,y)
    for (x, y) in pair_freq:
        zcand = set(centers_priv_set)
        zcand |= pair_neighbors[x]
        zcand |= pair_neighbors[y]
        zcand |= triple_ext.get((x, y), set())
        for z in zcand:
            if z == x or z == y:
                continue
            R = tuple(sorted((x, y, z)))
            if pool_weight(R) >= 4:
                rel3.add(R)
    # exact triple blocker sets already; also triples containing a pair whose
    # extension z is not in zcand cannot have pool>=4?  If z contributes via
    # pair(x,z) it is in pair_neighbors[x]; via pair(y,z) in pair_neighbors[y];
    # via triple(x,y,z) in triple_ext; via private in centers_priv_set.  A quad
    # candidate cannot have B subset of a triple R.  So zcand is complete.
    check_family("r3_exhaustive", sorted(rel3), 3)

    # ---- r = 4: selected families ----
    # (a) every exact 4-blocker set of a small candidate
    # (b) every exact triple extended by one centre (contributing weight)
    # (c) unions of two exact pair-blocker sets with union size 4
    # (d) extensions of a relevant triple (pool_weight>=3) by one centre
    # This is a strong selected family; not claimed exhaustive over all C(1120,4).
    rel4 = set()
    for q4 in quad_freq:
        rel4.add(tuple(q4))
    # extend exact triples by a centre contributing to weight
    for tri in triple_freq:
        x, y, z = tri
        cand = set(centers_priv_set)
        cand |= pair_neighbors[x] | pair_neighbors[y] | pair_neighbors[z]
        # vertices with quad weight on tri
        for w in range(M):
            pass
        for w in cand:
            if w in tri:
                continue
            R = tuple(sorted((x, y, z, w)))
            if pool_weight(R) >= 5:
                rel4.add(R)
    # also quads from quadruple freq keys already added; extend pairs by two?
    # selected: unions of two pair sets -> size4
    pair_keys = list(pair_freq.keys())
    for i in range(len(pair_keys)):
        a, b = pair_keys[i]
        for j in range(i + 1, len(pair_keys)):
            c, d = pair_keys[j]
            if a == c or a == d or b == c or b == d:
                continue
            R = tuple(sorted((a, b, c, d)))
            if R in rel4:
                continue
            if pool_weight(R) >= 5:
                rel4.add(R)
    check_family("r4_selected", sorted(rel4), 4)

    out = {
        "M": M,
        "method": "delete blocker set R; pool C_R={q notin I: B(q) subset R}; gain=alpha(C_R)-|R|; exact bitset MIS",
        "families": results,
        "improvements": improvements,
        "improvement_count": len(improvements),
        "elapsed_sec": round(time.time() - t0, 3),
    }
    (L.AGENT_DIR / "d6_exchanges_output.json").write_text(json.dumps(out, indent=2))
    print("improvements:", len(improvements), "elapsed", out["elapsed_sec"], flush=True)

    # If any improvement: build improved witness, save and verify
    if improvements:
        imp = sorted(improvements, key=lambda e: -e["gain"])[0]
        R = imp["R"]
        Qpts = imp["Q"]
        Qset = {tuple(q) for q in Qpts}
        newpts = [p for i, p in enumerate(pts) if i not in set(R)] + [tuple(q) for q in Qpts]
        newpts = [list(p) for p in newpts]
        assert len(newpts) == M - len(R) + len(Qpts)
        assert len({tuple(p) for p in newpts}) == len(newpts)
        ok_box = L.box_selfcheck(newpts)
        ok_direct = L.direct_pairwise_check(newpts)
        print("improvement witness verification", ok_box, ok_direct, flush=True)
        if ok_box["all_self_counts_1"] and ok_direct["independent"]:
            wid = f"lq-p3-w11-d6-M{len(newpts)}-blockerrepair-v1"
            wpath = L.AGENT_DIR / f"{wid}.json"
            wpath.write_text(json.dumps({
                "witness_id": wid,
                "kind": "discrete_z7",
                "d": 6,
                "claimed_M": len(newpts),
                "points": newpts,
                "source": {
                    "pod": "pod3_d6_support",
                    "agent": "lq-p3-w11",
                    "method": f"blocker-set repair: delete R (size {len(R)}), add independent Q (size {len(Qpts)}), gain {imp['gain']}",
                },
                "notes": f"Built from base M=1120 by exact blocker repair R={R}; gain +{imp['gain']}. Exact two-method verification passed.",
            }, indent=1))
            out["best_improvement_witness"] = {
                "path": wid + ".json",
                "d": 6, "M": len(newpts),
                "verification": {"box": ok_box, "direct": ok_direct},
            }
            (L.AGENT_DIR / "d6_exchanges_output.json").write_text(json.dumps(out, indent=2))
            print("saved", wid, flush=True)


if __name__ == "__main__":
    main()
