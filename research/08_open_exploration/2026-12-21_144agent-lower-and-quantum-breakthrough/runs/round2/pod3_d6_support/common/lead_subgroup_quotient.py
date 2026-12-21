#!/usr/bin/env python3
"""Lead quick search: union of cosets of 2-dim independent subgroups H <= F7^6.

If H (|H|=49) is independent in C7^{boxtimes 6}, and C is an independent set
of the quotient Cayley graph on F7^6/H with forbidden differences q({-1,0,1}^6),
then the union of the cosets is an independent set of size 49*|C| in Z7^6.
"""
from __future__ import annotations
import argparse, itertools, json, random, time, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
POD = HERE.parent
N6 = 7 ** 6
P6 = (7 ** np.arange(6, dtype=np.int64))
P4 = (7 ** np.arange(4, dtype=np.int64))
OFF6 = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int64) % 7
# all quotient elements in F7^4, decode coordinates
C4 = np.zeros((2401, 4), dtype=np.int64)
for i in range(2401):
    t = i
    for j in range(4):
        C4[i, j] = t % 7
        t //= 7
# all group elements in F7^6
C6 = np.zeros((N6, 6), dtype=np.int64)
for i in range(N6):
    t = i
    for j in range(6):
        C6[i, j] = t % 7
        t //= 7
ALL6 = np.arange(N6, dtype=np.int64)


def nullspace_mod7(A):
    """Basis (rows) of nullspace of A (k x 6) over F7, via RREF."""
    A = A.copy() % 7
    m, n = A.shape
    piv = []
    r = 0
    for c in range(n):
        p = None
        for i in range(r, m):
            if A[i, c] % 7:
                p = i
                break
        if p is None:
            continue
        A[[r, p]] = A[[p, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c]:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        piv.append(c)
        r += 1
        if r == m:
            break
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = np.zeros(n, dtype=np.int64)
        v[f] = 1
        for ri, pc in enumerate(piv):
            v[pc] = (-A[ri, f]) % 7
        basis.append(v % 7)
    return np.array(basis, dtype=np.int64)


def sample_H(rng, dim=2):
    while True:
        gens = np.array([[rng.randrange(1, 7) if j == 0 else rng.randrange(7) for j in range(6)] for _ in range(dim)], dtype=np.int64)
        # rank check
        if nullspace_mod7(gens).shape[0] != 6 - dim:
            continue
        # enumerate H: all linear combos of generators
        elems = np.zeros((7 ** dim, 6), dtype=np.int64)
        idx = 0
        for coef in itertools.product(range(7), repeat=dim):
            v = np.zeros(6, dtype=np.int64)
            for a, g in zip(coef, gens):
                v = (v + a * g) % 7
            elems[idx] = v
            idx += 1
        if len(set(map(tuple, elems.tolist()))) != 7 ** dim:
            continue
        # independent iff no nonzero elem in {0,1,6}^6
        if np.any(elems[1:] == 0, axis=1).any():
            continue
        bad = np.all((elems[1:] <= 1) | (elems[1:] == 6), axis=1)
        if bad.any():
            continue
        return gens, elems


def quotient_data(gens):
    W = nullspace_mod7(gens)  # 4 x 6, kernel contains H
    assert W.shape == (4, 6)
    # q(x) = W x (mod7)
    qoff = (OFF6 @ W.T) % 7
    bcode = qoff @ P4
    B = np.unique(bcode)
    return W, B


def greedy_mis(adj, rng, trials=80, target=1):
    n = adj.shape[0]
    best = []
    for _ in range(trials):
        order = rng.permutation(n)
        avail = np.ones(n, dtype=bool)
        sel = []
        for v in order:
            if avail[v]:
                sel.append(int(v))
                avail[adj[v]] = False
                if len(sel) + int(avail.sum()) <= len(best):
                    break
        if len(sel) > len(best):
            best = sel
    return best


def local_search(adj, sel, rng, iters=2000, time_limit=1.0):
    t0 = time.time()
    S = set(sel)
    selected = np.zeros(adj.shape[0], dtype=bool)
    selected[list(S)] = True
    best = set(S)
    n = adj.shape[0]
    for _ in range(iters):
        if time.time() - t0 > time_limit:
            break
        # try add random free vertices (all outside with no neighbor in S)
        blocked = adj[list(S)].any(axis=0) if S else np.zeros(n, dtype=bool)
        free = np.flatnonzero(~selected & ~blocked)
        if len(free) > 0:
            # add a random batch of free vertices greedily
            rng.shuffle(free)
            for v in free:
                if not selected[v] and not (adj[v] & selected).any():
                    selected[v] = True
                    S.add(int(v))
            if len(S) > len(best):
                best = set(S)
            continue
        # swap: remove 1-2 selected, add free, accept >=
        k = rng.choice([1, 1, 2, 2, 3])
        rem = rng.sample(list(S), min(k, len(S)))
        for v in rem:
            S.remove(v)
            selected[v] = False
        blocked = adj[list(S)].any(axis=0) if S else np.zeros(n, dtype=bool)
        free = np.flatnonzero(~selected & ~blocked)
        rng.shuffle(free)
        added = 0
        for v in free:
            if not selected[v] and not (adj[v] & selected).any():
                selected[v] = True
                S.add(int(v))
                added += 1
        if len(S) >= len(best):
            if len(S) > len(best):
                best = set(S)
        else:
            # revert to best occasionally
            S = set(best)
            selected[:] = False
            selected[list(S)] = True
    return sorted(best)


def verify_union(H_elems, cosets, W):
    """Reconstruct explicit points = coset representatives + H, verify 0-conflict."""
    # pick representatives by inverting q on cosets: choose one x per quotient code via precomputed map
    qmap = {}
    xq = (C6 @ W.T) % 7
    xid = xq @ P4
    for i in range(N6):
        c = int(xid[i])
        if c not in qmap:
            qmap[c] = i
    pts = []
    for c in cosets:
        x0 = C6[qmap[int(c)]]
        for h in H_elems:
            pts.append(tuple(int(v) for v in ((x0 + h) % 7)))
    pts = sorted(set(pts))
    if len(pts) != 49 * len(cosets):
        return False, len(pts)
    A = np.array(pts, dtype=np.int64)
    M = len(A)
    # pairwise check chunked
    for i in range(0, M, 256):
        diff = np.abs(A[i:i+256, None, :] - A[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        dmax = diff.max(axis=2)
        rows = np.arange(i, i + min(256, M - i))
        dmax[np.arange(dmax.shape[0]), rows] = 7
        if (dmax <= 1).any():
            return False, M
    return True, M


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--budget", type=float, default=120.0)
    ap.add_argument("--seed", type=int, default=424242)
    ap.add_argument("--max-samples", type=int, default=100000)
    ap.add_argument("--out", default=str(HERE / "lead_subgroup_quotient_results.json"))
    ap.add_argument("--witness-out", default=str(HERE / "lead_subgroup_quotient_witness.json"))
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    prng = random.Random(args.seed)
    t0 = time.time()
    results = []
    best_overall = None
    attempts = 0
    for s in range(args.max_samples):
        if time.time() - t0 > args.budget:
            break
        attempts += 1
        gens, elems = sample_H(rng, 2)
        W, B = quotient_data(gens)
        # adjacency matrix
        adj = np.zeros((2401, 2401), dtype=bool)
        bcoords = C4[np.unique(B)]  # coordinates of each forbidden q-difference
        rows = np.arange(2401)
        for d in bcoords:
            sh = (C4 + d) % 7
            code = sh @ P4
            adj[rows, code] = True
        # greedy
        sel = greedy_mis(adj, rng, trials=60)
        if len(sel) >= 22:
            sel = local_search(adj, sel, prng, iters=500, time_limit=0.5)
        M = 49 * len(sel)
        rec = {"sample": s, "B_size": int(len(B)), "alpha_greedy": len(sel), "M": M,
               "gens": gens.tolist()}
        results.append(rec)
        if best_overall is None or M > best_overall["M"]:
            best_overall = rec
            print(f"sample {s}: B={len(B)} alpha={len(sel)} M={M} (best)", flush=True)
            if M > 1120:
                ok, Mv = verify_union(elems, sel, W)
                print("  VERIFY", ok, Mv, flush=True)
                if ok:
                    pts = []
                    qmap = {}
                    xid = ((C6 @ W.T) % 7) @ P4
                    for i in range(N6):
                        c = int(xid[i])
                        if c not in qmap:
                            qmap[c] = i
                    for c in sel:
                        x0 = C6[qmap[int(c)]]
                        for h in elems:
                            pts.append(tuple(int(v) for v in ((x0 + h) % 7)))
                    pts = sorted(set(pts))
                    doc = {"witness_id": f"pod3-lead-subgroupquotient-d6-M{M}-v1",
                           "kind": "discrete_z7", "d": 6, "claimed_M": len(pts),
                           "points": [list(p) for p in pts],
                           "source": {"pod": "pod3_d6_support", "agent": "lq-pod3",
                                      "method": "union of 49-cosets of independent 2-dim subgroup H<=F7^6"},
                           "notes": f"Exact coset-union witness; quotient alpha={len(sel)}, H gens={gens.tolist()}"}
                    Path(args.witness_out).write_text(json.dumps(doc, separators=(",", ":")))
                    best_overall["witness_file"] = args.witness_out
                    print("WROTE WITNESS M=", M, flush=True)
        if len(results) % 20 == 0:
            print(f"t={time.time()-t0:.1f}s samples={len(results)} bestM={best_overall['M']} lastB={len(B)}", flush=True)
    out = {"seed": args.seed, "dimH": 2, "samples": len(results), "elapsed_s": round(time.time() - t0, 1),
           "best": best_overall, "results": results}
    Path(args.out).write_text(json.dumps(out, indent=1))
    print("DONE", json.dumps({"samples": len(results), "best": best_overall}))


if __name__ == "__main__":
    main()
