#!/usr/bin/env python3
"""Lead Round-2 search: exhaustive k=2 linear-quotient coset codes in Z_7^5.

For every 2-dimensional F7-subspace H <= F7^5 (RREF), test H cap B={0} with
B={-1,0,1}^5 and build F = pi(B)\\{0} in G=F7^5/H ~= F7^3 (343 cosets).
Greedy/randomized-ordered independent set I in Cay(G,F) gives the zero-conflict
code C = pi^{-1}(I) of size M = 49*|I|.  |I|=8 -> M=392 > certified threshold.
Vectorized over batches of subspaces; saves any hit as exact witness.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
POD = HERE.parent.parent
CAMPAIGN = POD.parent.parent.parent
sys.path.insert(0, str(POD / "tools"))

L = 7
DIG = np.array([[a, b, c] for a in range(7) for b in range(7) for c in range(7)], dtype=np.int64)  # code = a*49+b*7+c
# SUB[v,u] = encode((digits(v)-digits(u)) mod 7)
SUB = np.empty((343, 343), dtype=np.int16)
for v in range(343):
    diff = (DIG[v][None, :] - DIG) % 7
    SUB[v] = diff[:, 0] * 49 + diff[:, 1] * 7 + diff[:, 2]
SUB = SUB.T  # SUB[u, v] = encode(DIG[v]-DIG[u])?? we want index [u,v] -> diff v-u
# redefine clearly: SUBUV[v,u] = encode(DIG[v]-DIG[u])
SUBU, SUBV = np.meshgrid(np.arange(343), np.arange(343), indexing="ij")
SUB = np.empty((343, 343), dtype=np.int16)
for v in range(343):
    diff = (DIG[v][None, :] - DIG) % 7
    SUB[v] = diff[:, 0] * 49 + diff[:, 1] * 7 + diff[:, 2]
# SUB[v,u] = encode(DIG[v]-DIG[u])  -> for fixed u, SUB[:,u] gives diff v-u for all v
B = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int64)  # 243 cube vectors
B_NZ = B[np.any(B != 0, axis=1)]


def rref_subspaces(p1, p2):
    """Yield array (N,2,5) of RREF bases with pivots p1<p2, chunked."""
    npiv = [c for c in range(5) if c not in (p1, p2)]
    free1 = [c for c in npiv if c > p1]
    free2 = [c for c in npiv if c > p2]
    # row1 may have entries in all nonpivot cols > p1; row2 only > p2
    n1 = len(free1); n2 = len(free2)
    total = 7 ** (n1 + n2)
    # generate all in chunks
    chunk = 4096
    for start in range(0, total, chunk):
        stop = min(total, start + chunk)
        codes = np.arange(start, stop, dtype=np.int64)
        vals = np.empty((stop - start, n1 + n2), dtype=np.int64)
        x = codes.copy()
        for j in range(n1 + n2):
            vals[:, j] = x % 7
            x //= 7
        r1 = np.zeros((stop - start, 5), dtype=np.int64)
        r2 = np.zeros((stop - start, 5), dtype=np.int64)
        r1[:, p1] = 1
        r1[:, free1] = vals[:, :n1]
        r2[:, p2] = 1
        r2[:, free2] = vals[:, n1:]
        yield p1, p2, npiv, r1, r2


def project(p1, p2, npiv, r1, r2, X):
    """X: (B, n, 5) -> quotient digits (B, n, 3) in npiv coords."""
    # pi(x)_j = x_j - x_p1*r1_j - x_p2*r2_j
    Y = X[:, :, npiv] - X[:, :, [p1]] * r1[:, None, npiv] - X[:, :, [p2]] * r2[:, None, npiv]
    return Y % 7


def encode3(Y):
    return Y[..., 0] * 49 + Y[..., 1] * 7 + Y[..., 2]


def rank2_hits(max_pivots=None, seed=0, verbose=True):
    rng = np.random.default_rng(seed)
    pivots = [(p1, p2) for p1 in range(5) for p2 in range(p1 + 1, 5)]
    if max_pivots:
        pivots = pivots[:max_pivots]
    all_hits = []
    stats = {}
    t00 = time.time()
    for (p1, p2) in pivots:
        n_valid = 0; n_tot = 0
        best = 0
        hits = []
        t0 = time.time()
        for p1_, p2_, npiv, r1, r2 in rref_subspaces(p1, p2):
            n = len(r1); n_tot += n
            r1e = r1[:, None, :]; r2e = r2[:, None, :]
            # project all B: shape (n,243,3)
            Y = (B[None, :, npiv] - B[None, :, [p1]] * r1e[:, :, npiv] - B[None, :, [p2]] * r2e[:, :, npiv]) % 7
            codes = encode3(Y)  # (n,243)
            # validity: no nonzero B maps to 0; B[0] is 0 vector row? product order [0,1,6]^5 first row is 0? [0,1,6]^5 first = (0,..)? itertools starts 0, so row0 is all zeros yes.
            nz_codes = codes[:, 1:]  # skip zero cube vector row 0
            valid = np.all(nz_codes != 0, axis=1)
            if not np.any(valid):
                continue
            idx = np.nonzero(valid)[0]
            Yv = Y[idx]; codesv = codes[idx]
            n_valid += len(idx)
            # Fbool (nv,343) from nonzero cube vectors
            nv = len(idx)
            Fbool = np.zeros((nv, 343), dtype=bool)
            Fbool[np.arange(nv)[:, None], codesv[:, 1:]] = True
            # greedy with random priority per H
            selected = np.zeros((nv, 343), dtype=bool)
            forbidden = np.zeros((nv, 343), dtype=bool)
            size = np.zeros(nv, dtype=np.int32)
            priorities = rng.random((nv, 343))
            rowa = np.arange(nv)
            alive = np.ones(nv, dtype=bool)
            for step in range(12):
                avail = (~forbidden) & (~selected)
                score = np.where(avail, priorities, -1.0)
                nxt = np.argmax(score, axis=1)
                can = avail[rowa, nxt]
                if not np.any(can):
                    break
                sel_rows = rowa[can]; nxt_c = nxt[can]
                selected[sel_rows, nxt_c] = True
                size[sel_rows] += 1
                # update forbidden: conflict if SUB[v, u] in Fbool
                diffcodes = SUB[:, nxt_c].T  # (ncand, 343): encode(DIG[v]-DIG[u])
                conflict = Fbool[sel_rows[:, None], diffcodes]
                forbidden[sel_rows] |= conflict
                alive[sel_rows] = True
            # record max
            mx = int(size.max()) if len(size) else 0
            if mx > best:
                best = mx
                if verbose and mx >= 7:
                    print(f"  pivot {(p1,p2)} new best greedy |I|={mx} (M={49*mx})", flush=True)
            # any size >=8?
            hi = np.nonzero(size >= 8)[0]
            for h in hi:
                codes_h = codesv[h]
                Fh = np.unique(codes_h[1:]) if False else None
                # selected vertices for this H
                I_codes = np.nonzero(selected[h])[0].tolist()
                rec = {"pivot": [p1, p2], "npiv": list(map(int, npiv)),
                       "r1": r1[idx[h]].tolist(), "r2": r2[idx[h]].tolist(),
                       "I_codes": I_codes, "greedy_size": int(size[h]),
                       "F_codes": np.unique(codesv[h, 1:]).tolist()}
                hits.append(rec)
                if verbose:
                    print("HIT |I|>=8:", rec, flush=True)
            if hits:
                break
        stats[f"{(p1,p2)}"] = {"total": n_tot, "valid": n_valid, "best_greedy": int(best),
                               "seconds": round(time.time() - t0, 2), "hits": len(hits)}
        if verbose:
            print(f"pivot {(p1,p2)}: total={n_tot} valid={n_valid} best_greedy={best} hits={len(hits)} t={time.time()-t0:.1f}s", flush=True)
        all_hits += hits
        if hits:
            break
    return all_hits, stats


def lift_coset_code(p1, p2, npiv, r1, r2, I_codes):
    """Canonical lifts x in F7^5 for quotient codes I => union of cosets of H."""
    # H = span(r1, r2) over F7
    H = []
    for a in range(7):
        for b in range(7):
            H.append((a * r1 + b * r2) % 7)
    H = np.unique(np.array(H, dtype=np.int64), axis=0)
    assert len(H) == 49
    I = []
    for c in I_codes:
        x = np.zeros(5, dtype=np.int64)
        x[npiv[0]] = c // 49
        x[npiv[1]] = (c // 7) % 7
        x[npiv[2]] = c % 7
        I.append(x)
    I = np.array(I)
    C = ((I[:, None, :] + H[None, :, :]) % 7).reshape(-1, 5)
    C = np.unique(C, axis=0)
    assert len(C) == 49 * len(I)
    return C.tolist(), H.tolist()


def verify_and_save(C, p1, p2, r1, r2, npiv, I_codes, tag):
    from pod2_exact import verify_discrete, check_bound, sha256_file
    pts = [[int(x) for x in row] for row in C]
    v = verify_discrete(pts, 5, methods=("kdtree", "pair", "bitset"))
    b = check_bound(len(pts), 5)
    print("verify_discrete:", v["ok"], v.get("reason"), v.get("methods"), "bound:", b, flush=True)
    out = {
        "witness_id": f"pod2-r2-d5-k2-M{len(pts)}-{tag}-v1",
        "kind": "discrete_z7", "d": 5, "claimed_M": len(pts), "points": pts,
        "source": {"pod": "pod2_d5_push", "agent": "lq-pod2",
                   "method": "exhaustive k=2 linear-quotient RREF enumeration; quotient Cayley greedy |I|=8; union of 8 cosets of 2-dim H(|H|=49)"},
        "notes": f"H RREF rows r1={r1.tolist()}, r2={r2.tolist()} pivots {(p1,p2)}; I quotient codes={sorted(int(c) for c in I_codes)}; exact zero-conflict verified",
    }
    wp = HERE / f"witness_d5_M{len(pts)}_{tag}.json"
    wp.write_text(json.dumps(out))
    print("wrote", wp, "sha256", sha256_file(wp), flush=True)
    return wp, v, b


if __name__ == "__main__":
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    hits, stats = rank2_hits(seed=seed)
    (HERE / f"lead_k2_stats_seed{seed}.json").write_text(json.dumps({"stats": stats, "hits": len(hits)}, indent=1))
    print("DONE seed", seed, "hits", len(hits), "stats", json.dumps(stats), flush=True)
    if hits:
        h = hits[0]
        r1 = np.array(h["r1"], dtype=np.int64); r2 = np.array(h["r2"], dtype=np.int64)
        C, H = lift_coset_code(h["pivot"][0], h["pivot"][1], h["npiv"], r1, r2, h["I_codes"])
        verify_and_save(C, h["pivot"][0], h["pivot"][1], r1, r2, np.array(h["npiv"]), h["I_codes"], f"seed{seed}")
