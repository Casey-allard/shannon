"""Corrected exhaustive star-exchange scan for the d=8 M=12143 seed (r <= T).

For every distinct conflict set R = C(p) of a non-occupied candidate p with
forb[p] <= T and |R| = r, the freed pool after removing R is
    F_R = R union X_R,   X_R = {q not in S : C(q) subseteq R}.
Since R is independent,
    MIS(F_R) = r + max_{X' subseteq X_R independent} ( |X'| - |N_R(X')| ).
An improving star exchange exists for this R iff the max gain is >= 1.
This script computes that max gain EXACTLY (branch and bound over the extras
X_R) for every R that occurs as an exact conflict set C(p), r <= T.

(This replaces the earlier weaker diagnostic small_exchange_scan.py, which only
tested MIS over the extras X_R alone and therefore did not test gain moves that
keep some points of R.)

Run:
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error star_gain_exact.py 5
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import z7lib as Z

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'seeds', 'd8_M12143.txt'))
WORK = os.path.join(HERE, 'work')
T = int(sys.argv[1]) if len(sys.argv) > 1 else 5
OUTJSON = os.path.join(WORK, f'star_gain_exact_T{T}.json')


def extras_max_gain(confl, compat):
    """confl: bitmasks over R; compat: bitmasks over X.
    Returns (best_gain, best_chosen_mask)."""
    n = len(confl)
    if n == 0:
        return 0, 0
    best = [0, 0]

    def rec(cand, chosen_cnt, chosen_mask, forb):
        g = chosen_cnt - forb.bit_count()
        if g > best[0]:
            best[0] = g
            best[1] = chosen_mask
        while cand:
            if chosen_cnt + cand.bit_count() - forb.bit_count() <= best[0]:
                return
            lb = cand & -cand
            v = lb.bit_length() - 1
            cand ^= lb
            rec(cand & compat[v], chosen_cnt + 1, chosen_mask | lb, forb | confl[v])

    rec((1 << n) - 1, 0, 0, 0)
    return best[0], best[1]


def main():
    t0 = time.time()
    pts = Z.load_seed(SEED)
    M = len(pts)
    idx = Z.encode(pts)
    forb = Z.build_forb_idx(idx)
    coords = pts.astype(np.int64)
    occ = np.zeros(Z.TOTAL, dtype=bool)
    occ[idx] = True
    nbr = Z.Nbr()
    f_flat = forb.ravel()
    assert bool((f_flat[idx] == 1).all())
    print(f"loaded seed M={M}; forb built; seed independent ({time.time()-t0:.2f}s)", flush=True)

    t1 = time.time()
    P_parts = []
    X_parts = []
    for xi in range(M):
        nf = nbr(int(idx[xi]), coords[xi])
        sel = nf[f_flat[nf] <= T]
        P_parts.append(sel)
        X_parts.append(np.full(sel.size, xi, dtype=np.int32))
    P = np.concatenate(P_parts)
    X = np.concatenate(X_parts)
    del P_parts, X_parts
    order = np.argsort(P, kind='stable')
    P = P[order]
    X = X[order]
    del order
    bnd = np.flatnonzero(np.r_[True, P[1:] != P[:-1]])
    starts = bnd
    ends = np.r_[bnd[1:], P.size]
    upoints = P[starts]
    ulen = ends - starts
    assert np.array_equal(ulen.astype(np.int64), f_flat[upoints].astype(np.int64)), "incidence mismatch"
    nonocc = ~occ[upoints]
    upoints = upoints[nonocc]
    starts = starts[nonocc]
    ends = ends[nonocc]
    ulen = ulen[nonocc]
    print(f"pool size={upoints.size} by forb {np.bincount(ulen).tolist()} ({time.time()-t1:.1f}s)", flush=True)
    del P, occ

    # X was sorted together with P above, so grouped slices come from sorted X.
    csets = [tuple(sorted(X[s:e].tolist())) for s, e in zip(starts.tolist(), ends.tolist())]
    del X
    by_key = {}
    for i, cs in enumerate(csets):
        by_key.setdefault(cs, []).append(i)
    print(f"distinct conflict sets {len(by_key)} ({time.time()-t0:.1f}s)", flush=True)

    upc = Z.decode(upoints).astype(np.int16)
    keys_by_r = {}
    for k in by_key:
        keys_by_r.setdefault(len(k), []).append(k)

    results = {"T": T, "M": M, "pool_size": int(upoints.size),
               "distinct_conflict_sets": len(by_key), "by_r": {}}
    for r in range(1, T + 1):
        keys = keys_by_r.get(r, [])
        t2 = time.time()
        best_gain = 0
        ngain = 0
        ex = None
        gain_hist = {}
        maxX = 0
        for R in keys:
            Xidx = []
            for mask in range(1, 1 << r):
                kk = tuple(R[j] for j in range(r) if (mask >> j) & 1)
                lst = by_key.get(kk)
                if lst:
                    Xidx.extend(lst)
            n = len(Xidx)
            if n > maxX:
                maxX = n
            if n == 0:
                gain_hist[0] = gain_hist.get(0, 0) + 1
                continue
            pos_in_R = {x: j for j, x in enumerate(R)}
            confl = []
            for q in Xidx:
                m = 0
                for x in csets[q]:
                    m |= 1 << pos_in_R[x]
                confl.append(m)
            if n == 1:
                compat = [0]
            else:
                cc = upc[Xidx].astype(np.int32)
                diff = np.abs(cc[:, None, :] - cc[None, :, :])
                dist = np.minimum(diff, 7 - diff)
                conf = (dist <= 1).all(axis=2)
                compat = [0] * n
                for i in range(n):
                    row = ~conf[i]
                    row[i] = False
                    bits = 0
                    for j in np.flatnonzero(row).tolist():
                        bits |= 1 << j
                    compat[i] = bits
            g, chosen = extras_max_gain(confl, compat)
            gain_hist[g] = gain_hist.get(g, 0) + 1
            if g > best_gain:
                best_gain = g
                ex = (R, [Xidx[i] for i in range(n) if (chosen >> i) & 1], g, Xidx)
            if g > 0:
                ngain += 1
        results["by_r"][str(r)] = {
            "n_R_keys": len(keys), "max_X": int(maxX), "best_gain": int(best_gain),
            "n_keys_with_gain": int(ngain),
            "gain_hist": {str(k): int(v) for k, v in sorted(gain_hist.items())},
            "seconds": round(time.time() - t2, 2),
        }
        print(f"r={r}: keys={len(keys)} maxX={maxX} best_gain={best_gain} "
              f"keys_with_gain={ngain} gain_hist={dict(sorted(gain_hist.items()))} "
              f"({time.time()-t2:.1f}s)", flush=True)

        if best_gain > 0 and ex is not None:
            R, chosen_pool, g, Xidx = ex
            # reconstruct valid Q: chosen extras + all R points not conflicted by them
            rem = set(R)
            for q in chosen_pool:
                for x in csets[q]:
                    rem.discard(x)
            new_pts = [p for i, p in enumerate(pts) if i not in set(R)]
            new_pts += [pts[i] for i in sorted(rem)]
            new_pts += [upc[q].astype(np.int64) for q in chosen_pool]
            new_pts = np.array(new_pts, dtype=np.int64)
            newM = new_pts.shape[0]
            assert newM == M + g, (newM, M, g)
            wid = f"lq-p1-w17-d8-M{newM}-star{len(R)}"
            wobj = {
                "witness_id": wid, "kind": "discrete_z7", "d": 8, "claimed_M": int(newM),
                "points": new_pts.tolist(),
                "source": {"pod": "pod1_lower_records", "agent": "lq-p1-w17",
                           "method": f"exhaustive {len(R)}-for-{len(chosen_pool)} exchange from d8 M=12143 seed"},
                "notes": f"R={list(R)}; inserted {len(chosen_pool)} points; CANDIDATE, must be verified independently.",
            }
            cand_path = os.path.join(HERE, f"witness_d8_M{newM}_candidate.json")
            with open(cand_path, 'w') as f:
                json.dump(wobj, f)
            results["IMPROVEMENT"] = {"new_M": int(newM), "r": r, "R": list(R),
                                      "n_inserted": len(chosen_pool), "gain": int(g),
                                      "candidate_witness": cand_path}
            print("IMPROVEMENT FOUND: new M =", newM, "r=", r, "gain=", g, flush=True)
            with open(OUTJSON, 'w') as f:
                json.dump(results, f, indent=1)
            return

    with open(OUTJSON, 'w') as f:
        json.dump(results, f, indent=1)
    print("no improving star exchange for r <= ", T, flush=True)
    print("wrote", OUTJSON, f"total {time.time()-t0:.1f}s", flush=True)


if __name__ == '__main__':
    main()
