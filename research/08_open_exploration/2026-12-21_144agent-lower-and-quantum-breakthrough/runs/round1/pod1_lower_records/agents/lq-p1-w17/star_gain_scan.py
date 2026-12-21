"""Exhaustive r-for-(>r) star-exchange scan for larger r on d=8 M=12143.

For candidate p with conflict set R=C(p), |R|=r, the freed pool is
F_R = R union X_R where X_R = {q not in S : C(q) subseteq R}.  Since R is
independent, MIS(F_R) = r + max_{X' subseteq X_R independent} (|X'| - |N_R(X')|).
We enumerate every distinct R that occurs as an exact conflict set C(p) of a
non-occupied p with forb[p] <= rmax, solve the extras gain problem exactly by
branch & bound, and report max gain per r.

Run:
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error star_gain_scan.py 6 6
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
T = int(sys.argv[1]) if len(sys.argv) > 1 else 6
RMIN = int(sys.argv[2]) if len(sys.argv) > 2 else T
OUTJSON = os.path.join(WORK, f'star_gain_scan_T{T}_r{RMIN}.json')
TAG = sys.argv[3] if len(sys.argv) > 3 else f'r{RMIN}_T{T}'


def extras_max_gain(confl, compat):
    """confl: list of Python int bitmasks over R; compat: list of bitmasks over X.
    Returns (best_gain, best_chosen_mask)."""
    n = len(confl)
    if n == 0:
        return 0, 0
    best = [0, 0]
    popcount = int.bit_count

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
    print(f"loaded seed M={M} ({time.time()-t0:.2f}s)", flush=True)

    # ---- collect incidence for all p with forb[p] <= T ----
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
    assert np.array_equal(ulen.astype(np.int64), f_flat[upoints].astype(np.int64))
    nonocc = ~occ[upoints]
    upoints = upoints[nonocc]
    starts = starts[nonocc]
    ends = ends[nonocc]
    ulen = ulen[nonocc]
    print(f"pool size={upoints.size} by forb {np.bincount(ulen).tolist()} ({time.time()-t1:.1f}s)", flush=True)

    # sort each small group's X values
    Xs = X
    # csets as tuples
    csets = [tuple(sorted(Xs[s:e].tolist())) for s, e in zip(starts.tolist(), ends.tolist())]
    by_key = {}
    for i, cs in enumerate(csets):
        by_key.setdefault(cs, []).append(i)
    print(f"distinct conflict sets {len(by_key)} ({time.time()-t0:.1f}s)", flush=True)
    del P, X

    upc = Z.decode(upoints).astype(np.int8)
    keys_by_r = {}
    for k in by_key:
        keys_by_r.setdefault(len(k), []).append(k)

    results = {}
    for r in range(RMIN, T + 1):
        keys = keys_by_r.get(r, [])
        t2 = time.time()
        best_gain = 0
        ngain = 0
        ex = None
        maxX = 0
        maxF = 0
        gain_hist = {}
        for key_i, R in enumerate(keys):
            Rset = set(R)
            Xidx = []
            # gather candidates whose conflict set is a subset of R
            sub = []
            for mask in range(1, 1 << r):
                kk = tuple(R[j] for j in range(r) if (mask >> j) & 1)
                lst = by_key.get(kk)
                if lst:
                    Xidx.extend(lst)
            if len(Xidx) > maxX:
                maxX = len(Xidx)
            n = len(Xidx)
            if n == 0:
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
                ex = (R, [Xidx[i] for i in range(n) if (chosen >> i) & 1], g)
            if g > 0:
                ngain += 1
                if ngain == 1:
                    print("  FIRST GAIN r=%d R=%s extras=%s gain=%d" % (r, R, ex[1], g), flush=True)
            if g > 0 and ex is not None and len(ex[1]) == 0:
                pass
        results[str(r)] = {
            "n_R_keys": len(keys), "max_X": int(maxX), "best_gain": int(best_gain),
            "n_keys_with_gain": int(ngain), "gain_hist": {str(k): int(v) for k, v in sorted(gain_hist.items())},
            "seconds": round(time.time() - t2, 2),
        }
        print(f"r={r}: keys={len(keys)} maxX={maxX} best_gain={best_gain} keys_with_gain={ngain} "
              f"hist={dict(sorted(gain_hist.items()))} ({time.time()-t2:.1f}s)", flush=True)

        if best_gain > 0 and ex is not None:
            R, chosen_pool, g = ex
            new_pts = [p for i, p in enumerate(pts) if i not in set(R)]
            new_pts += [upc[q].astype(np.int64) for q in chosen_pool]
            new_pts = np.array(new_pts, dtype=np.int64)
            newM = new_pts.shape[0]
            print("IMPROVEMENT FOUND new M =", newM, flush=True)
            wid = f"lq-p1-w17-d8-M{newM}-star{len(R)}"
            wobj = {
                "witness_id": wid, "kind": "discrete_z7", "d": 8, "claimed_M": int(newM),
                "points": new_pts.tolist(),
                "source": {"pod": "pod1_lower_records", "agent": "lq-p1-w17",
                           "method": f"exhaustive {len(R)}-for-{len(chosen_pool)} exchange from d8 M=12143 seed"},
                "notes": f"R={list(R)}; inserted {len(chosen_pool)} points; CANDIDATE not yet independently verified.",
            }
            cand_path = os.path.join(HERE, f"witness_d8_M{newM}_candidate.json")
            with open(cand_path, 'w') as f:
                json.dump(wobj, f)
            results["IMPROVEMENT"] = {"new_M": int(newM), "r": r, "R": list(R),
                                      "n_inserted": len(chosen_pool), "candidate_witness": cand_path}
            with open(OUTJSON, 'w') as f:
                json.dump(results, f, indent=1)
            return

    with open(OUTJSON, 'w') as f:
        json.dump(results, f, indent=1)
    print("wrote", OUTJSON, f"total {time.time()-t0:.1f}s")


if __name__ == '__main__':
    main()
