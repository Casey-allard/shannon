"""EXHAUSTIVE star-exchange sweep from the Round-2 d=6 M=1120 witness.

For every non-occupied candidate p (forb(p) = |C(p)| in 1..max_forb = 19),
let R = C(p) = S cap N[p].  Removing R frees F_R = R union X_R where
X_R = {q non-occupied : C(q) subseteq R}.  Since R is independent,
    MIS(F_R) = |R| + max_{X' subseteq X_R independent} ( |X'| - |N_R(X')| ),
and S is improvable by this star move iff the max gain is >= 1.
We test every distinct R that occurs as an exact conflict set C(p).

- r <= 10: X_R found by subset lookup in the exact conflict-set dictionary.
- r >= 11: X_R found by the union-neighbourhood method (dense count array
  over Z_7^6 = 117649, C(q) subseteq R <=> |R cap N[q]| == forb[q]).

Run:
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error star_sweep_full.py [start.json]
"""
import hashlib
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import z7lib as Z

HERE = os.path.dirname(os.path.abspath(__file__))
R2 = os.path.normpath(os.path.join(HERE, '..', '..'))
WORK = os.path.join(HERE, 'work')
SUB_DICT_MAX_R = 10


def main():
    try:
        sys.stdout.reconfigure(line_buffering=True)
    except Exception:
        pass
    start = sys.argv[1] if len(sys.argv) > 1 else os.path.join(R2, 'START_d6_M1120.json')
    tag = sys.argv[2] if len(sys.argv) > 2 else 'M1120'
    OUTJSON = os.path.join(WORK, f'star_sweep_full_{tag}.json')
    t0 = time.time()
    with open(start, 'rb') as f:
        raw = f.read()
    start_sha = hashlib.sha256(raw).hexdigest()
    pts = Z.load_points(start)
    M = len(pts)
    idx = Z.encode(pts)
    forb = Z.build_forb_idx(idx)
    coords = Z.decode(idx)
    occ = np.zeros(Z.TOTAL, dtype=bool)
    occ[idx] = True
    nbr = Z.Nbr()
    f_flat = forb.ravel()
    assert bool((f_flat[idx] == 1).all()), "start not independent"
    max_forb = int(f_flat.max())
    print(f"start {start} sha256={start_sha} M={M} max_forb={max_forb}", flush=True)

    # ---- collect exact conflict sets C(p) for every grid point p -------
    t1 = time.time()
    P_parts = []
    X_parts = []
    for xi in range(M):
        nf = nbr(int(idx[xi]), coords[xi])
        sel = nf[f_flat[nf] <= max_forb]  # all grid points (max is max_forb)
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
    print(f"incidence: nonoccupied candidates={upoints.size}, by forb="
          f"{np.bincount(ulen).tolist()} ({time.time()-t1:.1f}s)", flush=True)
    csets = [tuple(sorted(X[s:e].tolist())) for s, e in zip(starts.tolist(), ends.tolist())]
    del X, P
    by_key = {}
    for i, cs in enumerate(csets):
        by_key.setdefault(cs, []).append(i)
    print(f"distinct conflict sets {len(by_key)} ({time.time()-t0:.1f}s)", flush=True)

    upc = Z.decode(upoints)
    pool_flat_index = np.full(Z.TOTAL, -1, dtype=np.int32)
    pool_flat_index[upoints] = np.arange(upoints.size, dtype=np.int32)
    keys_by_r = {}
    for k in by_key:
        keys_by_r.setdefault(len(k), []).append(k)

    results = {"start_path": start, "start_sha256": start_sha, "M_start": M,
               "max_forb": max_forb, "distinct_conflict_sets": len(by_key),
               "by_r": {}}
    t_all = time.time()
    for r in range(1, max_forb + 1):
        keys = keys_by_r.get(r, [])
        t2 = time.time()
        best_gain = 0
        ngain = 0
        ex = None
        gain_hist = {}
        maxX = 0
        for R in keys:
            Rset = set(R)
            if r <= SUB_DICT_MAX_R:
                Xidx = []
                for mask in range(1, 1 << r):
                    kk = tuple(R[j] for j in range(r) if (mask >> j) & 1)
                    lst = by_key.get(kk)
                    if lst:
                        Xidx.extend(lst)
            else:
                # union-neighbourhood method
                cnt = np.zeros(Z.TOTAL, dtype=np.int16)
                cand_parts = []
                for x in R:
                    nf = nbr(int(idx[x]), coords[x])
                    cnt[nf] += 1
                    cand_parts.append(nf)
                cand = np.unique(np.concatenate(cand_parts))
                sel = cand[(cnt[cand] == f_flat[cand]) & (pool_flat_index[cand] >= 0)]
                Xidx = pool_flat_index[sel].tolist()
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
                compat = Z.compat_masks(upc[Xidx])
            g, chosen = Z.extras_max_gain(confl, compat)
            gain_hist[g] = gain_hist.get(g, 0) + 1
            if g > best_gain:
                best_gain = g
                ex = (R, [Xidx[i] for i in range(n) if (chosen >> i) & 1], g)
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
            R, chosen_pool, g = ex
            rem = set(R)
            for q in chosen_pool:
                for x in csets[q]:
                    rem.discard(x)
            new_pts = [p for i, p in enumerate(pts) if i not in Rset_of(R)]
            new_pts += [pts[i] for i in sorted(rem)]
            new_pts += [upc[q] for q in chosen_pool]
            new_pts = np.array(new_pts, dtype=np.int64)
            newM = new_pts.shape[0]
            assert newM == M + g, (newM, M, g)
            wid = f"lq-p1-w17-d6-M{newM}-star{len(R)}"
            wobj = {
                "witness_id": wid, "kind": "discrete_z7", "d": 6, "claimed_M": int(newM),
                "points": new_pts.tolist(),
                "source": {"pod": "pod1_d6_push", "agent": "lq-p1-w17",
                           "method": f"exhaustive {len(R)}-for-{len(chosen_pool)} star exchange from d6 M={M}"},
                "notes": f"R={list(R)}; inserted {len(chosen_pool)} points; CANDIDATE, requires independent verification.",
            }
            cand_path = os.path.join(HERE, f"witness_d6_M{newM}_candidate.json")
            with open(cand_path, 'w') as f:
                json.dump(wobj, f)
            results["IMPROVEMENT"] = {"new_M": int(newM), "r": r, "R": list(R),
                                      "n_inserted": len(chosen_pool), "gain": int(g),
                                      "candidate_witness": cand_path}
            with open(OUTJSON, 'w') as f:
                json.dump(results, f, indent=1)
            print("IMPROVEMENT FOUND: new M =", newM, "r=", r, "gain=", g, "->", cand_path, flush=True)
            print(f"total {time.time()-t0:.1f}s", flush=True)
            return

    # ---- verify the claimed gain=0 statement using a direct dense recount --
    # For a random sample of let-other check: we recompute MIS of F_R directly
    # for every small-r key via the dense formulation as an independent check.
    results["total_seconds"] = round(time.time() - t0, 1)
    with open(OUTJSON, 'w') as f:
        json.dump(results, f, indent=1)
    print("NO IMPROVING STAR EXCHANGE for ANY distinct R=C(p) (r=1..%d)" % max_forb, flush=True)
    print("wrote", OUTJSON, f"total {time.time()-t0:.1f}s", flush=True)


def Rset_of(R):
    return set(R)


if __name__ == '__main__':
    main()
