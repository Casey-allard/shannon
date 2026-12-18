#!/usr/bin/env python3
"""
d5_central_negI_breaker.py
Attack the UNIQUE Order-2 symmetry in B_5 that commutes with the irreducible det=382 Bragg matrix
K = skew_circ(3, 1, -1, -1, 0): central inversion -I (w -> -w mod 7)!
  - Any -I-invariant M=367 crystal has raw_inv = max_inv = 367 > baseR5's 342..346 -> STRICTLY NON-baseR5!
  - And if M=368 (= 184 antipodal pairs, excluding 0) were ever reached, it would break M=367 directly!
  - Under shared -I symmetry, every clean antipodal swap orbit multiplies by 2 (q^k instead of q^{2k}).
"""
import itertools
import json
import multiprocessing as mp
import sys
import time
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from audit_suite import project_h6_s2a_concrete_lower_bound

N5 = 7 ** 5
POW7 = np.array([7 ** (4 - c) for c in range(5)], dtype=np.int64)
BITS5 = np.array(list(itertools.product((0, 1), repeat=5)), dtype=np.int8)
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)
ALL_COORDS = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int8)


def build_negI_quotient():
    neg_coords = (7 - ALL_COORDS) % 7
    neg_id = (neg_coords.astype(np.int64) * POW7[None, :]).sum(axis=1)
    orbits = []
    vid_to_orb = np.full(N5, -1, dtype=np.int32)
    # Orbit 0 = fixed point (0,0,0,0,0)
    orbits.append(np.array([0], dtype=np.int32))
    vid_to_orb[0] = 0
    for v in range(1, N5):
        nv = int(neg_id[v])
        if v < nv:
            # Check if v and -v conflict: L_inf(v, -v) <= 1 iff 2*v in {-1,0,1} mod 7 iff v in {0, 3, 4} for ALL coords!
            # Wait: 2*3=6=-1, 2*4=1! So v in {0,3,4}^5 conflicts with -v!
            df = np.abs(ALL_COORDS[v].astype(np.int16) - ALL_COORDS[nv].astype(np.int16))
            if np.all(np.minimum(df, 7 - df) <= 1):
                continue
            oid = len(orbits)
            orbits.append(np.array([v, nv], dtype=np.int32))
            vid_to_orb[v] = oid
            vid_to_orb[nv] = oid
    weights = np.array([len(o) for o in orbits], dtype=np.int32)
    return orbits, weights, vid_to_orb


def make_det382_bragg_points():
    # K = skew_circ(3, 1, -1, -1, 0), det = 382
    c = [3, 1, -1, -1, 0]
    K = np.zeros((5, 5), dtype=np.int64)
    for r in range(5):
        for j in range(5):
            k = (j - r) % 5
            sgn = -1 if j < r else 1
            K[r, j] = sgn * c[k]
    det_i = int(round(abs(np.linalg.det(K.astype(np.float64)))))
    assert det_i == 382
    adjK = np.rint(np.linalg.det(K.astype(np.float64)) * np.linalg.inv(K.astype(np.float64))).astype(np.int64)
    if np.linalg.det(K.astype(np.float64)) < 0:
        adjK = -adjK
    seen = {(0, 0, 0, 0, 0)}
    res = [np.zeros(5, dtype=np.int64)]
    idx = 0
    while idx < len(res) and len(seen) < det_i:
        cur = res[idx]
        idx += 1
        for col in range(5):
            nr = (cur + adjK[:, col]) % det_i
            kt = (int(nr[0]), int(nr[1]), int(nr[2]), int(nr[3]), int(nr[4]))
            if kt not in seen:
                seen.add(kt)
                res.append(nr)
    pts = np.array(res, dtype=np.float64) * (7.0 / det_i)
    disc = np.rint(pts).astype(np.int64) % 7
    return np.unique((disc * POW7[None, :]).sum(axis=1))


def worker_negI(args):
    wid, duration_sec, seed, include_zero_mode = args
    rng = np.random.default_rng(seed)
    t0 = time.time()
    orbits, weights, vid_to_orb = build_negI_quotient()
    n_orbs = len(orbits)
    rep_coords = np.array([ALL_COORDS[o[0]] for o in orbits], dtype=np.int8)

    # Seed from det=382 Bragg (peel conflicts in random order so each worker starts from a different basin!)
    bragg_vids = make_det382_bragg_points()
    bragg_oids = sorted({int(vid_to_orb[v]) for v in bragg_vids if vid_to_orb[v] >= 0})
    rng.shuffle(bragg_oids)

    blk = np.zeros(N5, dtype=np.int16)
    in_S = np.zeros(n_orbs, dtype=np.bool_)
    pen = np.zeros(n_orbs, dtype=np.int16)

    def add_o(oid):
        in_S[oid] = True
        for u in orbits[oid]:
            nb = (((ALL_COORDS[u][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
            blk[nb] += 1

    def rem_o(oid):
        in_S[oid] = False
        nbs = []
        for u in orbits[oid]:
            nb = (((ALL_COORDS[u][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
            blk[nb] -= 1
            nbs.append(nb)
        return np.concatenate(nbs)

    # Optionally forbid/force origin 0 (testing both 367 = 1 + 183*2 AND 368 = 184*2!)
    if include_zero_mode == "force_zero":
        add_o(0)
    for oid in bragg_oids:
        if oid == 0 and include_zero_mode == "forbid_zero":
            continue
        if not in_S[oid] and np.all(blk[orbits[oid]] == 0):
            add_o(oid)
    for oid in rng.permutation(n_orbs):
        if oid == 0 and include_zero_mode == "forbid_zero":
            continue
        if not in_S[oid] and np.all(blk[orbits[oid]] == 0):
            add_o(int(oid))

    best_oids = list(np.flatnonzero(in_S))
    best_sz = int(weights[best_oids].sum())
    print(f"  [negI W{wid:02d} {include_zero_mode:11s}] init |S|={best_sz}", flush=True)

    iters = 0
    opt_cnt = 0
    stag = 0
    while time.time() - t0 < duration_sec:
        iters += 1
        cur_arr = np.flatnonzero(in_S)
        # Alternate 2-slice (preserving -I symmetry: x_a in {v, -v}!) and spatial ball in quotient!
        if rng.random() < 0.55:
            c1, c2 = rng.choice(5, size=2, replace=False)
            v1 = int(rng.choice([0, 1, 2, 3]))
            v2 = int(rng.choice([0, 1, 2, 3]))
            v1s = {v1, (7 - v1) % 7}
            v2s = {v2, (7 - v2) % 7}
            drop_oids = [int(o) for o in cur_arr
                         if (int(rep_coords[o, c1]) in v1s) and (int(rep_coords[o, c2]) in v2s)]
            if len(drop_oids) < 10:
                # widen to 1-slice symmetric pair {v1, -v1} + half of c2
                drop_oids = [int(o) for o in cur_arr if int(rep_coords[o, c1]) in v1s]
            if len(drop_oids) > 45:
                drop_oids = list(rng.choice(drop_oids, size=45, replace=False))
        else:
            c_v = ALL_COORDS[int(orbits[int(rng.choice(cur_arr))][0])]
            rc = rep_coords[cur_arr]
            # min distance to c_v or -c_v
            d1 = np.minimum(np.abs(rc.astype(np.int16) - c_v[None, :]), 7 - np.abs(rc.astype(np.int16) - c_v[None, :]))
            mc = (7 - c_v) % 7
            d2 = np.minimum(np.abs(rc.astype(np.int16) - mc[None, :]), 7 - np.abs(rc.astype(np.int16) - mc[None, :]))
            sc = np.minimum(d1.sum(axis=1), d2.sum(axis=1)).astype(np.float64) + rng.random(len(cur_arr)) * 0.6
            k_drop = int(rng.integers(24, min(52, len(cur_arr))))
            drop_oids = [int(cur_arr[i]) for i in np.argpartition(sc, k_drop)[:k_drop]]

        if include_zero_mode == "force_zero" and 0 in drop_oids:
            drop_oids.remove(0)
        if not drop_oids:
            continue

        dropped_w = int(weights[drop_oids].sum())
        cands = []
        for o in drop_oids:
            cands.append(rem_o(o))
        cand_vs = np.unique(np.concatenate(cands))
        cand_os = np.unique(vid_to_orb[cand_vs])
        cand_os = cand_os[cand_os >= 0]
        U_oids = [int(o) for o in cand_os
                  if (not in_S[o]) and np.all(blk[orbits[o]] == 0)
                  and not (o == 0 and include_zero_mode == "forbid_zero")]

        if len(U_oids) > 440:
            drop_set = set(drop_oids)
            extras = [o for o in U_oids if o not in drop_set]
            rng.shuffle(extras)
            U_oids = list(drop_oids) + extras[:max(10, 440 - len(drop_oids))]

        m = len(U_oids)
        if m <= len(drop_oids):
            for o in drop_oids:
                add_o(o)
            continue

        all_v = []
        all_oi = []
        for i_o, o in enumerate(U_oids):
            for u in orbits[o]:
                all_v.append(int(u))
                all_oi.append(i_o)
        uc = ALL_COORDS[all_v]
        u_oi = np.array(all_oi, dtype=np.int32)
        c_coords = (uc[:, None, :] - BITS5[None, :, :]) % 7
        cube_ids = (c_coords.astype(np.int64) * POW7[None, None, :]).sum(axis=2)
        fc = cube_ids.ravel()
        fi = np.repeat(u_oi, 32)
        ord_i = np.argsort(fc, kind="quicksort")
        sc_a, si_a = fc[ord_i], fi[ord_i]
        br = np.flatnonzero(sc_a[1:] != sc_a[:-1]) + 1
        starts, ends = np.r_[0, br], np.r_[br, len(sc_a)]
        uniq_clq = set()
        for s_i, e_i in zip(starts, ends):
            if e_i - s_i >= 2:
                cl = tuple(sorted(set(int(z) for z in si_a[s_i:e_i])))
                if len(cl) >= 2:
                    uniq_clq.add(cl)

        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        for clq in uniq_clq:
            if len(clq) == 2:
                model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
            else:
                model.AddAtMostOne([x[i] for i in clq])

        drop_set = set(drop_oids)
        do_pulse = (stag >= 24) and (wid % 2 == 1)
        if do_pulse:
            old_v = [x[i] for i, o in enumerate(U_oids) if o in drop_set]
            if len(old_v) >= 4:
                model.Add(sum(old_v) <= int(len(old_v) * 0.5))

        coeffs = [int(weights[o]) * 10000 + (0 if o in drop_set else 35) - min(int(pen[o]), 40) * 2 + int(rng.integers(0, 15))
                  for o in U_oids]
        model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 0.65
        solver.parameters.num_search_workers = 1
        solver.parameters.random_seed = int(rng.integers(1, 1000000))
        st = solver.Solve(model)

        acc = False
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            if st == cp_model.OPTIMAL:
                opt_cnt += 1
            chosen = [U_oids[i] for i in range(m) if solver.Value(x[i]) == 1]
            nw = int(weights[chosen].sum())
            min_w = (dropped_w - 2) if do_pulse else dropped_w
            if nw >= min_w:
                for o in chosen:
                    add_o(o)
                acc = True
                stag = 0 if (do_pulse or nw > dropped_w) else (stag + 1)
        if not acc:
            for o in drop_oids:
                add_o(o)
            stag += 1

        pen[in_S] += 1
        if pen.max() > 45:
            pen >>= 1

        tot = int(weights[in_S].sum())
        if tot > best_sz:
            best_sz = tot
            best_oids = list(np.flatnonzero(in_S))
            print(f"  [{time.time()-t0:5.1f}s] negI W{wid:02d} ({include_zero_mode:11s}) NEW BEST |S|={best_sz} (it={iters}, OPT={opt_cnt})",
                  flush=True)

    best_vids = sorted(int(u) for o in best_oids for u in orbits[o])
    return wid, include_zero_mode, best_sz, best_vids, best_oids, iters, opt_cnt


def main():
    dur = float(sys.argv[1]) if len(sys.argv) > 1 else 55.0
    out_json = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_central_negI_out.json"
    modes = ["free"] * 4 + ["force_zero"] * 4 + ["forbid_zero"] * 4
    jobs = [(w, dur, 20268800 + w * 7919, modes[w]) for w in range(12)]
    t0 = time.time()
    print(f"[d5_central_negI_breaker] Running 12T x {dur:.0f}s on irreducible-Bragg-compatible Order-2 (-I) quotient!", flush=True)
    with mp.Pool(processes=12) as pool:
        res = pool.map(worker_negI, jobs)
    res.sort(key=lambda r: -r[2])
    for r in res:
        print(f"  W{r[0]:02d} ({r[1]:11s}): |S|={r[2]} | it={r[5]} OPT={r[6]}", flush=True)
    top = res[0]
    out = {
        "elapsed_sec": time.time() - t0,
        "best_size": top[2], "mode": top[1],
        "summary": [{"wid": r[0], "mode": r[1], "size": r[2], "iters": r[5], "opt": r[6]} for r in res],
        "best_vertices": ALL_COORDS[top[3]].tolist(),
        "top_sets": [{"wid": r[0], "mode": r[1], "size": r[2], "vertices": ALL_COORDS[r[3]].tolist()}
                     for r in res if r[2] >= 366],
    }
    with open(out_json, "w") as f:
        json.dump(out, f)
    print(f"[d5_central_negI_breaker] DONE in {time.time()-t0:.1f}s -> best |S|={top[2]}", flush=True)


if __name__ == "__main__":
    main()
