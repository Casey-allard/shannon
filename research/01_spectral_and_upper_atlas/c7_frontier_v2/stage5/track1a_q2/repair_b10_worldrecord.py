#!/usr/bin/env python3
"""
URGENT WORLD-RECORD STRIKE — Track 1A:
1. Inspects exact b=10 matching pairs (min_sh=2 -> c=365) from ref367 & repairs X (365 -> 367)
   inside V \ (N[H] cap N[V]) via exact clique-covered CP-SAT!
   (Recall: b=10, c=367, N>=307 ALREADY gives pure-BPZ >= 3.25900 > Wave25 3.258839 with ZERO HetGao!)
2. Inspects the exact b=15 self-overlap pair (ov=352) of ref367 & its Kempe components!
3. Also tests b=9 subsets of b=10 AND repairs baseR5 + extra moves!
"""
import os
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2")
from calibrate_and_eval import (
    LETTERS, WAVE25_RECORD, id_to_tuple, tuple_to_id,
    verify_realisation_5d, eval_c2_best, evaluate_bpz_ladder, rate_from_int
)
from dual_fixed_x_cpsat import build_c7_5_graph, greedy_clique_cover, save_bpz_hit

WORKDIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2"
N5 = 16807


def find_best_ref367_aut(X0, H, V, coords, nbr):
    """Find best automorphism g(X0) minimizing |g(X0) cap shad| using fast vectorized numpy."""
    in_NH = np.zeros(N5, dtype=bool)
    in_NV = np.zeros(N5, dtype=bool)
    for h in H: in_NH[nbr[h]] = True
    for v in V: in_NV[nbr[v]] = True
    shad = np.where(in_NH & in_NV)[0]
    # Also find the exact shift via 5D FFT across all 768 unique orbits!
    from itertools import permutations
    pow7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    X0_c = coords[X0]  # (367, 5)
    shad_grid = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    sc = coords[shad]
    shad_grid[sc[:,0], sc[:,1], sc[:,2], sc[:,3], sc[:,4]] = 1.0
    shad_fft = np.fft.fftn(shad_grid)

    seen = set()
    hits = []  # (min_sh, -N, X_pts)
    best_sh = 999
    for perm in permutations(range(5)):
        Xp = X0_c[:, perm]
        for mask in range(32):
            sgn = np.array([6 if (mask >> i) & 1 else 1 for i in range(5)], dtype=np.int32)
            Y = (Xp * sgn) % 7
            # Canonical shift via centroid * 5 mod 7
            cent = (Y.sum(axis=0) * 5) % 7
            Yc = (Y - cent) % 7
            ids = np.sort(Yc @ pow7)
            key = ids.tobytes()
            if key in seen:
                continue
            seen.add(key)
            # Correlation: |(Yc + t) cap shad| = IFFT(FFT(shad) * conj(FFT(Yc)))
            g = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
            g[Yc[:,0], Yc[:,1], Yc[:,2], Yc[:,3], Yc[:,4]] = 1.0
            corr = np.rint(np.fft.ifftn(shad_fft * np.conj(np.fft.fftn(g))).real).astype(np.int32)
            m = int(corr.min())
            if m <= best_sh + 1 and m <= 4:
                if m < best_sh:
                    best_sh = m
                ts = np.argwhere(corr == m)
                for t in ts[:5]:
                    X_cand = ((Yc + t) % 7) @ pow7
                    N_cnt = int(np.sum((~in_NH[X_cand]) & (~in_NV[X_cand])))
                    hits.append((m, -N_cnt, X_cand.tolist()))
    hits.sort(key=lambda z: (z[0], z[1]))
    return hits, in_NH, in_NV, shad


def repair_X_cpsat(X_init, in_NH, in_NV, B, H, V, nbr, k_unlock_list, time_limit=20.0, tag=""):
    """
    Given X_init (size 367) with a few vertices hitting shad = NH cap NV,
    drop bad vertices + k_unlock nearby vertices of X_init, and solve exact MaxIS
    in V \ shad \ N[X_fix] maximizing |X'| (target 367!) and clean N = |X' \ (NH U NV)|!
    """
    shad_mask = in_NH & in_NV
    bad = [x for x in X_init if shad_mask[x]]
    good = [x for x in X_init if not shad_mask[x]]
    # Rank good vertices by proximity to bad vertices (shared closed-nbr count or L1 dist)
    bad_nbr = np.zeros(N5, dtype=np.int16)
    for b in bad:
        bad_nbr[nbr[b]] += 1
    good_scored = []
    for g in good:
        ov = int(np.sum(bad_nbr[nbr[g]]))
        good_scored.append((ov, g))
    good_scored.sort(reverse=True)

    for k_un in k_unlock_list:
        unlock = set(g for _, g in good_scored[:k_un])
        X_fix = [g for g in good if g not in unlock]
        blocked = shad_mask.copy()
        for x in X_fix:
            blocked[nbr[x]] = True
        U = np.where(~blocked)[0]
        nU = len(U)
        need = 367 - len(X_fix)
        if nU < need:
            continue
        u_to_i = {int(v): i for i, v in enumerate(U)}
        in_U = np.zeros(N5, dtype=bool); in_U[U] = True
        adj_loc = [set() for _ in range(nU)]
        for i, v in enumerate(U):
            for w in nbr[v]:
                if w != v and in_U[w]:
                    adj_loc[i].add(u_to_i[int(w)])
        cliques = greedy_clique_cover(U, adj_loc)

        model = cp_model.CpModel()
        xv = [model.NewBoolVar(f"x{i}") for i in range(nU)]
        for clq in cliques:
            model.Add(sum(xv[i] for i in clq) <= 1)
        model.Add(sum(xv) >= need)  # Require EXACT |X'| >= 367!
        # Objective: maximize |X'| * 1000 + clean N count!
        is_clean = [1 if (not in_NH[v] and not in_NV[v]) else 0 for v in U]
        model.Maximize(sum((1000 + is_clean[i]) * xv[i] for i in range(nU)))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = time_limit
        solver.parameters.num_search_workers = 16
        t0 = time.time()
        st = solver.Solve(model)
        dt = time.time() - t0
        st_nm = solver.StatusName(st)
        print(f"  [REPAIR {tag} k={k_un:3d}] nU={nU:4d} clq={len(cliques):4d} need={need:3d} -> {st_nm:8s} ({dt:.2f}s)", flush=True)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            X_new = list(X_fix) + [int(U[i]) for i in range(nU) if solver.Value(xv[i])]
            N_out = [x for x in X_new if not in_NH[x] and not in_NV[x]]
            A_out = [x for x in X_new if in_NV[x] and not in_NH[x]]
            D_out = [x for x in X_new if in_NH[x] and not in_NV[x]]
            sets_dict = {
                "B": [id_to_tuple(v) for v in sorted(B)],
                "N": [id_to_tuple(v) for v in sorted(N_out)],
                "A": [id_to_tuple(v) for v in sorted(A_out)],
                "D": [id_to_tuple(v) for v in sorted(D_out)],
                "O": [id_to_tuple(v) for v in sorted(H)],
                "H": [id_to_tuple(v) for v in sorted(H)],
                "V": [id_to_tuple(v) for v in sorted(V)],
            }
            ok, msg = verify_realisation_5d(sets_dict)
            assert ok, f"REPAIR VERIFY FAILED: {msg}"
            w5 = {l: len(sets_dict[l]) for l in LETTERS}
            c2_10 = eval_c2_best(w5, w5)
            r_bpz, info = evaluate_bpz_ladder(w5, max_k=28)
            beat = ">>> WORLD RECORD BREAKTHROUGH!! <<<" if (r_bpz > WAVE25_RECORD or c2_10 >= 135092) else ""
            print(f"    *** REPAIRED TO c={len(X_new)}! w5={w5} | 10D={c2_10} | pure-BPZ={r_bpz:.12f} (d={info[1]}) {beat}", flush=True)
            if r_bpz > WAVE25_RECORD or c2_10 >= 135092:
                outp = os.path.join(WORKDIR, f"WIN_REPAIR_{tag}_k{k_un}.txt")
                save_bpz_hit(outp, sets_dict, w5, r_bpz, c2_10, info)
                print(f"    *** SAVED WORLD-RECORD WITNESS TO {outp} ***", flush=True)
            return (r_bpz, c2_10, w5, sets_dict, info)
    return None


def main():
    coords, nbr = build_c7_5_graph()
    d = np.load(os.path.join(WORKDIR, "baseR5.npz"))
    X0 = [int(x) for x in d["X"]]

    # 1. Inspect the 5 matching pairs -> b=10 (mask 0, 4, 6, 7, 15 had min_sh=2!)
    pair_list = [
        ((8168, 6110), (4436, 6494)),
        ((12571, 12277), (16497, 14733)),
        ((13200, 13158), (15868, 15910)),
        ((10956, 13358), (1641, 16046)),
        ((13713, 13677), (15691, 15685)),
    ]

    print("=== STRIKE 1: Repairing X (365 -> 367) on b=10 matching pairs (masks 0, 4, 6, 7, 15) ===", flush=True)
    for mask in [0, 4, 6, 7, 15]:
        H, V, all_bl = [], [], []
        for i in range(5):
            p0, p1 = pair_list[i]
            if (mask >> i) & 1:
                p0, p1 = p1, p0
            all_bl.extend([p0[0], p1[0]])
            H.extend([p0[1], p1[0]])
            V.extend([p1[1], p0[0]])
        bls = set(all_bl)
        B = sorted(v for v in X0 if v not in bls)
        H, V = sorted(H), sorted(V)
        hits, in_NH, in_NV, shad = find_best_ref367_aut(X0, H, V, coords, nbr)
        print(f"\n[b=10 mask={mask}] |shad|={len(shad)}, top aut hits: {[(h[0], -h[1]) for h in hits[:6]]}", flush=True)
        for hi in range(min(3, len(hits))):
            sh, negN, X_init = hits[hi]
            res = repair_X_cpsat(
                X_init, in_NH, in_NV, B, H, V, nbr,
                k_unlock_list=[12, 24, 40, 65, 95, 130], time_limit=25.0,
                tag=f"b10_m{mask}_h{hi}"
            )
            if res is not None and res[0] > WAVE25_RECORD:
                print("\n!!! WORLD RECORD SHATTERED ON b=10 !!!", flush=True)
                return

    # 2. Also test b=9 (drop 1 of the 10 single-site moves, i.e., 4 full pairs + 1 half-pair -> b=9!)
    print("\n=== STRIKE 2: Testing b=9 (4 pairs + 1 half-pair) -> min_sh & repair ===", flush=True)
    for drop_pair in range(5):
        H, V, all_bl = [], [], []
        for i in range(5):
            p0, p1 = pair_list[i]
            if i == drop_pair:
                # only move p0 (not p1), so B keeps p1[0]
                all_bl.append(p0[0])
                H.append(p0[1])
                V.append(p0[0])
            else:
                all_bl.extend([p0[0], p1[0]])
                H.extend([p0[1], p1[0]])
                V.extend([p1[1], p0[0]])
        bls = set(all_bl)
        B = sorted(v for v in X0 if v not in bls)
        H, V = sorted(H), sorted(V)
        hits, in_NH, in_NV, shad = find_best_ref367_aut(X0, H, V, coords, nbr)
        print(f"[b=9 drop={drop_pair}] |shad|={len(shad)}, top aut hits: {[(h[0], -h[1]) for h in hits[:5]]}", flush=True)
        for hi in range(min(2, len(hits))):
            sh, negN, X_init = hits[hi]
            if sh == 0:
                N_out = [x for x in X_init if not in_NH[x] and not in_NV[x]]
                A_out = [x for x in X_init if in_NV[x] and not in_NH[x]]
                D_out = [x for x in X_init if in_NH[x] and not in_NV[x]]
                sets_dict = {
                    "B": [id_to_tuple(v) for v in sorted(B)],
                    "N": [id_to_tuple(v) for v in sorted(N_out)],
                    "A": [id_to_tuple(v) for v in sorted(A_out)],
                    "D": [id_to_tuple(v) for v in sorted(D_out)],
                    "O": [id_to_tuple(v) for v in sorted(H)],
                    "H": [id_to_tuple(v) for v in sorted(H)],
                    "V": [id_to_tuple(v) for v in sorted(V)],
                }
                ok, msg = verify_realisation_5d(sets_dict)
                assert ok
                w5 = {l: len(sets_dict[l]) for l in LETTERS}
                c2_10 = eval_c2_best(w5, w5)
                r_bpz, info = evaluate_bpz_ladder(w5, max_k=28)
                print(f"  *** EXACT ZERO-SHADOW b=9!! w5={w5} 10D={c2_10} pure-BPZ={r_bpz:.12f} (d={info[1]}) ***", flush=True)
                if r_bpz > WAVE25_RECORD:
                    outp = os.path.join(WORKDIR, f"WIN_b9_drop{drop_pair}_h{hi}.txt")
                    save_bpz_hit(outp, sets_dict, w5, r_bpz, c2_10, info)
                    print(f"  *** SAVED WORLD-RECORD WITNESS TO {outp} ***", flush=True)
                    return
            else:
                res = repair_X_cpsat(
                    X_init, in_NH, in_NV, B, H, V, nbr,
                    k_unlock_list=[12, 24, 45, 80, 120], time_limit=20.0,
                    tag=f"b9_d{drop_pair}_h{hi}"
                )
                if res is not None and res[0] > WAVE25_RECORD:
                    return


if __name__ == "__main__":
    main()
