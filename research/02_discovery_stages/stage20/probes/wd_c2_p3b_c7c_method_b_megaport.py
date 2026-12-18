#!/usr/bin/env python3
r"""Stage 20 Cycle 2 — Track D-C2.1(iii) TURBO: Exact Method B (Joint Fixed-X dh=0 CP-SAT)
on (C_7^c)^8 (320v, b_max=108!), (C_7^c)^7 (152v), and (C_7^c)^6 (73v)!

Key insight: instead of picking (H, V) blindly and praying X misses N[H] cap N[V],
fix X = g(I) + t (chosen by: (a) identity/random shifts, (b) high-coincidence shifts
maximizing |I cap (g(I)+t)|, and (c) sparse-hole cloud shifts!) and solve EXACT CP-SAT
over ALL k<=2 candidates (982 on 320v!) for the MAXIMUM collective port b with
STRICTLY ZERO DOUBLE-HITS (dh == 0) against X!
Verifies full Letter.sep + evaluates exact LayeredSubstLower BPZTables + CLARABEL theta!
"""
import json, math, os, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from c1_partgadget_b1_to_8 import eval_bpz_tower
from realisation_sdp_and_cat import weighted_lovasz_theta, build_graph_adj
sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/probes")
from wd_c2_p3_c7c_collective_ports import (
    load_c7c_witness, bitsliced_tightness_c7c, greedy_clique_cover_c7c,
    verify_letter_sep_c7c, halo_c7c_grid, is_indep_c7c,
)

OUT = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"

def method_b_c7c(name, pts, d, k_max=2, n_trials=40, tlim_per_trial=2.5, max_cands=2500):
    t0 = time.time()
    M = len(pts)
    assert is_indep_c7c(pts)
    t_hist, free_pts, cands_pts, blockers = bitsliced_tightness_c7c(pts, d, k_max=k_max)
    if len(cands_pts) > max_cands:
        idx1 = [i for i in range(len(cands_pts)) if len(blockers[i]) == 1]
        idx2 = [i for i in range(len(cands_pts)) if len(blockers[i]) >= 2]
        keep = idx1 + idx2[:max(0, max_cands - len(idx1))]
        cands_pts = [cands_pts[i] for i in keep]
        blockers = [blockers[i] for i in keep]
    nc = len(cands_pts)
    cliques = greedy_clique_cover_c7c(cands_pts, d)
    P_arr = np.asarray(pts, dtype=np.int8)
    C_arr = np.asarray(cands_pts, dtype=np.int8)
    print(f"\n=== METHOD B (dh=0) on {name} (d={d}, M={M}, base={M**(1/d):.9f}, cands={nc}, clq={len(cliques)}, prep={time.time()-t0:.1f}s) ===", flush=True)

    # Generate diverse X alignments:
    #  - Half: high-coincidence / structured shifts of auts of I (including identity perm + non-zero shifts!)
    #  - Half: random auts + random shifts (plus shift that maximizes |I cap (g(I)+t)| via quick pairs!)
    rng = np.random.default_rng(20260800 + d)
    H6 = build_graph_adj("H6")
    best = (M ** (1.0 / d), None)

    for tr in range(n_trials):
        if tr == 0:
            # Identity perm, shift = (0,...,0,1) -> pure 1-coord non-adjacent shift? Wait in C_7^c, diff 1 is NON-EDGE!
            perm = np.arange(d); flips = np.zeros(d, dtype=int)
            sh = np.zeros(d, dtype=np.int8); sh[0] = 1
        elif tr <= 8:
            # Pure shift by vector with 1s and 6s (every shift with a 1 or 6 makes I and I+sh DISJOINT AND NON-ADJACENT?!
            # WAIT A SECOND! If shift s has s_k in {1,6} for SOME k, then for EVERY p in I, p and p+s are NON-ADJACENT!)
            perm = np.arange(d) if tr <= 4 else rng.permutation(d)
            flips = np.zeros(d, dtype=int) if tr <= 4 else rng.integers(0, 2, size=d)
            sh = rng.integers(0, 7, size=d, dtype=np.int8)
            if tr <= 4:
                sh = np.zeros(d, dtype=np.int8)
                sh[tr % d] = 1
                if tr >= 3:
                    sh[(tr + 1) % d] = 1
        elif tr <= 18:
            # High-coincidence: pick random p1, p2 in I and align g(p2) onto p1 (exact shift p1 - g(p2)!)
            perm = rng.permutation(d)
            flips = rng.integers(0, 2, size=d)
            p1 = P_arr[int(rng.integers(0, M))]
            p2 = P_arr[int(rng.integers(0, M))][perm].copy()
            for ax in range(d):
                if flips[ax]: p2[ax] = (-p2[ax]) % 7
            sh = (p1 - p2) % 7
        else:
            perm = rng.permutation(d)
            flips = rng.integers(0, 2, size=d)
            sh = rng.integers(0, 7, size=d, dtype=np.int8)

        X_arr = P_arr[:, perm].copy()
        for ax in range(d):
            if flips[ax]: X_arr[:, ax] = (-X_arr[:, ax]) % 7
        X_arr = (X_arr + sh[None, :]) % 7

        # Vectorized hits: which vertices of I and C conflict with each x in X?
        # close in (C_7^c)^d iff forall ax, (x - p) % 7 not in {1, 6}!
        dI = (X_arr[:, None, :] - P_arr[None, :, :]) % 7
        hitI = np.all((dI != 1) & (dI != 6), axis=2)  # (M, M)
        dC = (X_arr[:, None, :] - C_arr[None, :, :]) % 7
        hitC = np.all((dC != 1) & (dC != 6), axis=2)  # (M, nc)

        m = cp_model.CpModel()
        y = [m.NewBoolVar(f"y{i}") for i in range(M)]
        z = [m.NewBoolVar(f"z{c}") for c in range(nc)]
        for ci in range(nc):
            for si in blockers[ci]:
                m.Add(z[ci] <= y[si])
        for clq in cliques:
            m.Add(sum(z[c] for c in clq) <= 1)
        # Strict dh == 0: for each x in X, cannot hit BOTH S (y) AND Q (z)!
        for xi in range(M):
            is_I = np.where(hitI[xi])[0]
            is_C = np.where(hitC[xi])[0]
            if len(is_I) > 0 and len(is_C) > 0:
                hh = m.NewBoolVar(f"h{xi}")
                vh = m.NewBoolVar(f"v{xi}")
                for i in is_I: m.Add(y[int(i)] <= hh)
                for c in is_C: m.Add(z[int(c)] <= vh)
                m.Add(hh + vh <= 1)
        m.Add(sum(z) >= sum(y))
        m.Maximize(sum(z))
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = tlim_per_trial
        s.parameters.num_search_workers = 8
        st = s.Solve(m)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            continue
        b = int(s.ObjectiveValue())
        if b == 0:
            continue
        S_idx = [i for i in range(M) if s.Value(y[i]) == 1]
        Q_idx = [c for c in range(nc) if s.Value(z[c]) == 1]
        # Compute exact A, D, N!
        h_mask = np.any(hitI[:, S_idx], axis=1)
        v_mask = np.any(hitC[:, Q_idx], axis=1)
        dh_chk = int(np.sum(h_mask & v_mask))
        assert dh_chk == 0
        D_c = int(np.sum(h_mask & (~v_mask)))
        A_c = int(np.sum(v_mask & (~h_mask)))
        N_c = M - A_c - D_c
        B_c = M - b
        if A_c == 0 or D_c == 0:
            continue
        r1, d1 = eval_bpz_tower(B_c, N_c, A_c, D_c, b, b, b, d0=d)
        r2, d2 = eval_bpz_tower(B_c, N_c, D_c, A_c, b, b, b, d0=d)
        r, desc = (r1, d1) if r1 >= r2 else (r2, "sig:" + d2)
        if r > best[0] + 1e-10:
            th_res = weighted_lovasz_theta(H6, [B_c, N_c, A_c, D_c, b, b])
            th_r = (float(th_res[0]) if isinstance(th_res, (tuple, list)) else float(th_res)) ** (1.0 / d)
            td = {}
            for c in Q_idx:
                k = len(blockers[c]); td[k] = td.get(k, 0) + 1
            print(f"  [tr={tr:2d} {s.StatusName(st):8s}] NEW BEST b={b:2d} (td={td}) w=[B={B_c},N={N_c},A={A_c},D={D_c},H=V=O={b}] -> BPZ={r:.9f} ({desc}), th={th_r:.9f}", flush=True)
            best = (r, (b, S_idx, Q_idx, X_arr.copy(), (B_c, N_c, A_c, D_c), desc, th_r))

    if best[1] is not None:
        r, (b, S_idx, Q_idx, X_arr, (B_c, N_c, A_c, D_c), desc, th_r) = best
        B_pts = [pts[i] for i in range(M) if i not in set(S_idx)]
        H_pts = [pts[i] for i in S_idx]
        V_pts = [cands_pts[c] for c in Q_idx]
        O_pts = H_pts
        X_pts = [tuple(int(c) for c in row) for row in X_arr]
        hH = halo_c7c_grid(H_pts, d)
        hV = halo_c7c_grid(V_pts, d)
        N_p, A_p, D_p = [], [], []
        for x in X_pts:
            hh, vh = bool(hH[x]), bool(hV[x])
            assert not (hh and vh), "Double hit!"
            if hh: D_p.append(x)
            elif vh: A_p.append(x)
            else: N_p.append(x)
        ok, msg = verify_letter_sep_c7c(B_pts, N_p, A_p, D_p, O_pts, H_pts, V_pts)
        assert ok, f"VERIFY FAILED: {msg}"
        wpath = f"{OUT}/witness_c2_wd_c7c_d{d}_M{M}_methB_b{b}_CHAMPION.json"
        json.dump({
            "graph": f"(C_7^c)^{d}", "d": d, "base_M": M, "b": b, "source": f"Wedge D Method B on {name}",
            "weights": {"B": len(B_pts), "N": len(N_p), "A": len(A_p), "D": len(D_p), "O": len(O_pts), "H": len(H_pts), "V": len(V_pts)},
            "bpz_lb": r, "bpz_desc": desc, "theta_H6_ub": th_r, "verified_letter_sep": True,
            "B": [list(p) for p in B_pts], "N": [list(p) for p in N_p],
            "A": [list(p) for p in A_p], "D": [list(p) for p in D_p],
            "O": [list(p) for p in O_pts], "H": [list(p) for p in H_pts], "V": [list(p) for p in V_pts],
        }, open(wpath, "w"))
        print(f"  *** SAVED VERIFIED METHOD B CHAMPION: {wpath} (b={b}, BPZ={r:.9f}, th={th_r:.9f}) ***", flush=True)

def main():
    for nm, fn, d, km, nt in [
        ("c7c_d8_M320", f"{OUT}/witness_c2_c7c_d8_M320_lifted.json", 8, 2, 45),
        ("c7c_d7_M152", f"{OUT}/witness_c2_c7c_d7_M152_lifted.json", 7, 2, 40),
        ("c7c_d6_M73",  f"{OUT}/witness_c1_c7c_d6_M73_lifted.json",  6, 3, 40),
    ]:
        if os.path.exists(fn):
            pts = load_c7c_witness(fn, d)
            method_b_c7c(nm, pts, d, k_max=km, n_trials=nt, tlim_per_trial=2.5)

if __name__ == "__main__":
    main()
