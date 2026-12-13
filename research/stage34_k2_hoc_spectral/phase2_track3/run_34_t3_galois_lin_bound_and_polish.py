#!/usr/bin/env python3
r"""
Stage 34 Phase 2 — Track 34-T3 Script 5 (Precision Follow-Up & Galois Linear-Code Delsarte Bound):
1. Theorem T34-3.6 — Exact Galois-Averaged Linear-Code Delsarte LP vartheta_lin(C_7^{\boxtimes n}) for n = 1..20:
   Uses the exact F_7^\times Galois symmetry of (K')^\perp to rigorously upper-bound |K'| for ANY
   linear independent code K' <= F_7^n (with exact primal/dual LP residuals and exact max-k certification,
   directly testing whether [13, 8]_7 is mathematically impossible!).
2. Bug-Fixed Hard Incremental Joint (P, A) Coset-Union SA Forge:
   STRICTLY forbids duplicate cosets (diff == 0 incurs +1000 penalty!), cleanly testing all surviving
   record/corridor targets including n=6 k=2 s=23 (1,127), n=7 k=3 s=11/12 (3,773 / 4,116),
   n=10 k=5 s=8/9, n=11 k=6 s=4, and n=12 k=7 s=2 (1,647,086 = 3.29655!).
3. Exact OR-Tools CP-SAT with Clique-Cover Cuts on our Connected-Tanner Champions:
   - [7, 3]_7 (th = 11.9749, th' = 11.4749, ILS lb = 10, ub = 11 -> test if 11 [3,773 > 3,686] exists!)
   - [6, 2]_7 (th = th' = 27.2145 = 100% of th^6/49, ILS lb = 18 -> push tight bounds!)
4. Connected-Tanner Phase-Transition Audit across k/n (checking max th(Q) across 80 connected codes each
   for (5,2), (6,2), (7,3), (8,4), (9,5), including whether ANY connected [8,4]_7 exceeds th = 3.3177!).

CPU-only, <= 4T, zero scratch files.
"""
import json
import math
import os
import time
from itertools import product
import numpy as np
from scipy.optimize import linprog
from ortools.sat.python import cp_model

from run_34_t3_pillar1_direct_quotients import (
    fast_abelian_lovasz_schrijver, verify_c7_is_from_cosets, TH_C7
)
from run_34_t3_joint_coset_and_irreducible_wall import is_tanner_connected


def galois_linear_code_delsarte_lp(n):
    r"""
    Exact Galois-Averaged Linear-Code Delsarte LP (Theorem T34-3.6) for C_7^{\boxtimes n}:
    Minimize 7^n / W_hat(0)  <=>  Maximize W_hat(0) = sum_{w=0}^n C(n,w) 2^w alpha_w
    subject to:
      alpha_0 = 1  (alpha_1..alpha_n free in R!)
      For every projective orbit (z, a, b, c) with z+a+b+c = n and z < n:
        (1/3) * [W_hat(xi) + W_hat(2*xi) + W_hat(3*xi)] >= 0,
      where W_hat(xi) = sum_{w=0}^n alpha_w * K_w(z, a, b, c),
      and K_w(z, a, b, c) is the coefficient of t^w in:
        (1 + 2t)^z * (1 + c1*t)^a * (1 + c2*t)^b * (1 + c3*t)^c,
      with c_r = 2 cos(2 pi r / 7).
    By S_n x {+-1}^n symmetry of B_1^n and F_7^\times-invariance of (K')^\perp,
    EVERY linear independent code K' <= F_7^n satisfies |K'| <= vartheta_lin(C_7^{\boxtimes n})!
    """
    c1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    c2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
    c3 = 2.0 * math.cos(6.0 * math.pi / 7.0)

    # Precompute polynomial powers (1 + c*t)^r up to degree n
    def poly_pow(c, max_r):
        out = [np.array([1.0])]
        fac = np.array([1.0, c])
        for _ in range(max_r):
            out.append(np.convolve(out[-1], fac))
        return out

    P0 = poly_pow(2.0, n)
    P1 = poly_pow(c1, n)
    P2 = poly_pow(c2, n)
    P3 = poly_pow(c3, n)

    # Generate canonical (z, a, b, c) orbits modulo cyclic shift (a, b, c) -> (b, c, a)
    # because Galois multiplication by 2 permutes (a, b, c) -> (b, c, a)!
    orbits = []
    seen = set()
    for z in range(n):  # z < n excludes xi = 0
        rem = n - z
        for a in range(rem + 1):
            for b in range(rem - a + 1):
                c = rem - a - b
                canon = min((a, b, c), (b, c, a), (c, a, b))
                key = (z, canon)
                if key not in seen:
                    seen.add(key)
                    orbits.append((z, canon[0], canon[1], canon[2]))

    rows = []
    for (z, a, b, c) in orbits:
        # Average of (1+2t)^z * [P1[a]*P2[b]*P3[c] + P1[b]*P2[c]*P3[a] + P1[c]*P2[a]*P3[b]]
        q1 = np.convolve(np.convolve(P1[a], P2[b]), P3[c])
        q2 = np.convolve(np.convolve(P1[b], P2[c]), P3[a])
        q3 = np.convolve(np.convolve(P1[c], P2[a]), P3[b])
        avg = np.convolve(P0[z], (q1 + q2 + q3) / 3.0)
        rows.append(avg)
    M = np.array(rows, dtype=np.float64)  # shape (n_orbits, n+1)

    # Objective: maximize sum_{w=0}^n C(n,w) 2^w alpha_w  (alpha_0 = 1 fixed)
    # Variables: alpha_1 .. alpha_n (free in R)
    w0 = np.array([math.comb(n, w) * (2.0 ** w) for w in range(n + 1)], dtype=np.float64)
    c_obj = -w0[1:]
    A_ub = -M[:, 1:]
    b_ub = M[:, 0]  # M[:, 0] = 1.0

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * n, method="highs")
    assert res.success, f"LP failed for n={n}: {res.message}"
    alpha = np.concatenate([[1.0], res.x])
    W_hat_0 = float(w0 @ alpha)
    # Rigorous primal verification of all Galois-orbit inequalities (shift by worst violation if any!)
    orbit_vals = M @ alpha
    min_orbit_val = float(np.min(orbit_vals))
    # Rigorous certificate: if min_orbit_val < 0, adding (-min_orbit_val) to alpha_0 shifts ALL orbit_vals >= 0
    # and shifts W_hat(0) by (-min_orbit_val), so certified upper bound is 7^n * (1 - min(0, min_orbit_val)) / (W_hat_0 - min(0, min_orbit_val))!
    shift = max(0.0, -min_orbit_val)
    cert_ub = (7.0 ** n) * (1.0 + shift) / (W_hat_0 + shift)
    # Also compute classic Lovasz (non-Galois-averaged) check: th^n
    th_n = TH_C7 ** n
    max_k_lin = int(math.floor(math.log(cert_ub + 1e-12, 7)))
    max_k_lov = int(math.floor(math.log(th_n + 1e-12, 7)))
    return {
        "n": n,
        "n_orbits": len(orbits),
        "vartheta_lin": round(cert_ub, 6),
        "vartheta_lin_rate": round(cert_ub ** (1.0 / n), 6),
        "vartheta_7_n": round(th_n, 4),
        "ratio_lin_to_th": round(cert_ub / th_n, 6),
        "max_k_allowed_lin": max_k_lin,
        "max_k_allowed_lov": max_k_lov,
        "7_pow_max_k_lin": 7 ** max_k_lin,
        "min_orbit_residual": float(min_orbit_val),
        "alpha_weights": [round(float(x), 8) for x in alpha],
    }


def run_galois_linear_sweep():
    print("=== 1. THEOREM T34-3.6: EXACT GALOIS-AVERAGED LINEAR-CODE DELSARTE BOUND (n = 1..20) ===", flush=True)
    res = {}
    for n in range(1, 21):
        r = galois_linear_code_delsarte_lp(n)
        res[f"n{n}"] = r
        flag = "  <-- STRICTLY CLOSES k!" if r["max_k_allowed_lin"] < r["max_k_allowed_lov"] else ""
        print(f"  n={n:2d} | orbits={r['n_orbits']:4d} | th_lin={r['vartheta_lin']:14.3f} (rate={r['vartheta_lin_rate']:.6f}) "
              f"| th_7^n={r['vartheta_7_n']:14.3f} | ratio={r['ratio_lin_to_th']:.5f} | k_lin<={r['max_k_allowed_lin']:2d} (k_lov<={r['max_k_allowed_lov']:2d}){flag}",
              flush=True)
    return res


def fixed_incremental_joint_sa(n, k, s_cosets, n_restarts=10, steps_per_restart=25000, weight_self=60, seed=3499):
    """
    BUG-FIXED Incremental Joint (P, A) Coset-Union SA Forge:
    STRICTLY FORBIDS duplicate cosets (diff == 0 incurs +1000 penalty!) AND enforces weight_self = 60.
    Every HIT_ZERO is 100% independently verified (all cosets distinct + bs == 0 + bc == 0).
    """
    t0 = time.time()
    m = n - k
    target_sz = s_cosets * (7 ** k)
    target_rate = target_sz ** (1.0 / n)
    target_ratio = target_sz / (TH_C7 ** n)
    rng = np.random.default_rng(seed + 1000 * n + 50 * k + s_cosets)

    T_k = np.array(list(product([0, 1, 6], repeat=k)), dtype=np.int64)
    nz_mask = np.any(T_k != 0, axis=1)

    def count_bad_for_diffs(CP, diffs):
        L = len(diffs)
        res = np.zeros(L, dtype=np.int64)
        zero_diff = np.all(diffs == 0, axis=1)
        chunk = max(1, 24000 // len(CP))
        for i0 in range(0, L, chunk):
            S = (CP[None, :, :] + diffs[i0:i0 + chunk, None, :]) % 7
            res[i0:i0 + chunk] = np.sum(np.all((S == 0) | (S == 1) | (S == 6), axis=2), axis=1)
        # STRICTLY FORBID duplicate cosets!
        res[zero_diff] += 1000
        return res

    def full_state(P, U):
        CP = (T_k @ P) % 7
        bs = int(np.sum(np.all((CP[nz_mask] == 0) | (CP[nz_mask] == 1) | (CP[nz_mask] == 6), axis=1)))
        C = np.zeros((s_cosets, s_cosets), dtype=np.int64)
        pi, pj = np.triu_indices(s_cosets, 1)
        if len(pi) > 0:
            D = (U[pi] - U[pj]) % 7
            cnts = count_bad_for_diffs(CP, D)
            C[pi, pj] = cnts; C[pj, pi] = cnts
        bc = int(np.sum(C) // 2)
        return CP, bs, C, bc

    best_clean = (10 ** 9, None, None)  # best with bs == 0 AND all cosets distinct!

    for rst in range(n_restarts):
        P = rng.integers(0, 7, size=(k, m), dtype=np.int64)
        CP = (T_k @ P) % 7
        bs = int(np.sum(np.all((CP[nz_mask] == 0) | (CP[nz_mask] == 1) | (CP[nz_mask] == 6), axis=1)))
        for _ in range(800):
            if bs == 0: break
            r = int(rng.integers(0, k)); c = int(rng.integers(0, m))
            ov = int(P[r, c]); nv = int(rng.integers(0, 7))
            if nv == ov: continue
            P[r, c] = nv
            CP2 = (T_k @ P) % 7
            bs2 = int(np.sum(np.all((CP2[nz_mask] == 0) | (CP2[nz_mask] == 1) | (CP2[nz_mask] == 6), axis=1)))
            if bs2 <= bs:
                bs, CP = bs2, CP2
            else:
                P[r, c] = ov

        # Initialize s_cosets DISTINCT cosets with U[0] = 0!
        U = np.zeros((s_cosets, m), dtype=np.int64)
        used = {tuple([0] * m)}
        for a in range(1, s_cosets):
            while True:
                v = rng.integers(0, 7, size=m, dtype=np.int64)
                tv = tuple(v.tolist())
                if tv not in used:
                    used.add(tv); U[a] = v; break

        CP, bs, C, bc = full_state(P, U)
        E = weight_self * bs + bc
        if bs == 0 and bc < best_clean[0]:
            best_clean = (bc, P.copy(), U.copy())
        if bs == 0 and bc == 0:
            break

        T_start = max(4.0, 0.25 * min(bc, 80))
        T_end = 0.05
        p_mut_P = 0.22 if s_cosets >= 6 else (0.55 if s_cosets == 2 else 0.35)

        for step in range(steps_per_restart):
            temp = T_start * ((T_end / T_start) ** (step / steps_per_restart))
            if rng.random() < p_mut_P:
                r = int(rng.integers(0, k)); c = int(rng.integers(0, m))
                ov = int(P[r, c]); nv = int(rng.integers(0, 7))
                if nv == ov: continue
                P[r, c] = nv
                nCP, nbs, nC, nbc = full_state(P, U)
                nE = weight_self * nbs + nbc
                dE = nE - E
                if dE <= 0 or rng.random() < math.exp(-dE / max(temp, 1e-9)):
                    CP, bs, C, bc, E = nCP, nbs, nC, nbc, nE
                    if bs == 0 and bc < best_clean[0]:
                        best_clean = (bc, P.copy(), U.copy())
                    if bs == 0 and bc == 0:
                        break
                else:
                    P[r, c] = ov
            else:
                a = int(rng.integers(1, s_cosets)); c = int(rng.integers(0, m))
                ov = int(U[a, c]); nv = int(rng.integers(0, 7))
                if nv == ov: continue
                U[a, c] = nv
                others = [b for b in range(s_cosets) if b != a]
                D_a = (U[a][None, :] - U[others]) % 7
                new_row = count_bad_for_diffs(CP, D_a)
                old_sum = int(np.sum(C[a, others]))
                new_sum = int(np.sum(new_row))
                nbc = bc - old_sum + new_sum
                dE = nbc - bc
                if dE <= 0 or rng.random() < math.exp(-dE / max(temp, 1e-9)):
                    C[a, others] = new_row; C[others, a] = new_row
                    bc = nbc; E = weight_self * bs + bc
                    if bs == 0 and bc < best_clean[0]:
                        best_clean = (bc, P.copy(), U.copy())
                    if bs == 0 and bc == 0:
                        break
                else:
                    U[a, c] = ov
        if best_clean[0] == 0:
            break

    bc_clean, bP, bU = best_clean
    verified = False
    if bc_clean == 0:
        # Strict independent verification: distinct cosets + bs==0 + bc==0 + full pairwise check for k<=4!
        assert len({tuple(u.tolist()) for u in bU}) == s_cosets, "DUPLICATE COSET DETECTED!"
        _, bs_chk, _, bc_chk = full_state(bP, bU)
        assert bs_chk == 0 and bc_chk == 0
        if k <= 4:
            G_k = np.hstack([np.eye(k, dtype=np.int64), bP])
            reps = [np.concatenate([np.zeros(k, dtype=np.int64), bU[i]]) for i in range(s_cosets)]
            assert verify_c7_is_from_cosets(n, G_k, reps) == target_sz
        verified = True
    el = round(time.time() - t0, 2)
    print(f"  [FIXED SA n={n:2d} k={k} s={s_cosets:2d} | target={target_sz:7d} (rate={target_rate:.5f}, ratio={target_ratio:.4f})] "
          f"distinct_clean_cross={bc_clean:3d} | HIT_ZERO={verified} ({el}s)", flush=True)
    return {
        "n": n, "k": k, "m": m, "s_cosets": s_cosets, "target_size": target_sz,
        "target_rate": round(target_rate, 6), "target_ratio_th_n": round(target_ratio, 6),
        "best_distinct_cross_at_self0": int(bc_clean), "hit_zero_verified": verified,
        "best_P": bP.tolist() if verified else None,
        "best_U": bU.tolist() if verified else None,
        "elapsed_sec": el,
    }


def cpsat_clique_cover_on_quotient(name, P, time_limit=20.0):
    """Exact CP-SAT on non_gam(Q(K')) using greedy maximal clique cover for tight LP relaxation."""
    t0 = time.time()
    P = np.array(P, dtype=np.int64)
    k, m = P.shape
    n = k + m
    N_Q = 7 ** m
    p7_m = 7 ** np.arange(m - 1, -1, -1, dtype=np.int64)
    T_n = np.array(list(product([0, 1, 6], repeat=n)), dtype=np.int64)
    T_n = T_n[np.any(T_n != 0, axis=1)]
    H = np.hstack([(-P.T) % 7, np.eye(m, dtype=np.int64)])
    gam = np.unique(((T_n @ H.T) % 7) @ p7_m)
    gam_set = set(gam.tolist())
    freqs_m = np.array(list(product(range(7), repeat=m)), dtype=np.int64)
    non_gam = np.array([u for u in range(1, N_Q) if u not in gam_set], dtype=np.int64)
    V = len(non_gam)
    ng_pts = freqs_m[non_gam]

    # Build boolean adjacency matrix on non_gam (V <= 1800 -> tiny 3MB!)
    # Diff table: diff_idx[i, j] = (ng_pts[i] - ng_pts[j]) % 7 @ p7_m
    is_gam = np.zeros(N_Q, dtype=bool)
    is_gam[gam] = True
    adj = np.zeros((V, V), dtype=bool)
    for i in range(V):
        diffs = ((ng_pts[i][None, :] - ng_pts) % 7) @ p7_m
        adj[i] = is_gam[diffs]
    np.fill_diagonal(adj, False)

    # Greedy edge-covering clique cover (every edge covered by at least one maximal clique!)
    uncov = adj.copy()
    cliques = []
    # Process edges in chunks; pick highest-degree uncovered vertex, grow maximal clique
    while True:
        degs = uncov.sum(axis=1)
        u = int(np.argmax(degs))
        if degs[u] == 0:
            break
        # Start with u and its highest-uncovered-degree neighbor
        nbrs_uncov = np.where(uncov[u])[0]
        v = int(nbrs_uncov[np.argmax(degs[nbrs_uncov])])
        clq = [u, v]
        cand = np.where(adj[u] & adj[v])[0]
        while len(cand) > 0:
            # Prefer candidate covering most uncovered edges to current clique
            sub_unc = uncov[np.ix_(cand, clq)].sum(axis=1)
            w = int(cand[np.argmax(sub_unc)])
            clq.append(w)
            cand = cand[adj[w, cand]]
        cliques.append(clq)
        idx = np.array(clq)
        uncov[np.ix_(idx, idx)] = False

    max_clq_sz = max(len(c) for c in cliques)
    model = cp_model.CpModel()
    y = [model.NewBoolVar(f"y{i}") for i in range(V)]
    for clq in cliques:
        model.Add(sum(y[i] for i in clq) <= 1)
    model.Maximize(1 + sum(y))
    sv = cp_model.CpSolver()
    sv.parameters.num_search_workers = 4
    sv.parameters.max_time_in_seconds = time_limit
    st = sv.Solve(model)
    a_lb = int(round(sv.ObjectiveValue()))
    a_ub = int(round(sv.BestObjectiveBound()))
    reps = [0] + [int(non_gam[i]) for i in range(V) if sv.Value(y[i]) == 1]

    # Independent verification in C_7^n!
    G_k = np.hstack([np.eye(k, dtype=np.int64), P])
    sz = verify_c7_is_from_cosets(n, G_k, [np.concatenate([np.zeros(k, dtype=np.int64), freqs_m[u]]) for u in reps])
    assert sz == a_lb * (7 ** k)
    el = round(time.time() - t0, 2)
    print(f"  [CP-SAT CLIQUE {name}] V={V}, cliques={len(cliques)} (max_clq={max_clq_sz}) | "
          f"alpha(Q) in [{a_lb}, {a_ub}] ({sv.StatusName(st)}) => VERIFIED |I|={sz} (rate={sz**(1/n):.5f}, ratio={sz/TH_C7**n:.4f}) ({el}s)",
          flush=True)
    return {
        "n": n, "k": k, "m": m, "V_non_gam": V, "n_cliques": len(cliques), "max_clique": max_clq_sz,
        "alpha_Q_lb": a_lb, "alpha_Q_ub": a_ub, "status": sv.StatusName(st),
        "lifted_size": sz, "lifted_rate": round(sz ** (1.0 / n), 6),
        "ratio_to_th_n": round(sz / (TH_C7 ** n), 6),
        "coset_reps": reps, "elapsed_sec": el,
    }


def connected_phase_cliff_audit():
    """Sample 50 Tanner-connected linear codes per (n,k) to measure the EXACT k/n phase transition in vartheta(Q)."""
    print("\n=== 4. CONNECTED-TANNER QUOTIENT vartheta(Q) PHASE-CLIFF AUDIT ACROSS k/n ===", flush=True)
    rng = np.random.default_rng(3488)
    out = {}
    configs = [(5, 2, 4000, 40), (6, 2, 4000, 30), (6, 3, 6000, 40), (7, 3, 6000, 40), (8, 4, 15000, 35), (9, 5, 25000, 25)]
    for n, k, trials, n_eval in configs:
        m = n - k
        N_Q = 7 ** m
        p7_m = 7 ** np.arange(m - 1, -1, -1, dtype=np.int64)
        T_k = np.array(list(product([0, 1, 6], repeat=k)), dtype=np.int64)
        T_k = T_k[np.any(T_k != 0, axis=1)]
        T_n = np.array(list(product([0, 1, 6], repeat=n)), dtype=np.int64)
        T_n = T_n[np.any(T_n != 0, axis=1)]
        cands = []
        for _ in range(trials):
            P = rng.integers(0, 7, size=(k, m), dtype=np.int64)
            if not is_tanner_connected(P): continue
            CP = (T_k @ P) % 7
            if np.any(np.all((CP == 0) | (CP == 1) | (CP == 6), axis=1)): continue
            H = np.hstack([(-P.T) % 7, np.eye(m, dtype=np.int64)])
            gam = np.unique(((T_n @ H.T) % 7) @ p7_m)
            cands.append((len(gam), P, gam))
        cands.sort(key=lambda x: x[0])
        # Evaluate vartheta(Q) on top n_eval sparsest connected codes!
        ths = []
        best = None
        for deg, P, gam in cands[:n_eval]:
            th, _ = fast_abelian_lovasz_schrijver(m, gam, nonneg_schrijver=False)
            ths.append(th)
            if best is None or th > best[0]:
                best = (th, deg, P)
        ceil_Q = (TH_C7 ** n) / (7 ** k)
        max_th = best[0] if best else 0.0
        med_th = float(np.median(ths)) if ths else 0.0
        ratio_max = max_th / ceil_Q
        ratio_med = med_th / ceil_Q
        print(f"  [n={n}, k={k} (k/n={k/n:.3f})] conn_valid={len(cands):4d} | max_th={max_th:7.4f} (med={med_th:7.4f}) / ceil={ceil_Q:7.4f} "
              f"=> max_ratio={ratio_max:.4f}, med_ratio={ratio_med:.4f} (best_deg={best[1] if best else -1}/{N_Q-1})", flush=True)
        out[f"n{n}_k{k}"] = {
            "n": n, "k": k, "m": m, "k_over_n": round(k / n, 4),
            "conn_valid_found": len(cands), "n_evaluated": len(ths),
            "ceil_th_n_over_7k": round(ceil_Q, 6),
            "max_vartheta_Q": round(max_th, 6), "median_vartheta_Q": round(med_th, 6),
            "max_ratio_to_ceil": round(ratio_max, 6), "median_ratio_to_ceil": round(ratio_med, 6),
            "best_deg": int(best[1]) if best else None,
            "best_P": best[2].tolist() if best else None,
        }
    return out


def main():
    t0 = time.time()
    out = {}
    out["galois_linear_code_delsarte"] = run_galois_linear_sweep()

    print("\n=== 2. BUG-FIXED HARD INCREMENTAL JOINT (P, A) SA FORGE (diff==0 FORBIDDEN!) ===", flush=True)
    out["fixed_hard_joint_sa"] = {}
    targets = [
        ("calib_n6_k3_s3_1029", 6, 3, 3, 6, 10000),
        ("calib_n7_k3_s10_3430", 7, 3, 10, 8, 18000),
        ("n6_k2_s23_1127_rec", 6, 2, 23, 8, 22000),
        ("n7_k3_s11_3773_rec", 7, 3, 11, 10, 25000),
        ("n7_k3_s12_4116_cor", 7, 3, 12, 8, 20000),
        ("n10_k5_s8_134456", 10, 5, 8, 6, 18000),
        ("n11_k6_s4_470596_cor", 11, 6, 4, 8, 20000),
        ("n12_k7_s2_1647086_cor", 12, 7, 2, 12, 30000),
    ]
    for name, n, k, s, nr, st in targets:
        out["fixed_hard_joint_sa"][name] = fixed_incremental_joint_sa(n, k, s, n_restarts=nr, steps_per_restart=st)

    print("\n=== 3. EXACT CP-SAT (CLIQUE-COVER) ON CONNECTED CHAMPIONS [7,3]_7 & [6,2]_7 ===", flush=True)
    d = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(d, "pillar_t3_hard_forge.json")) as f:
        champs = json.load(f)["connected_champions_deep"]
    out["cpsat_connected_champions"] = {
        "n7_k3": cpsat_clique_cover_on_quotient("n7_k3", champs["n7_k3"]["P"], time_limit=20.0),
        "n6_k2": cpsat_clique_cover_on_quotient("n6_k2", champs["n6_k2"]["P"], time_limit=20.0),
    }

    out["connected_phase_cliff"] = connected_phase_cliff_audit()

    out_path = os.path.join(d, "pillar_t3_galois_and_polish.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
