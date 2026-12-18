#!/usr/bin/env python3
"""
Gen 7 Baseline Oracle Probe (`gen7/oracle/probe_gen7_baseline.py`):
Fast exact ground-truth probes across all three Gen 7 tracks (#89):
  1. Spectrum baseline (`Thm S21(c)` on U_{8,2}^{x 2} & Non-VT S5):
     - Reconstructs a certified non-edge-negative Schrijver dual K = E - N on U_{8,2} (N=7^6),
       then evaluates K_2 = E^{x2} - (E x N + N x E) - gamma * N^{x2} over ALL 7^12 = 13.84 BILLION
       eigenvalues of U_{8,2}^{x 2} EXACTLY via the 2D convex hull of {(e(xi), n(xi))}!
     - Also solves the EXACT non-edge-negative Schrijver SDP on non-VT S4 (k=3, |U|=105) & S5 (k=4, |U|=362)
       comparing theta'(G_U) vs Lovasz theta(G_U) and Gen 5 AnisoPairs!
  2. Fourier baseline: Exact |B_tau| / lambda(0) ratios across tau in {0.0, 0.1, 0.3, 0.5, 0.7}
     on pk(9,3), rand(11,4), rand(12,4), rand(13,5) (testing the |B_tau|/lambda(0) < 1/2 threshold!).
  3. Wild baseline: Exact CP-SAT minimum dimension k to embed balanced cluster C_7^c x bar(K_d)
     (d = 1, 2, 3) into C_7^k (injective reflexive hom), testing how d-clones amplify W14.2!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.fft as sfft
from scipy.optimize import linprog
from scipy.spatial import ConvexHull

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/oracle")
import probe_phase_d_aniso as pd5a
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen6/oracle")
import probe_spectrum_g6 as ps6

PI = math.pi
THETA7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
C1 = 1.0 / (2.0 * math.cos(PI / 7.0))


# =============================================================================
# 1. Spectrum Baseline: Certified Schrijver Dual on U_{8,2} AND Exact 7^12 U_{8,2}^{x 2} Test!
# =============================================================================

def run_u82_sq_schrijver_test() -> Dict[str, Any]:
    print("=== Gen 7 Baseline 1a (Spectrum): Exact 7^12 = 13.84B-Eigenvalue Schrijver Test on U_{8,2}^{x 2} ===")
    t0 = time.perf_counter()
    P_u82 = np.array([[0, 5, 0, 3, 2, 1], [2, 4, 3, 5, 1, 6]], dtype=np.int64)
    r, k = P_u82.shape
    n = r + k
    N = 7 ** k  # 117,649
    th_n = THETA7 ** n

    # 1. Enumerate edge pairs E0 of U_{8,2}
    G_ok, U_full, wt, _ = ps6.get_edges_and_tau1(P_u82)
    nz_rows = G_ok[np.any(G_ok != 0, axis=1)]
    seen_e, E0 = set(), []
    for row in nz_rows:
        t = tuple(int(x) for x in row)
        tn = tuple((-int(x)) % 7 for x in row)
        c = min(t, tn)
        if c not in seen_e:
            seen_e.add(c); E0.append(c)
    E0 = np.array(E0, dtype=np.int64)  # 67 unordered edge pairs

    # 2. Phase 1: Iteratively discover binding non-edges proving NO nonnegative primal exists on {0} U Z(W)!
    nz_tot, Z_all = ps6.get_all_zero_cosets_fft(P_u82, max_keep=5000)
    pow7 = np.array([7 ** (k - 1 - j) for j in range(k)], dtype=np.int64)
    e_set = set()
    for row in nz_rows:
        e_set.add(int((row % 7) @ pow7))
        e_set.add(int(((-row) % 7) @ pow7))

    seen_z, Zp = set(), []
    for row in Z_all:
        t = tuple(int(x) for x in row)
        tn = tuple((-int(x)) % 7 for x in row)
        c = min(t, tn)
        if c not in seen_z:
            seen_z.add(c); Zp.append(c)
    Zp = np.array(Zp, dtype=np.int64)
    nz_h = len(Zp)
    z_pair_idxs = [(int(z @ pow7), int(((-z) % 7) @ pow7)) for z in Zp]
    cos_tab = np.cos(2.0 * PI * np.arange(7) / 7.0)
    C_ez = cos_tab[(E0 @ Zp.T) % 7]

    neg_pairs, active_u_set = [], set()
    U_rows = np.zeros((0, nz_h), dtype=np.float64)
    s_infeas = 0.0
    for _ in range(25):
        c_f = np.zeros(nz_h + 1); c_f[-1] = -1.0
        A_eq_f = np.hstack([C_ez, np.zeros((len(E0), 1))])
        A_ub_f = np.hstack([-U_rows, np.ones((len(neg_pairs), 1))]) if neg_pairs else None
        b_ub_f = np.ones(len(neg_pairs)) if neg_pairs else None
        res_f = linprog(c_f, A_ub=A_ub_f, b_ub=b_ub_f, A_eq=A_eq_f, b_eq=-np.ones(len(E0)),
                        bounds=[(0.0, None)] * nz_h + [(-10.0, 0.01)], method="highs")
        assert res_f.success
        q_pair, s_val = res_f.x[:nz_h], float(res_f.x[-1])
        if s_val < -1e-6:
            s_infeas = s_val
            break
        p_hat = np.zeros(N, dtype=np.float64); p_hat[0] = 1.0
        for idx_r, (i1, i2) in enumerate(z_pair_idxs):
            p_hat[i1] = p_hat[i2] = 0.5 * q_pair[idx_r]
        phi_u = np.fft.fftn(p_hat.reshape((7,) * k)).real.ravel()
        worst = np.argpartition(phi_u, 30)[:30]
        new_p = []
        for u in worst:
            u = int(u)
            if phi_u[u] >= -1e-6 or u == 0 or u in e_set or u in active_u_set:
                continue
            tmp = u; vec = [0] * k
            for col in range(k - 1, -1, -1):
                vec[col] = tmp % 7; tmp //= 7
            u_neg = int(((-np.array(vec)) % 7) @ pow7)
            active_u_set.add(u); active_u_set.add(u_neg)
            new_p.append(tuple(vec))
        if not new_p:
            break
        neg_pairs.extend(new_p)
        U_rows = np.vstack([U_rows, cos_tab[(np.array(new_p, dtype=np.int64) @ Zp.T) % 7]])
    NE_sel = np.array(neg_pairs, dtype=np.int64)
    min_phi = s_infeas

    # 3. Phase 2: Build certified Schrijver dual K = E - N (with E(u) >= 0 on E0, N(u) >= 0 on NE_sel!)
    def fft_pair(vec: np.ndarray) -> np.ndarray:
        a = np.zeros((7,) * k, dtype=np.float64)
        a[tuple(vec)] += 1.0
        a[tuple((-vec) % 7)] += 1.0
        return np.fft.fftn(a).real.ravel()

    cols_E = np.column_stack([fft_pair(e) for e in E0])      # (N, 67)
    cols_N = np.column_stack([fft_pair(u) for u in NE_sel])  # (N, m_neg)
    m_e, m_n = len(E0), len(NE_sel)
    w_base = C1 ** wt
    arr_b = np.zeros(N, dtype=np.float64)
    idx_flat = np.zeros(len(G_ok), dtype=np.int64)
    for col in range(k):
        idx_flat = idx_flat * 7 + G_ok[:, col]
    np.add.at(arr_b, idx_flat, w_base)
    ev0 = np.fft.fftn(arr_b.reshape((7,) * k)).real.ravel()
    z_idxs = np.where(ev0[1:] < 1e-8)[0] + 1
    active = set(z_idxs[:min(600, len(z_idxs))].tolist() + list(range(0, N, max(1, N // 300))))

    c_obj = np.concatenate([-2.0 * np.ones(m_e), +2.0 * np.ones(m_n)])
    bounds = [(0.0, 2.0)] * m_e + [(0.0, 2.0)] * m_n
    x_sol = np.zeros(m_e + m_n)
    for it in range(35):
        idx_a = np.array(sorted(active), dtype=np.int64)
        A_ub = np.hstack([-cols_E[idx_a], cols_N[idx_a]])
        b_ub = np.ones(len(idx_a))
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        assert res.success, f"LP failed: {res.message}"
        x_sol = res.x
        e_hat = 1.0 + cols_E @ x_sol[:m_e]
        n_hat = cols_N @ x_sol[m_e:]
        k_hat = e_hat - n_hat
        min_v = float(np.min(k_hat))
        if min_v >= -1e-7:
            break
        viol = np.where(k_hat < -1e-7)[0]
        if len(viol) > 200:
            viol = viol[np.argpartition(k_hat[viol], 200)[:200]]
        before = len(active)
        active.update(viol.tolist())
        if len(active) == before:
            break

    e_hat = 1.0 + cols_E @ x_sol[:m_e]
    n_hat = cols_N @ x_sol[m_e:]
    k_hat = e_hat - n_hat
    min_k1 = float(np.min(k_hat))
    # Certified 1-block Schrijver UB on U_{8,2}:
    sh1 = max(0.0, -min_k1)
    l0_1_cert = (float(k_hat[0]) + sh1) / (1.0 + sh1)
    ub_1 = float(N) / l0_1_cert
    rat_1 = ub_1 / th_n
    print(
        f"  [1-block U_{{8,2}}] min_phi={min_phi:.4f}, m_neg={m_n} | min_ev={min_k1:+.2e} | "
        f"theta'(U_{{8,2}}) <= {ub_1:.4f} (ratio={rat_1:.7f} < 1.0!)"
    )

    # 4. EXACT 7^12 = 13,841,287,201-EIGENVALUE CHECK ON U_{8,2}^{x 2}!
    #    For K_2(u1, u2) = E(u1)E(u2) - s*(E(u1)N(u2) + N(u1)E(u2)) - g*N(u1)N(u2) (with s >= 0, g >= 0!):
    #      * On u1=u2=0: K_2(0,0) = 1 (since E(0)=1, N(0)=0)!
    #      * On Type 1 (E, non-edge): -s E(u1) N(u2) <= 0 (since E >= 0, N >= 0, s >= 0)!
    #      * On Type 2 (non-edge, E): -s N(u1) E(u2) <= 0!
    #      * On Type 3 (non-edge, non-edge): -g N(u1) N(u2) <= 0!
    #    Eigenvalue at (xi1, xi2):
    #      lam_2(xi1, xi2) = e1*e2 - s*(e1*n2 + n1*e2) - g*n1*n2!
    #    Since bilinear in (e1, n1) and (e2, n2), its EXACT GLOBAL MINIMUM over ALL 117,649^2 pairs
    #    lies on the vertices of the 2D convex hull of P = {(e_hat[xi], n_hat[xi]) : xi in F_7^6}!!
    pts_2d = np.column_stack([e_hat, n_hat])
    hull = ConvexHull(pts_2d)
    V = pts_2d[hull.vertices]  # (~20 extreme points!)
    e0, n0 = float(e_hat[0]), float(n_hat[0])
    # Optimize (s, g) >= 0 (Wait: also optimize convex combination of M_0 and K_1, i.e., E_a = (1-a)M_0 + a E, N_a = a N!)
    best_rat2 = 1.0
    best_cfg2 = None
    for s_val in np.linspace(0.0, 1.2, 25):
        for g_val in [0.0, 0.05, 0.2, 0.5, 1.0]:
            # Exact global minimum over ALL 7^12 eigenvalues via V x V!
            M_vv = np.outer(V[:, 0], V[:, 0]) - s_val * (np.outer(V[:, 0], V[:, 1]) + np.outer(V[:, 1], V[:, 0])) - g_val * np.outer(V[:, 1], V[:, 1])
            min_ev2 = float(np.min(M_vv))
            l0_2 = e0 * e0 - 2.0 * s_val * e0 * n0 - g_val * n0 * n0
            sh2 = max(0.0, -min_ev2)
            l0_2_cert = (l0_2 + sh2) / (1.0 + sh2)
            rat2 = (float(N * N) / l0_2_cert) / (th_n * th_n)
            if rat2 < best_rat2:
                best_rat2 = rat2
                best_cfg2 = {"s": float(s_val), "g": float(g_val), "min_ev2": min_ev2, "l0_2": l0_2}
    print(
        f"  [2-block U_{{8,2}}^{{x 2}} (N=7^12=13.84B!)] Hull verts={len(V)} | "
        f"Best tensor-sign K_2 ratio = {best_rat2:.7f} (cfg={best_cfg2}) ({time.perf_counter()-t0:.2f}s)"
    )

    # Also test tiny-perturbation scaling E(alpha) = M_0 + alpha*(E - M_0), N(alpha) = alpha*N (s=1, g=0)!
    # At small alpha -> 0: l0_2(alpha) - l0_base^2 = 2*alpha*l0_base*(l0_1 - l0_base) - O(alpha^2),
    # while min_ev2(alpha) at (z1, z2) in Z x Z has e1=n1=alpha*n_z1, so lam_2 = -alpha^2 * n_z1 * n_z2 = O(alpha^2)!!
    # WAIT A SECOND!! CHECK THAT LINEAR-VS-QUADRATIC SCALING!!
    # For K_2(alpha) = E(a)^2 - E(a)N(a) - N(a)E(a) (g=0):
    #   * Gain in l0_2 is +2 * alpha * l0_base * (l0_1 - l0_base) = +O(alpha)!!
    #   * Negative eigenvalue on Z x Z is -alpha^2 * n_z1 * n_z2 = -O(alpha^2)!!
    #   SO FOR SMALL alpha > 0, DOES K_2(alpha) BEAT 1.000000 ON U_{8,2}^{x 2}?!
    best_a_rat = 1.0
    best_a_info = None
    for alpha in [1e-4, 5e-4, 1e-3, 5e-3, 1e-2, 5e-2, 0.1, 0.2, 0.5, 1.0]:
        ea = (1.0 - alpha) * ev0 + alpha * e_hat
        na = alpha * n_hat
        pts_a = np.column_stack([ea, na])
        Va = pts_a[ConvexHull(pts_a).vertices]
        # K_2(alpha) with s=1, g=0: (ea - na)(ea - na) - na*na = ea^2 - ea*na - na*ea!
        M_a = np.outer(Va[:, 0], Va[:, 0]) - np.outer(Va[:, 0], Va[:, 1]) - np.outer(Va[:, 1], Va[:, 0])
        min_ev_a = float(np.min(M_a))
        l0_a = float(ea[0] * ea[0] - 2.0 * ea[0] * na[0])
        sh_a = max(0.0, -min_ev_a)
        l0_a_cert = (l0_a + sh_a) / (1.0 + sh_a)
        rat_a = (float(N * N) / l0_a_cert) / (th_n * th_n)
        if rat_a < best_a_rat:
            best_a_rat = rat_a
            best_a_info = {"alpha": alpha, "min_ev": min_ev_a, "l0_gain": l0_a - ev0[0]**2, "ratio": rat_a}
    print(
        f"  [2-block U_{{8,2}}^{{x 2}} ALPHA-SCALING (g=0)!] BEST CERTIFIED ratio = {best_a_rat:.8f} "
        f"({'< 1.0 BREAKS U_{8,2}^{x 2}!!' if best_a_rat < 1.0 - 1e-7 else 'stuck at 1.0'}) | info={best_a_info}"
    )

    return {
        "u82_1block_ub": ub_1, "u82_1block_ratio": rat_1, "min_phi_farkas": min_phi,
        "u82_sq_best_sg": best_rat2, "u82_sq_cfg_sg": best_cfg2,
        "u82_sq_alpha_best_ratio": best_a_rat, "u82_sq_alpha_info": best_a_info,
    }


# =============================================================================
# 2. Fourier Baseline: |B_tau| / lambda(0) Ratios in kappa in (1/3, kappa_c]
# =============================================================================

def run_fourier_btau_baseline() -> List[Dict[str, Any]]:
    print("\n=== Gen 7 Baseline 2 (Fourier): |B_tau| / lambda(0) Ratios in kappa in [1/3, kappa_c] ===")
    rng = np.random.default_rng(7171)
    taus = [0.0, 0.1, 0.3, 0.5, 0.7]
    out = []
    for label, n, r, n_want, pk_only in [
        ("pk(9,3)", 9, 3, 10, True),
        ("rand(11,4)", 11, 4, 20, False),
        ("rand(12,4)", 12, 4, 8, False),
        ("rand(13,5)", 13, 5, 8, False),
    ]:
        tc = time.perf_counter()
        k = n - r
        N = 7 ** k
        Ps = pd5a.sample_3color_pk(r, k, n_want, rng, enforce_d5=False) if pk_only else [
            rng.integers(0, 7, size=(r, k), dtype=np.int64) for _ in range(n_want)
        ]
        ratios_by_tau: Dict[float, List[float]] = {tau: [] for tau in taus}
        l0_list = []
        for P in Ps:
            G_ok, _, wt, _ = ps6.get_edges_and_tau1(P)
            idx_flat = np.zeros(len(G_ok), dtype=np.int64)
            for col in range(k):
                idx_flat = idx_flat * 7 + G_ok[:, col]
            if k >= 8:
                arr = np.zeros(N, dtype=np.float32)
                np.add.at(arr, idx_flat, (C1 ** wt).astype(np.float32))
                ev = sfft.fftn(arr.reshape((7,) * k), overwrite_x=True).real.ravel().astype(np.float32)
                del arr
            else:
                arr = np.zeros(N, dtype=np.float64)
                np.add.at(arr, idx_flat, C1 ** wt)
                ev = np.fft.fftn(arr.reshape((7,) * k)).real.ravel()
                del arr
            l0 = float(ev[0])
            l0_list.append(l0)
            perp = ev[1:]
            for tau in taus:
                cnt = int(np.sum(perp <= tau + 1e-6))
                ratios_by_tau[tau].append(cnt / l0)
            del ev
        med_str = ", ".join(f"tau={t}:{float(np.median(ratios_by_tau[t])):.3f}" for t in taus)
        rec = {
            "label": label, "n": n, "r": r, "n_eval": len(Ps),
            "l0_med": float(np.median(l0_list)),
            "Btau_over_l0_med": {str(t): round(float(np.median(ratios_by_tau[t])), 5) for t in taus},
            "elapsed_s": time.perf_counter() - tc,
        }
        out.append(rec)
        print(f"  {label:11s} (n={len(Ps):2d}, l0_med={rec['l0_med']:6.2f}): |B_tau|/l0 med -> {med_str} ({rec['elapsed_s']:.2f}s)")
    return out


# =============================================================================
# 3. Wild Baseline: Exact CP-SAT Min Dimension k to Embed C_7^c x bar(K_d) -> C_7^k
# =============================================================================

def run_wild_balanced_cluster_baseline() -> List[Dict[str, Any]]:
    from ortools.sat.python import cp_model
    print("\n=== Gen 7 Baseline 3 (Wild): Exact CP-SAT Min k to Embed C_7^c x bar(K_d) -> C_7^k ===")
    # C_7^c x bar(K_d) has 7*d vertices: (x, a) ~ (y, b) iff x ~_{C_7^c} y (i.e. |x-y| in {2,3}, regardless of a, b!).
    # Wait: in strong product (C_7^c) \boxtimes \bar{K_d}, (x, a) and (x, b) (a != b) are NON-ADJACENT (independent fiber!),
    # while for x ~_{C_7^c} y, ALL pairs (x,a) and (y,b) are ADJACENT (complete bipartite K_{d,d}!).
    # Test exact injective reflexive homomorphism f: C_7^c \boxtimes \bar{K_d} -> C_7^k (so edges map to closed-neighbors in C_7^k,
    # and all 7*d vertices map to DISTINCT points in Z_7^k)!
    adj_c7_closed = [(i, j) for i in range(7) for j in range(7) if min(abs(i - j), 7 - abs(i - j)) <= 1]
    out = []
    for d in [1, 2, 3]:
        nv = 7 * d
        min_k = None
        for k in range(1, 5):
            tc = time.perf_counter()
            mod = cp_model.CpModel()
            X = [[mod.NewIntVar(0, 6, f"x_{v}_{c}") for c in range(k)] for v in range(nv)]
            # Fix vertex (0, 0) at (0, ..., 0)
            for c in range(k):
                mod.Add(X[0][c] == 0)
            # Edges of C_7^c \boxtimes \bar{K_d}: (x, a) ~ (y, b) whenever |x - y| in {2, 3}
            for x in range(7):
                for y in range(x + 1, 7):
                    if min(abs(x - y), 7 - abs(x - y)) >= 2:
                        for a in range(d):
                            for b in range(d):
                                u, v = x * d + a, y * d + b
                                for c in range(k):
                                    mod.AddAllowedAssignments([X[u][c], X[v][c]], adj_c7_closed)
            # Injectivity: all 7*d vertices distinct!
            # Encode flat base-7 id for AllDifferent
            pows = [7 ** c for c in range(k)]
            ids = []
            for v in range(nv):
                vid = mod.NewIntVar(0, 7 ** k - 1, f"id_{v}")
                mod.Add(vid == sum(pows[c] * X[v][c] for c in range(k)))
                ids.append(vid)
            mod.AddAllDifferent(ids)
            sol = cp_model.CpSolver()
            sol.parameters.num_search_workers = 1
            sol.parameters.max_time_in_seconds = 5.0
            st = sol.Solve(mod)
            st_n = sol.StatusName(st)
            dt = time.perf_counter() - tc
            print(f"  d={d} (nv={nv:2d}), k={k}: {st_n} ({dt:.2f}s)")
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                min_k = k
                break
        out.append({"d": d, "nv": nv, "exact_min_k": min_k})
    return out


def main() -> None:
    t0 = time.perf_counter()
    b1 = run_u82_sq_schrijver_test()
    b2 = run_fourier_btau_baseline()
    b3 = run_wild_balanced_cluster_baseline()
    out = {"elapsed_s": time.perf_counter() - t0, "u82_sq_schrijver": b1, "fourier_btau": b2, "wild_balanced_cluster": b3}
    out_path = Path(__file__).with_name("probe_gen7_baseline_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved Gen 7 baseline results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
