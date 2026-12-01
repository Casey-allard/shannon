#!/usr/bin/env python3
"""
probe_phase_d_spectrum_wild.py — Gen 1 Phase D Probes for `@theorist-spectrum` & `@theorist-wild`
Runs all five requested Phase D verification & litmus tests:
  1. D-T8: Exact Theorem 8 diagonalization of Phase B feasible BCW witnesses
           (`C5[K2] BCW3(3,1,1) le` & `C7[K2] BCW3(4,2,1) le`) via intersection bases A_a cap A_{a+1}.
  2. D-T6 & W3.1: Exact Family 379 Crofton / mean-width ratio checks on regular heptagon,
                  centered Steiner star, regular simplices Delta_{s-1}, and random weighted wire graphs.
  3. D-PR & W-D1: Mixed 2+2 partition-rank analytic-gradient L-BFGS-B on:
                  - C7[K2_bar] (n=14, Theta>=6.518, minrk=7): P4 & K_{1,3} at pr=5,6 vs pr=7
                  - C5^2 (n=25, Theta=5, minrk=8 — true Escape A litmus test!): P4 at pr=6,7 vs pr=8!
  4. W-D2: Exact Galois-2 & Galois-3 conservation laws, parity cancellation ratios sum_+,
           and L2 kernel energies (1/d) ln E[(g^(2,3))^2] across S1..S5, S5_lin, S10 vs ghosts p*_4, p*_5.

Compute hygiene: single-threaded, memory-capped (<= 2GB), <= 90s.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
import scipy.integrate as sint
import scipy.optimize as sopt
import scipy.special as sspec

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lab_harness as lh
import probe_spectrum_bcw as p_bcw
import probe_wild_lateral as p_wild


# =============================================================================
# 1. Probe D-T8: Theorem 8 Diagonalization of Feasible BCW Witnesses
# =============================================================================

def run_probe_dt8() -> Dict[str, Any]:
    print("=== Probe D-T8: Theorem 8 Diagonalization of Phase B Feasible BCW Witnesses ===")
    out = {}
    P3 = [(0, 1), (0, 2)]

    for label, n_cyc, specs in [
        ("C5[K2] BCW3(3,1,1) le", 5, [(3, 1, 1)] * 3),
        ("C7[K2] BCW3(4,2,1) le", 7, [(4, 2, 1)] * 3),
    ]:
        A = p_bcw.adj_blowup(lh.adj_cycle(n_cyc), 2)
        mask = p_bcw.bcw_support_mask(specs, 2, True)
        prob = p_bcw.TensorFitProblem(A, P3, mask)
        forb = prob.forb_mask
        didx = prob.diag_idx

        def obj(x, dw):
            Us, K = prob.unpack(x)
            X0 = K
            X1 = np.tensordot(X0, Us[0], axes=([0], [1]))
            X2 = np.tensordot(X1, Us[1], axes=([0], [1]))
            T = np.tensordot(X2, Us[2], axes=([0], [1]))
            R = np.zeros_like(T)
            R[forb] = T[forb]
            R[didx] = dw * (T[didx] - 1.0)
            loss = 0.5 * (np.sum(T[forb] ** 2) + dw * np.sum((T[didx] - 1.0) ** 2))
            G = R
            dU2 = np.tensordot(G, X2, axes=([0, 1], [1, 2]))
            G = np.tensordot(Us[2], G, axes=([0], [2]))
            dU1 = np.tensordot(G, X1, axes=([0, 1], [1, 2]))
            G = np.tensordot(Us[1], G, axes=([0], [2]))
            dU0 = np.tensordot(G, X0, axes=([0, 1], [1, 2]))
            G = np.tensordot(Us[0], G, axes=([0], [2]))
            g = np.empty(prob.n_vars)
            for m, (a0, b0) in enumerate(prob.u_offsets):
                g[a0:b0] = (dU0, dU1, dU2)[m].ravel()
            g[prob.k_offset :] = G[prob.core_coords]
            return float(loss), g

        rng = np.random.default_rng(4242)
        best_x = None
        best_err = 1e9
        for st in range(10):
            x0 = rng.normal(0.0, 0.5, prob.n_vars)
            res = sopt.minimize(lambda x: obj(x, 50.0), x0, method="L-BFGS-B", jac=True,
                                options={"maxiter": 4000, "ftol": 1e-16, "gtol": 1e-13, "maxcor": 40})
            res2 = sopt.minimize(lambda x: obj(x, 1.0), res.x, method="L-BFGS-B", jac=True,
                                 options={"maxiter": 3000, "ftol": 1e-16, "gtol": 1e-14, "maxcor": 40})
            _, _, md, mf = prob.forward_and_grad(res2.x)
            err = max(md, mf)
            if err < best_err:
                best_err = err
                best_x = res2.x.copy()
            if best_err < 1e-8:
                break

        Us, K = prob.unpack(best_x)
        # Extract canonical intersection basis B_m (n_cyc x n_cyc) for each mode m:
        # Row a of B_m is unit vector in rowspan(U_m[2a:2a+2]) cap rowspan(U_m[2(a+1):2(a+1)+2])!
        Bs = []
        max_smin = 0.0
        conds = []
        for m in range(3):
            Um = Us[m]  # (2*n_cyc, n_cyc)
            rows_B = []
            for a in range(n_cyc):
                an = (a + 1) % n_cyc
                Va = Um[2 * a : 2 * a + 2, :].T      # (r, 2)
                Vb = Um[2 * an : 2 * an + 2, :].T    # (r, 2)
                # Solve Va @ c1 - Vb @ c2 = 0 via SVD of [Va, -Vb] (r x 4)
                M_int = np.hstack([Va, -Vb])
                _, svals, Vt = np.linalg.svd(M_int, full_matrices=False)
                max_smin = max(max_smin, float(svals[-1]))
                c = Vt[-1, :2]
                v = Va @ c
                v = v / np.linalg.norm(v)
                rows_B.append(v)
            Bm = np.vstack(rows_B)  # (r, r)
            conds.append(float(np.linalg.cond(Bm)))
            Bs.append(Bm)

        # Transform K into canonical intersection basis: T = (U0 x U1 x U2) K
        # Let U_m = U_tilde_m @ B_m => U_tilde_m = U_m @ B_m^{-1} (2 nonzeros per row!),
        # and K_canon = (B_0 x B_1 x B_2) K = einsum('ia,jb,kc,abc->ijk', B0, B1, B2, K)
        K_canon = np.einsum("ia,jb,kc,abc->ijk", Bs[0], Bs[1], Bs[2], K)
        diag_vals = np.abs([K_canon[i, i, i] for i in range(n_cyc)])
        K_off = K_canon.copy()
        for i in range(n_cyc):
            K_off[i, i, i] = 0.0
        max_off = float(np.max(np.abs(K_off)))
        min_diag = float(np.min(diag_vals))
        rel_off = max_off / min_diag
        # Also verify U_tilde sparsity (entries outside {a-1, a} for vertex (a, *))
        max_utilde_leak = 0.0
        for m in range(3):
            Ut = Us[m] @ np.linalg.inv(Bs[m])
            for a in range(n_cyc):
                allowed = {(a - 1) % n_cyc, a}
                for col in range(n_cyc):
                    if col not in allowed:
                        max_utilde_leak = max(max_utilde_leak, float(np.max(np.abs(Ut[2 * a : 2 * a + 2, col]))))

        out[label] = {
            "fit_max_err": best_err,
            "max_intersection_smin": max_smin,
            "basis_conds": conds,
            "min_abs_diag": min_diag,
            "max_abs_offdiag": max_off,
            "rel_offdiag_over_mindiag": rel_off,
            "max_Utilde_off_edge_leak": max_utilde_leak,
        }
        print(
            f"  {label:24s} | fit_err={best_err:.2e} | int_smin={max_smin:.2e} | "
            f"min|diag|={min_diag:.4f}, max|off|={max_off:.2e} (rel={rel_off:.2e}) | Ut_leak={max_utilde_leak:.2e}"
        )
    return out


# =============================================================================
# 2. Probe D-T6 & W3.1: Family 379 Crofton / Mean-Width Verification
# =============================================================================

def exact_simplex_mean_width(s: int) -> float:
    """Exact W(Delta_{s-1}) with unit edge length = sqrt(pi) * E[max_{i=1..s} G_i]."""
    # E[max_{i=1..s} G_i] = int_{-inf}^{inf} x * s * Phi(x)^{s-1} * phi(x) dx
    def integrand(x: float) -> float:
        phi = math.exp(-0.5 * x * x) / math.sqrt(2.0 * math.pi)
        Phi = 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))
        return x * s * (Phi ** (s - 1)) * phi

    val, _ = sint.quad(integrand, -10.0, 10.0, epsabs=1e-13, epsrel=1e-13)
    return math.sqrt(math.pi) * val


def run_probe_dt6_w31() -> Dict[str, Any]:
    print("\n=== Probe D-T6 & W3.1: Family 379 Crofton / Mean-Width Verification ===")
    out: Dict[str, Any] = {"geometries": {}, "crofton_random_checks": []}

    # 1. Regular heptagon (side 1): perimeter = 7, W = 3.5, cycle Tr_7(q) has H_wire = 7 log2(q)
    R_hep = 1.0 / (2.0 * math.sin(math.pi / 7.0))
    W_hep = 3.5
    # Verify W_hep numerically via exact 2D angular integral (1/2) int_0^{2pi} (max-min)/2?
    # Note: W(S) = sqrt(2pi) E[max <G, s>], in 2D = (1/2) * perimeter!
    pts_hep = np.array([[R_hep * math.cos(2 * math.pi * k / 7), R_hep * math.sin(2 * math.pi * k / 7)] for k in range(7)])
    # Analytic 1D integral over theta in [0, 2pi): E[||G||] = sqrt(pi/2), so sqrt(2pi)*sqrt(pi/2) = pi,
    # hence W(S) = pi * (1/(2pi)) int_0^{2pi} max_s <u(th), s> dth = (1/2) int_0^{2pi} max_s <u(th), s> dth!
    thetas = np.linspace(0.0, 2.0 * math.pi, 4096, endpoint=False)
    dirs = np.column_stack([np.cos(thetas), np.sin(thetas)])
    W_hep_num = 0.5 * float(np.mean(np.max(dirs @ pts_hep.T, axis=1))) * 2.0 * math.pi
    assert abs(W_hep_num - W_hep) < 1e-6
    ratio_cycle = 7.0 / W_hep
    ratio_star = (7.0 * R_hep) / W_hep  # = 1 / sin(pi/7)
    out["geometries"]["heptagon_cycle"] = {"W": W_hep, "W_num": W_hep_num, "H_over_W": ratio_cycle}
    out["geometries"]["heptagon_steiner_star"] = {"R": R_hep, "W": W_hep, "H_over_W": ratio_star, "exact_1_over_sin_pi7": 1.0 / math.sin(math.pi / 7.0)}
    print(f"  Heptagon cycle Tr_7(q) : W={W_hep:.6f} (num={W_hep_num:.6f}), H_wire/W = {ratio_cycle:.6f} (exact 2.0)")
    print(f"  Heptagon Steiner star  : R={R_hep:.6f}, H_wire/W = {ratio_star:.6f} (= 1/sin(pi/7) = {1/math.sin(math.pi/7):.6f} > 1)")

    # 2. Regular (s-1)-simplices Delta_{s-1} with complete wire graph K_s(q) (C(s,2) unit wires)
    for s in (3, 4, 5, 7):
        Ws = exact_simplex_mean_width(s)
        n_edges = s * (s - 1) // 2
        ratio_ks = n_edges / Ws
        # Notice: single-vertex cut separates 1 vs s-1, cutting s-1 wires; min cut = s-1 =>
        # Crofton lower bound on H_wire/W >= (s-1) (actually weighted avg of cuts >= s-1)!
        out["geometries"][f"simplex_s{s}"] = {"s": s, "W": Ws, "edges": n_edges, "H_Ks_over_W": ratio_ks}
        print(f"  Simplex Delta_{s-1} (s={s}) : W={Ws:.6f}, K_s edges={n_edges:2d}, H(K_s)/W = {ratio_ks:.6f} (vs deg s-1={s-1})")

    # 3. Cauchy hyperplane-cut integral spot-check (Theorem W3.1) on random weighted wire graphs in R^2, R^3
    rng = np.random.default_rng(379)
    for D, r in [(2, 3), (2, 5), (2, 7), (3, 4), (3, 7)]:
        X = rng.normal(0.0, 1.0, size=(r, D))
        W_mat = rng.uniform(0.1, 2.0, size=(r, r))
        W_mat = 0.5 * (W_mat + W_mat.T)
        np.fill_diagonal(W_mat, 0.0)
        # Exact H_wire = sum_{a<b} W_{ab} ||x_a - x_b||
        H_exact = 0.0
        for a in range(r):
            for b in range(a + 1, r):
                H_exact += W_mat[a, b] * float(np.linalg.norm(X[a] - X[b]))
        # Exact W(S) and Crofton cut-integral via Gaussian directions G ~ N(0, I_D):
        # For each G, sort projections t_1 <= ... <= t_r; gap (t_{k+1} - t_k) cuts S into left k vs right r-k!
        # Cut weight of that hyperplane slice = sum_{a in left, b in right} W_{ab}.
        # Exact identity: sqrt(2pi) E_G[ sum_{k=1}^{r-1} (t_{k+1} - t_k) * cut_weight(k) ] == 2 * H_exact?
        # Check: sum_{k} (t_{k+1} - t_k) 1_{a<=k<b} = |<G, x_a - x_b>|, and E[|<G, v>|] = sqrt(2/pi) ||v||!
        # Wait: W(S) = sqrt(2pi) E[max <G, x>] = (sqrt(2pi)/2) E[max <G,x> - min <G,x>] = sqrt(pi/2) E[t_r - t_1]!
        # And sqrt(pi/2) E[|<G, v>|] = sqrt(pi/2) * sqrt(2/pi) ||v|| = ||v||!!
        # THEREFORE:
        #   H_wire == sqrt(pi/2) E_G[ sum_{k=1}^{r-1} (t_{k+1} - t_k) * cut_weight(k) ]
        #   W(S)   == sqrt(pi/2) E_G[ t_r - t_1 ]!
        # So H_wire / W(S) is literally the EXACT expectation of cut_weight(hyperplane) under the
        # probability measure weighted by (t_{k+1} - t_k)!!
        M_mc = 40000
        Gs = rng.normal(0.0, 1.0, size=(M_mc, D))
        P = Gs @ X.T  # (M_mc, r)
        order = np.argsort(P, axis=1)
        P_sorted = np.take_along_axis(P, order, axis=1)
        gaps = np.diff(P_sorted, axis=1)  # (M_mc, r-1)
        # Compute cut weights fast
        min_cut = float("inf")
        cut_int_acc = 0.0
        for mask_int in range(1, (1 << r) - 1):
            # Track exact min cut across all nontrivial bipartitions
            cw = 0.0
            for a in range(r):
                if (mask_int >> a) & 1:
                    for b in range(r):
                        if not ((mask_int >> b) & 1):
                            cw += W_mat[a, b]
            if cw < min_cut:
                min_cut = cw
        # Evaluate Crofton integral on MC sample
        for a in range(r):
            for b in range(a + 1, r):
                cut_int_acc += W_mat[a, b] * float(np.mean(np.abs(P[:, a] - P[:, b])))
        H_crofton = math.sqrt(math.pi / 2.0) * cut_int_acc
        W_mc = math.sqrt(math.pi / 2.0) * float(np.mean(P_sorted[:, -1] - P_sorted[:, 0]))
        rel_err = abs(H_crofton - H_exact) / H_exact
        ratio = H_exact / W_mc
        assert ratio >= min_cut - 1e-2
        out["crofton_random_checks"].append({
            "D": D, "r": r, "H_exact": H_exact, "H_crofton_mc": H_crofton,
            "rel_err": rel_err, "H_over_W": ratio, "min_cut": min_cut,
        })
        print(f"  Random R^{D} r={r}: H_exact={H_exact:.4f}, H_crofton={H_crofton:.4f} (rel={rel_err:.2e}), H/W={ratio:.4f} >= min_cut={min_cut:.4f}")
    return out


# =============================================================================
# 3. Probe D-PR & W-D1: Mixed 2+2 Partition Rank on C7[K2_bar] AND C5^2!
# =============================================================================

class PartitionRank4Problem:
    """
    Fit a 4-tensor T(u1, u2, u3, u4) to tree edges (P4 or K_{1,3}) using mixed 2+2 partition-rank sum:
      T = sum_{a=1}^{r12} A_a(u1, u2) B_a(u3, u4)
        + sum_{b=1}^{r13} C_b(u1, u3) D_b(u2, u4)
        + sum_{c=1}^{r14} E_c(u1, u4) F_c(u2, u3),
    where each matrix factor is UNRESTRICTED (full rank up to n!).
    Exact analytic gradients via BLAS einsum/matmul.
    """
    def __init__(self, A: np.ndarray, edges: Sequence[Tuple[int, int]], r12: int, r13: int, r14: int):
        self.n = A.shape[0]
        self.r12, self.r13, self.r14 = r12, r13, r14
        self.forb = p_bcw.tree_forb_mask(A, edges, 4)
        self.didx = (np.arange(self.n),) * 4
        n2 = self.n * self.n
        self.n_vars = 2 * n2 * (r12 + r13 + r14)

    def unpack(self, x: np.ndarray):
        n = self.n
        n2 = n * n
        off = 0
        def take(r):
            nonlocal off
            sz = r * n2
            arr = x[off : off + sz].reshape(r, n, n)
            off += sz
            return arr
        A_m = take(self.r12); B_m = take(self.r12)
        C_m = take(self.r13); D_m = take(self.r13)
        E_m = take(self.r14); F_m = take(self.r14)
        return A_m, B_m, C_m, D_m, E_m, F_m

    def eval_obj(self, x: np.ndarray, diag_w: float = 1.0):
        n = self.n
        n2 = n * n
        A_m, B_m, C_m, D_m, E_m, F_m = self.unpack(x)

        T = np.zeros((n, n, n, n), dtype=np.float64)
        if self.r12 > 0:
            # (n2, r12) @ (r12, n2) -> (n, n, n, n)
            T += (A_m.reshape(self.r12, n2).T @ B_m.reshape(self.r12, n2)).reshape(n, n, n, n)
        if self.r13 > 0:
            T13 = (C_m.reshape(self.r13, n2).T @ D_m.reshape(self.r13, n2)).reshape(n, n, n, n)
            T += np.transpose(T13, (0, 2, 1, 3))
        if self.r14 > 0:
            T14 = (E_m.reshape(self.r14, n2).T @ F_m.reshape(self.r14, n2)).reshape(n, n, n, n)
            T += np.transpose(T14, (0, 2, 3, 1))

        R = np.zeros_like(T)
        R[self.forb] = T[self.forb]
        d_res = T[self.didx] - 1.0
        R[self.didx] = diag_w * d_res
        loss = 0.5 * (float(np.sum(T[self.forb] ** 2)) + diag_w * float(np.sum(d_res ** 2)))
        md = float(np.max(np.abs(d_res)))
        mf = float(np.max(np.abs(T[self.forb])))

        grads = []
        if self.r12 > 0:
            R12 = R.reshape(n2, n2)
            dA = (B_m.reshape(self.r12, n2) @ R12.T).ravel()
            dB = (A_m.reshape(self.r12, n2) @ R12).ravel()
            grads.extend([dA, dB])
        if self.r13 > 0:
            R13 = np.transpose(R, (0, 2, 1, 3)).reshape(n2, n2)
            dC = (D_m.reshape(self.r13, n2) @ R13.T).ravel()
            dD = (C_m.reshape(self.r13, n2) @ R13).ravel()
            grads.extend([dC, dD])
        if self.r14 > 0:
            R14 = np.transpose(R, (0, 3, 1, 2)).reshape(n2, n2)
            dE = (F_m.reshape(self.r14, n2) @ R14.T).ravel()
            dF = (E_m.reshape(self.r14, n2) @ R14).ravel()
            grads.extend([dE, dF])

        g = np.concatenate(grads) if grads else np.zeros(0)
        return loss, g, md, mf, float(np.max(np.abs(T)))

    def check_grad(self) -> float:
        rng = np.random.default_rng(11)
        x = rng.normal(0.0, 0.2, self.n_vars)
        _, g0, _, _, _ = self.eval_obj(x, diag_w=10.0)
        eps = 1e-6
        merr = 0.0
        for idx in rng.choice(self.n_vars, size=20, replace=False):
            xp = x.copy(); xm = x.copy()
            xp[idx] += eps; xm[idx] -= eps
            fp = self.eval_obj(xp, diag_w=10.0)[0]
            fm = self.eval_obj(xm, diag_w=10.0)[0]
            fd = (fp - fm) / (2 * eps)
            merr = max(merr, abs(fd - g0[idx]) / max(1.0, abs(g0[idx])))
        return merr


def run_probe_dpr_wd1(suite: Dict[str, lh.BenchGraph]) -> List[Dict[str, Any]]:
    print("\n=== Probe D-PR & W-D1: Mixed 2+2 Partition Rank on C7[K2_bar] & C5^2 ===")
    P4 = [(0, 1), (1, 2), (2, 3)]
    K13 = [(0, 1), (0, 2), (0, 3)]
    A_C7_b2 = p_bcw.adj_blowup(suite["C7"].A, 2)
    A_C5_sq = lh.adj_strong_prod(suite["C5"].A, suite["C5"].A)

    # Grad self-check
    p_chk = PartitionRank4Problem(A_C7_b2, P4, 2, 2, 2)
    gerr = p_chk.check_grad()
    assert gerr < 1e-7, f"PR4 grad check failed: {gerr}"
    print(f"  [OK] PartitionRank4Problem analytic gradient verified (err={gerr:.2e}).")

    jobs = [
        # C7[K2_bar] (n=14, Theta>=6.518, minrk=7)
        ("C7[K2] P4 pr=5 (2,2,1) [NEG]",  A_C7_b2, P4,  2, 2, 1, 6, 1200),
        ("C7[K2] P4 pr=6 (2,2,2) [NEG]",  A_C7_b2, P4,  2, 2, 2, 6, 1500),
        ("C7[K2] K13 pr=6 (3,3,0) [W-D1]",A_C7_b2, K13, 3, 3, 0, 6, 1500),
        ("C7[K2] K13 pr=7 (4,3,0) [POS]", A_C7_b2, K13, 4, 3, 0, 4, 1500),
        ("C7[K2] P4 pr=7 (3,2,2) [POS]",  A_C7_b2, P4,  3, 2, 2, 4, 1500),
        # TRUE ESCAPE A LITMUS TEST: C5^2 (n=25, Theta=5, minrk=8 -> pr=6,7 STRICTLY beats Theorem 9!)
        ("C5^2 P4 pr=6 (2,2,2) [LITMUS]", A_C5_sq, P4,  2, 2, 2, 3, 800),
        ("C5^2 P4 pr=7 (3,2,2) [LITMUS]", A_C5_sq, P4,  3, 2, 2, 4, 1000),
        ("C5^2 P4 pr=8 (4,2,2) [POS]",    A_C5_sq, P4,  4, 2, 2, 3, 1000),
    ]

    results = []
    for label, A_g, edges, r12, r13, r14, starts, maxiter in jobs:
        t0 = time.perf_counter()
        prob = PartitionRank4Problem(A_g, edges, r12, r13, r14)
        rng = np.random.default_rng(505)
        best = (1e9, 1e9, 1e9, 1e9, 0.0)
        for st in range(starts):
            x0 = rng.normal(0.0, 0.15, prob.n_vars)
            res = sopt.minimize(
                lambda x: prob.eval_obj(x, 20.0)[:2],
                x0, method="L-BFGS-B", jac=True,
                options={"maxiter": maxiter, "ftol": 1e-16, "gtol": 1e-11, "maxcor": 30},
            )
            l1, _, md, mf, maxT = prob.eval_obj(res.x, 1.0)
            if max(md, mf) < 1e-2:
                res2 = sopt.minimize(
                    lambda x: prob.eval_obj(x, 1.0)[:2],
                    res.x, method="L-BFGS-B", jac=True,
                    options={"maxiter": 1000, "ftol": 1e-16, "gtol": 1e-13, "maxcor": 30},
                )
                l1, _, md, mf, maxT = prob.eval_obj(res2.x, 1.0)
            if max(md, mf) < best[0]:
                best = (max(md, mf), l1, md, mf, maxT)
            if best[0] < 1e-7:
                break
        dt = time.perf_counter() - t0
        rec = {
            "label": label, "pr": r12 + r13 + r14, "split": [r12, r13, r14],
            "max_err": best[0], "loss": best[1], "max_diag": best[2], "max_forb": best[3],
            "max_abs_T": best[4], "elapsed_s": dt, "feasible_1e6": best[0] < 1e-6,
        }
        results.append(rec)
        print(
            f"  {label:30s} | pr={r12+r13+r14} | max_err={best[0]:.3e} (d={best[2]:.2e}, f={best[3]:.2e}) "
            f"| max|T|={best[4]:6.2f} | {dt:.1f}s"
        )
    return results


# =============================================================================
# 4. Probe W-D2: Exact Galois-2 & Galois-3 Kernel Energy & Parity Cancellation
# =============================================================================

def run_probe_wd2(wits: Dict[str, Any]) -> List[Dict[str, Any]]:
    print("\n=== Probe W-D2: Galois-2 & Galois-3 Conservation, Parity Cancellation & L2 Energy ===")
    c_roots = [
        1.0 / (2.0 * math.cos(math.pi / 7.0)),
        -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0)),
        1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0)),
    ]
    # 1D Fourier eigenvalues lambda^(ell)(k) = 1 + 2 c_ell cos(2pi k / 7) for k=0..6
    lam1d = []
    for c in c_roots:
        v = np.array([1.0 + 2.0 * c * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
        # Zero exact kernel modes cleanly
        v[np.abs(v) < 1e-12] = 0.0
        lam1d.append(v)

    # Also by orbit type (0, 1, 2, 3):
    lam_type = [np.array([v[0], v[1], v[2], v[3]]) for v in lam1d]

    rows = []
    print(f"  {'Source':16s} | {'d':>2s} | {'G2_err':>8s} | {'G2_sum+':>9s} | {'G3_err':>8s} | {'G3_sum+':>10s} | {'L2_g2/d':>8s} | {'L2_g3/d':>8s}")

    # 1. Exact witnesses S1..S5, S5_lin
    for wname in ("S1", "S2", "S3", "S4", "S5", "S5_lin"):
        pts = wits[wname]
        m, d = pts.shape
        f = np.fft.fftn(lh.indicator_tensor_zn(pts, 7))
        q = (np.abs(f) ** 2) / ((7 ** d) * m)

        # Build d-dim weights for ell=2 (idx 1) and ell=3 (idx 2)
        stats = {}
        for idx, tag in [(1, "G2"), (2, "G3")]:
            w = lam1d[idx]
            w_nd = w
            for _ in range(d - 1):
                w_nd = np.multiply.outer(w_nd, w)
            terms = w_nd * q
            lhs = float(np.sum(terms))
            sum_pos = float(np.sum(terms[terms > 0]))
            sum_neg = float(-np.sum(terms[terms < 0]))
            # Parseval: E_y[(g^(ell)(y))^2] = (|S| / 7^d) * sum_omega (w_nd(omega))^2 * q(omega)
            eg2 = (m / (7 ** d)) * float(np.sum((w_nd ** 2) * q))
            stats[tag] = {"err": abs(lhs - 1.0), "sum_pos": sum_pos, "sum_neg": sum_neg, "l2_per_d": math.log(eg2) / d}

        rec = {"name": wname, "d": d, **stats}
        rows.append(rec)
        print(
            f"  {wname:16s} | {d:2d} | {stats['G2']['err']:8.1e} | {stats['G2']['sum_pos']:9.4f} | "
            f"{stats['G3']['err']:8.1e} | {stats['G3']['sum_pos']:10.3f} | {stats['G2']['l2_per_d']:8.5f} | {stats['G3']['l2_per_d']:8.5f}"
        )

    # 2. S10 EXACT via O(7^5) block-product Gram matrices (split by even/odd negative signs!)
    s10: lh.S10BlockWitness = wits["S10_blocks"]
    pairs = s10.active_pairs
    unique_q = sorted(set(int(q) for _, q in pairs))
    q_to_idx = {q: i for i, q in enumerate(unique_q)}
    K = len(unique_q)
    N5 = 7 ** 5
    fL_cache = {}
    for p, _ in pairs:
        p = int(p)
        if p not in fL_cache:
            fL_cache[p] = lh.fft_indicator_zn(s10.sg5_19[p], 7).ravel()
    AL = np.zeros((N5, K), dtype=np.complex128)
    for p, q in pairs:
        AL[:, q_to_idx[int(q)]] += fL_cache[int(p)]
    BR = np.zeros((K, N5), dtype=np.complex128)
    for idx, q in enumerate(unique_q):
        BR[idx, :] = lh.fft_indicator_zn(s10.g5_19[q], 7).ravel()
    denom = float((7 ** 10) * s10.size)

    stats10 = {}
    for idx, tag in [(1, "G2"), (2, "G3")]:
        w = lam1d[idx]
        w5 = w
        for _ in range(4):
            w5 = np.multiply.outer(w5, w)
        w5_f = w5.ravel()
        # Signed sum = sum_{w1,w2} w5(w1) w5(w2) q(w1, w2)
        GL_s = (AL * w5_f[:, None]).T @ AL.conj()
        GR_s = (BR * w5_f[None, :]) @ BR.conj().T
        lhs = float(np.real(np.sum(GL_s * GR_s))) / denom

        # Absolute sum = sum_{w1,w2} |w5(w1)| |w5(w2)| q(w1, w2) => sum_pos = (abs_sum + lhs) / 2!
        aw5 = np.abs(w5_f)
        GL_a = (AL * aw5[:, None]).T @ AL.conj()
        GR_a = (BR * aw5[None, :]) @ BR.conj().T
        abs_sum = float(np.real(np.sum(GL_a * GR_a))) / denom
        sum_pos = 0.5 * (abs_sum + lhs)

        # L2 energy: (|S|/7^10) * sum w5(w1)^2 w5(w2)^2 q(w1, w2)
        w5_sq = w5_f ** 2
        GL_2 = (AL * w5_sq[:, None]).T @ AL.conj()
        GR_2 = (BR * w5_sq[None, :]) @ BR.conj().T
        eg2 = (s10.size / (7 ** 10)) * (float(np.real(np.sum(GL_2 * GR_2))) / denom)
        stats10[tag] = {"err": abs(lhs - 1.0), "sum_pos": sum_pos, "sum_neg": sum_pos - lhs, "l2_per_d": math.log(eg2) / 10.0}

    rows.append({"name": "S10 (exact)", "d": 10, **stats10})
    print(
        f"  {'S10 (exact)':16s} | 10 | {stats10['G2']['err']:8.1e} | {stats10['G2']['sum_pos']:9.4f} | "
        f"{stats10['G3']['err']:8.1e} | {stats10['G3']['sum_pos']:10.2f} | {stats10['G2']['l2_per_d']:8.5f} | {stats10['G3']['l2_per_d']:8.5f}"
    )

    # 3. Bochner+Clique Ghosts p*_4, p*_5
    for d in (4, 5):
        bc = p_wild.solve_bochner_clique_lp(d)
        orbits = bc["orbits"]
        sizes = bc["sizes"]
        q_orb = np.maximum(bc["p_hat"], 0.0) / (7 ** d)
        mass_orb = sizes * q_orb
        stats_g = {}
        for idx, tag in [(1, "G2"), (2, "G3")]:
            lt = lam_type[idx]
            w_orb = np.array([(lt[0]**o[0])*(lt[1]**o[1])*(lt[2]**o[2])*(lt[3]**o[3]) for o in orbits], dtype=np.float64)
            terms = w_orb * mass_orb
            lhs = float(np.sum(terms))
            sum_pos = float(np.sum(terms[terms > 0]))
            eg2 = (bc["val"] / (7 ** d)) * float(np.sum((w_orb ** 2) * mass_orb))
            stats_g[tag] = {"err": abs(lhs - 1.0), "sum_pos": sum_pos, "l2_per_d": math.log(eg2) / d}
        rows.append({"name": f"Ghost_p* (d={d})", "d": d, **stats_g})
        print(
            f"  {f'Ghost_p* (d={d})':16s} | {d:2d} | {stats_g['G2']['err']:8.1e} | {stats_g['G2']['sum_pos']:9.4f} | "
            f"{stats_g['G3']['err']:8.1e} | {stats_g['G3']['sum_pos']:10.3f} | {stats_g['G2']['l2_per_d']:8.5f} | {stats_g['G3']['l2_per_d']:8.5f}"
        )
    return rows


def main() -> None:
    t0 = time.perf_counter()
    suite = lh.load_benchmarks(verify_alpha=False)
    wits = lh.load_witnesses(verify=False)

    r_dt8 = run_probe_dt8()
    r_dt6 = run_probe_dt6_w31()
    r_dpr = run_probe_dpr_wd1(suite)
    r_wd2 = run_probe_wd2(wits)

    out = {"dt8": r_dt8, "dt6_w31": r_dt6, "dpr_wd1": r_dpr, "wd2": r_wd2, "elapsed_s": time.perf_counter() - t0}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe_phase_d_spectrum_wild_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nTotal runtime: {time.perf_counter() - t0:.2f}s. Saved {out_path}.")


if __name__ == "__main__":
    main()
