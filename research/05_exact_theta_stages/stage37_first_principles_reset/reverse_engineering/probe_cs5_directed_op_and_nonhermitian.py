r"""
Probe CS-5 (Stage 37 — clean-slate-inventor):
1. Verify our brand-new Directed / Triangular Schatten-p spectral family
   \vec{O}_p(D) \in \Delta_{dir} (Theorem CS37-2, p \in (0, \infty)) on:
   - Cyclic directed 3-cycle \vec{C}_3 (Sperner capacity benchmark: \tilde{Q} = 2, R = 3),
     verifying the closed-form witness \vec{O}_p(\vec{C}_3) <= 2*(4/3)^{p/2} AND optimizing
     unrestricted rank-1 and rank-2 witnesses across p \in {0.25, 0.5, 1.0, 1.5, 2.0, 2.5}.
   - Directed cyclic 5-cycle \vec{C}_5 and 7-cycle \vec{C}_7, plus directed circulants!
2. Test unrestricted non-Hermitian rectangular rank-1 & rank-2 witnesses for
   O_p(G) = \vec{O}_p(\beta(G)) on C_5, C_7, \overline{C_7} for sub-1 exponents
   p \in {0.25, 0.5, 1.0} (testing whether non-uniform rank-2 blocks can push below
   H_f^C(C_5) = 2.5 or H_f^C(C_7) = 3.5).

CPU-only (<=4T), zero writes outside research/05_exact_theta_stages/stage37_first_principles_reset/reverse_engineering/.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

OUT_PATH = Path(__file__).resolve().parent / "probe_cs5_directed_op_out.json"


def schatten_p_pow(M: np.ndarray, p: float) -> float:
    sv = np.linalg.svd(M, compute_uv=False)
    sv = sv[sv > 1e-13]
    if sv.size == 0:
        return 0.0
    return float(np.sum(sv ** p))


def verify_directed_c3_exact():
    r"""Exact rank-2 witness for directed 3-cycle \vec{C}_3 (arcs 0->1, 1->2, 2->0)."""
    # Fitting matrix F with F_{ij} = 0 on non-arcs (1->0, 2->1, 0->2), F_{ii} = 1.
    F = np.array([
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 1.0],
        [-1.0, 0.0, 1.0],
    ], dtype=np.complex128)
    U, s, Vh = np.linalg.svd(F)
    # Rank is 2, s = [sqrt(3), sqrt(3), 0]
    U2 = U[:, :2]          # 3 x 2
    V2 = Vh[:2, :].conj().T  # 3 x 2, so F = U2 @ diag(s[:2]) @ V2^\dagger
    # Normalize rows of U2 and V2 to unit vectors in C^2
    u_norms = np.linalg.norm(U2, axis=1)
    v_norms = np.linalg.norm(V2, axis=1)
    L_vecs = [U2[i] / u_norms[i] for i in range(3)]
    R_vecs = [V2[j] / v_norms[j] for j in range(3)]
    # S = diag(s[:2]) * (u_norm * v_norm)
    scale = float(u_norms[0] * v_norms[0])
    S = np.diag(s[:2]) * scale  # = (2/sqrt(3)) * I_2
    # Verify exact orthogonality on non-arcs and exact 1 on diagonals
    non_arcs = [(1, 0), (2, 1), (0, 2)]
    max_nonarc_err = max(abs(np.vdot(L_vecs[i], S @ R_vecs[j])) for i, j in non_arcs)
    min_diag = min(abs(np.vdot(L_vecs[i], S @ R_vecs[i])) for i in range(3))
    bounds = {}
    for p in [0.1, 0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
        val = schatten_p_pow(S, p) / (min_diag ** p)
        formula = 2.0 * ((4.0 / 3.0) ** (p / 2.0))
        bounds[f"p={p}"] = {
            "witness_val": round(val, 8),
            "closed_form": round(formula, 8),
            "diff": float(abs(val - formula)),
        }
    return {
        "sv_F": [round(float(x), 8) for x in s],
        "S_diag": [round(float(x), 8) for x in np.diag(S).real],
        "max_nonarc_err": float(max_nonarc_err),
        "min_diag": round(float(min_diag), 8),
        "p_crossover_below_3": round(2.0 * math.log(1.5) / math.log(4.0 / 3.0), 8),
        "bounds": bounds,
    }


def directed_cycle_fitting_bound(n: int, p_list: list[float]):
    r"""
    Construct exact optimal rank-(n-1) witness for directed cycle \vec{C}_n
    (arcs i -> i+1 mod n; non-arcs are all other ordered pairs (i, j) with i != j).
    WAIT: in \vec{C}_n, if arcs are ONLY i -> i+1 (bidirected? no, one-way),
    then F_{i, i} = 1, F_{i, i+1} = a_i, all other entries = 0!
    Its determinant is 1 + (-1)^{n-1} prod a_i, so choosing prod a_i = (-1)^n
    (e.g. a_i = e^{i*pi/n} * (-1) or real a_0 = ... = 1, a_{n-1} = (-1)^n) gives rank n-1!
    Better: symmetric unitary phase F = I + e^{i*pi/n} P (where P is cyclic shift)!
    Wait: eigenvalues of P are omega^k, so eigenvalues of I + e^{i*pi/n} P are
    1 + e^{i*pi*(2k+1)/n}, which vanishes at 2k+1 = n (for odd n, k=(n-1)/2)!
    Let's check singular values of F = I + e^{i*pi/n} P (for odd n)!
    """
    P = np.roll(np.eye(n, dtype=np.complex128), -1, axis=1)  # P_{i, i+1} = 1
    # Phase phi = pi/n for odd n (so (e^{i*phi})^n = -1, giving det(I + e^{i*phi} P) = 1 - (-1)^{n-1}(-1) = 0!)
    # Wait: det(I + c P) = 1 + (-1)^{n-1} c^n. For odd n, (-1)^{n-1} = +1, so c^n = -1 => c = e^{i*pi/n}!
    # For even n, (-1)^{n-1} = -1, so c^n = +1 => c = 1!
    c = np.exp(1j * math.pi / n) if (n % 2 == 1) else 1.0
    F = np.eye(n, dtype=np.complex128) + c * P
    # Exact rank is n-1. Singular values of F are |1 + c * omega^k| = 2 |cos(pi*(k + 0.5)/n)| (for odd n)
    # Wait: for rank-1 fitting matrix F = L^\dagger S R where L, R have unit columns (Gram matrices G_L, G_R circulant!)
    # By circulant symmetry, optimal G_L = G_R (circulant, unit diag) gives:
    # For F circulant with eigenvalues f_k, taking L = G^{-1/2} F_left, R = G^{-1/2} F_right:
    # Actually: let F = U \Sigma V^\dagger (compact SVD of rank r = n-1).
    # For circulant F, every row of U (resp V) has IDENTICAL Euclidean norm sqrt(r/n)!
    # Wait: even better! We can rescale the singular values via ANY positive circulant G_L, G_R
    # with Tr(G_L) = n, Tr(G_R) = n! Specifically, if g_k > 0 (k=0..n-1) with (1/n)\sum g_k = 1,
    # then L_k = sqrt(g_k) on mode k, R_k = sqrt(h_k) on mode k gives S_k = f_k / sqrt(g_k h_k),
    # so \|S\|_p^p = \sum_{k: f_k != 0} (|f_k| / sqrt(g_k h_k))^p!
    # By Hölder's inequality over g_k, h_k >= 0 with \sum g_k = \sum h_k = n:
    # \inf \sum |f_k|^p / g_k^p = (1/n^p) * (\sum_k |f_k|^{p/(p+1)})^{p+1}!!
    # CHECK THIS! Setting g_k = h_k \propto |f_k|^{p/(p+1)} (with g_k = 0 where f_k = 0!):
    # Since g_k = 0 on the zero-mode of F, the columns of L and R STILL have exact norm 1
    # (because (1/n)\sum_k g_k = 1, and each column of the Fourier matrix has |w_{jk}|^2 = 1/n!),
    # AND L^\dagger S R has Fourier modes sqrt(g_k) * (f_k / g_k) * sqrt(g_k) = f_k EXACTLY!!
    evals = np.fft.fft(F[0])  # circulant eigenvalues
    mags = np.abs(evals)
    nz = mags[mags > 1e-12]
    assert nz.size == n - 1, f"Expected rank {n-1}, got {nz.size}"

    # Verify explicitly with a concrete matrix construction for p = 1.0!
    res = {"n": n, "rank": int(nz.size), "nonzero_sv": [round(float(x), 6) for x in sorted(nz, reverse=True)]}
    for p in p_list:
        # Exact optimal circulant G_L = G_R for this F:
        val_holder = ((np.sum(nz ** (p / (p + 1.0)))) ** (p + 1.0)) / (n ** p)
        # Also verify explicit matrix construction at this p!
        g = np.zeros(n, dtype=np.float64)
        mask = mags > 1e-12
        g[mask] = mags[mask] ** (p / (p + 1.0))
        g *= n / np.sum(g)
        # Build explicit L_vecs (n x r), R_vecs (n x r), S (r x r)
        idx = np.where(mask)[0]
        r = idx.size
        W = np.fft.fft(np.eye(n)) / math.sqrt(n)  # unitary DFT
        L_mat = W[:, idx] * np.sqrt(g[idx])[None, :]  # n x r; row j has norm^2 = (1/n) sum g = 1!
        R_mat = W[:, idx] * np.sqrt(g[idx])[None, :]
        S_mat = np.diag(evals[idx] / g[idx])
        F_rec = L_mat @ S_mat @ R_mat.conj().T
        rec_err = float(np.max(np.abs(F_rec - F)))
        row_norm_err = float(max(np.max(np.abs(np.linalg.norm(L_mat, axis=1) - 1.0)),
                                 np.max(np.abs(np.linalg.norm(R_mat, axis=1) - 1.0))))
        val_explicit = schatten_p_pow(S_mat, p)
        assert rec_err < 1e-11 and row_norm_err < 1e-11 and abs(val_explicit - val_holder) < 1e-10
        res[f"p={p}"] = round(float(val_explicit), 8)
    return res


def verify_exact_tournaments():
    r"""
    Exact closed-form rank-dropping witnesses for:
    - Regular 5-tournament T_5^{reg} (arcs {1, 2}):
        F = I - phi^{-1} P + P^2 (exact rank 3, zeros at k=1,4)
    - Paley / Quadratic-Residue 7-tournament T_7^{QR} (arcs {1, 2, 4}):
        F = I + ((1 + i*sqrt(7))/4)*(P + P^2 + P^4) (exact rank 4, zeros at k=1,2,4)
    """
    phi_inv = (math.sqrt(5.0) - 1.0) / 2.0
    cases = [
        ("T5_reg_exact_rk3", 5, [1, 2], {1: -phi_inv, 2: 1.0}),
        ("T7_QR_exact_rk4", 7, [1, 2, 4], {1: (1.0 + 1j * math.sqrt(7.0)) / 4.0,
                                           2: (1.0 + 1j * math.sqrt(7.0)) / 4.0,
                                           4: (1.0 + 1j * math.sqrt(7.0)) / 4.0}),
    ]
    out = {}
    for name, n, arcs, coeffs in cases:
        row = np.zeros(n, dtype=np.complex128)
        row[0] = 1.0
        for s, c in coeffs.items():
            row[s % n] = c
        ev = np.fft.fft(row)
        mags = np.abs(ev)
        mask = mags > 1e-11
        idx = np.where(mask)[0]
        W = np.fft.fft(np.eye(n)) / math.sqrt(n)
        arc_set = set(arcs)
        entry = {
            "n": n,
            "arcs": arcs,
            "exact_rank": int(idx.size),
            "nonzero_sv": [round(float(x), 8) for x in sorted(mags[mask], reverse=True)],
        }
        for p in [0.05, 0.1, 0.25, 0.5, 1.0, 1.5, 2.0]:
            g = np.zeros(n)
            g[mask] = mags[mask] ** (p / (p + 1.0))
            g *= n / np.sum(g)
            L_mat = W[:, idx] * np.sqrt(g[idx])[None, :]
            R_mat = W[:, idx] * np.sqrt(g[idx])[None, :]
            S_mat = np.diag(ev[idx] / g[idx])
            F_rec = L_mat @ S_mat @ R_mat.conj().T
            max_err = 0.0
            for i in range(n):
                max_err = max(max_err, abs(F_rec[i, i] - 1.0))
                for j in range(n):
                    if i != j and ((j - i) % n) not in arc_set:
                        max_err = max(max_err, abs(F_rec[i, j]))
            row_err = float(max(np.max(np.abs(np.linalg.norm(L_mat, axis=1) - 1.0)),
                                np.max(np.abs(np.linalg.norm(R_mat, axis=1) - 1.0))))
            assert max_err < 1e-12 and row_err < 1e-12
            entry[f"p={p}"] = round(schatten_p_pow(S_mat, p), 8)
        out[name] = entry
    return out


def test_directed_circulant_c5_c7_subsets():
    r"""
    What about the directed tournament / oriented odd-cycle graphs where
    ONLY ONE direction of non-edges of C_7 is dropped?
    Check: on \vec{C}_5 with arcs i -> i+1 and i -> i+2 (regular tournament on 5 vertices!)
    In regular tournament T_5^{reg} (arcs i -> i+1, i+2 mod 5):
      - mu(T_5^{reg}) has NO edges => R = 5!
      - What is Sperner capacity? Known! Let's compute exact rank-optimized \vec{O}_p(T_5^{reg})!
    """
    results = {}
    for name, n, arcs in [
        ("vec_C3_1step", 3, [1]),
        ("vec_C5_1step", 5, [1]),
        ("vec_C7_1step", 7, [1]),
        ("T5_reg_tourney_12", 5, [1, 2]),
        ("T7_QR_tourney_124", 7, [1, 2, 4]),
        ("T7_reg_tourney_123", 7, [1, 2, 3]),
    ]:
        # Optimize complex circulant fitting matrix F = I + sum_{s in arcs} c_s P^s
        # Minimizing circulant Hölder bound (1/n^p) * (sum |f_k|^{p/(p+1)})^{p+1}
        # Note: for ANY circulant F with F_{00} = 1 and support in {0} \cup arcs,
        # the exact Hölder construction above gives a 100% RIGOROUS FEASIBLE WITNESS!
        row_res = {"n": n, "arcs": arcs}
        for p in [0.1, 0.5, 1.0, 2.0]:
            best_val = float(n)
            best_c = None
            rng = np.random.default_rng(42 + n * 10 + int(p * 100))

            def eval_c(params):
                row = np.zeros(n, dtype=np.complex128)
                row[0] = 1.0
                for idx_a, s in enumerate(arcs):
                    row[s % n] = params[2 * idx_a] + 1j * params[2 * idx_a + 1]
                ev = np.abs(np.fft.fft(row))
                return float(((np.sum(ev ** (p / (p + 1.0)))) ** (p + 1.0)) / (n ** p))

            for trial in range(40):
                if trial == 0:
                    x0 = np.zeros(2 * len(arcs))
                else:
                    x0 = rng.normal(0.0, 1.0, size=2 * len(arcs))
                opt = minimize(eval_c, x0, method="Nelder-Mead",
                               options={"maxiter": 1500, "xatol": 1e-8, "fatol": 1e-8})
                if opt.fun < best_val:
                    best_val = float(opt.fun)
                    best_c = opt.x.copy()
            # Independently verify feasibility of best_c
            row = np.zeros(n, dtype=np.complex128)
            row[0] = 1.0
            for idx_a, s in enumerate(arcs):
                row[s % n] = best_c[2 * idx_a] + 1j * best_c[2 * idx_a + 1]
            ev = np.fft.fft(row)
            mags = np.abs(ev)
            mask = mags > 1e-10
            g = np.zeros(n)
            g[mask] = mags[mask] ** (p / (p + 1.0))
            g *= n / np.sum(g)
            idx = np.where(mask)[0]
            W = np.fft.fft(np.eye(n)) / math.sqrt(n)
            L_mat = W[:, idx] * np.sqrt(g[idx])[None, :]
            R_mat = W[:, idx] * np.sqrt(g[idx])[None, :]
            S_mat = np.diag(ev[idx] / g[idx])
            F_rec = L_mat @ S_mat @ R_mat.conj().T
            # Verify all non-arcs are 0 and diagonals are 1
            arc_set = set(arcs)
            max_err = 0.0
            for i in range(n):
                max_err = max(max_err, abs(F_rec[i, i] - 1.0))
                for j in range(n):
                    if i != j and ((j - i) % n) not in arc_set:
                        max_err = max(max_err, abs(F_rec[i, j]))
            exact_val = schatten_p_pow(S_mat, p)
            assert max_err < 1e-8, f"Feasibility err {max_err}"
            row_res[f"p={p}"] = {
                "bound": round(exact_val, 8),
                "eff_rank": int(idx.size),
                "max_err": float(max_err),
            }
        results[name] = row_res
    return results


def test_undirected_nonhermitian_rank2_sub1():
    r"""
    Test unrestricted non-Hermitian rectangular rank-1 AND rank-2 witnesses on
    C_5, C_7, C_7^c for p = 0.25, 0.5, 1.0 using Theorem CS37-2 directly!
    Specifically, test whether non-uniform singular values in rank-2 blocks can
    beat H_f^C(C_5) = 2.5 or H_f^C(C_7) = 3.5!
    Strategy: circulant block-fitting matrix F \in M(n*r, C) where each r x r block
    F_{i,j} = 0 on non-edges of G, and each diagonal block F_{i,i} = D_0 = diag(a_1, a_2)
    with non-uniform diagonal entries a_1 != a_2 (normalized so \|D_0\|_p = 1)!
    By block-circulant Fourier transform, F has n blocks \hat{F}_k \in M(r, C) (k=0..n-1).
    Letting G_L = G_R be block-circulant with Fourier blocks \hat{G}_k \succ 0 satisfying
    (1/n)\sum_k \hat{G}_k = I_r (so every vertex block L_i has L_i^\dagger L_i = I_r,
    exact isometry / projection!!), we get S = \bigoplus_k \hat{G}_k^{-1/2} \hat{F}_k \hat{G}_k^{-1/2}
    with EXACT \|S\|_p^p = \sum_k \|\hat{G}_k^{-1/2} \hat{F}_k \hat{G}_k^{-1/2}\|_p^p!!
    Wait: that parameterizes ALL block-circulant rank-r witnesses (including non-uniform
    eigenvalues AND non-Hermitian blocks!) with 100% EXACT feasibility!
    """
    results = {}
    for name, n, edges, hf_ref in [
        ("C_5", 5, [1, 4], 2.5),
        ("C_7", 7, [1, 6], 3.5),
        ("C_7_comp", 7, [2, 3, 4, 5], 7.0 / 3.0),
    ]:
        g_res = {"n": n, "Hf_C_ref": round(hf_ref, 8)}
        r = 2
        # For a symmetric / non-Hermitian block-circulant F(j) with j in {0} \cup edges:
        # Take F(0) = diag(1, alpha) (normalized so (1 + alpha^p) = 1? divide by (1+alpha^p) at end)
        # For each positive edge step s in {1..n//2} \cap edges, allow arbitrary 2x2 real matrices
        # F(s) and F(-s) (not necessarily F(-s) = F(s)^T, since Theorem CS37-2 allows non-Hermitian S!).
        # For G_k \succ 0 with (1/n)\sum_k G_k = I_2: parameterize via Cholesky/positive matrices or
        # exact optimal scalar weights g_k on each eigenspace when F_k is diagonalizable, OR direct 2x2 PSD G_k!
        for p in [0.25, 0.5, 1.0]:
            best_val = float(n)
            rng = np.random.default_rng(1000 + n * 17 + int(p * 100))

            # Parameterize:
            # - alpha > 0 for F(0) = diag(1, alpha) (non-uniform diagonal block!)
            # - For each s in edges: 4 real entries of 2x2 matrix F(s)
            # - For each k in 0..n-1: raw 2x2 matrix A_k -> M_k = A_k A_k^T + 1e-4 I_2,
            #   then G_k = M_avg^{-1/2} M_k M_avg^{-1/2} where M_avg = (1/n) sum_k M_k!
            #   CHECK: (1/n) sum_k G_k = I_2 IDENTICALLY!!
            n_e = len(edges)

            def obj(x):
                alpha = math.exp(np.clip(x[0], -5.0, 5.0))
                F0 = np.diag([1.0, alpha])
                denom = 1.0 + (alpha ** p)
                # Build F_hat_k for k=0..n-1
                F_blocks = np.zeros((n, r, r), dtype=np.complex128)
                F_blocks[0] = F0
                pos = 1
                for s in edges:
                    F_blocks[s] = x[pos:pos + 4].reshape(2, 2)
                    pos += 4
                F_hat = np.fft.fft(F_blocks, axis=0)  # n x 2 x 2

                # Build G_k \succ 0 with (1/n) sum G_k = I_2
                # Use identical G_L = G_R (also try independent G_L, G_R below!)
                Ms = np.zeros((n, r, r), dtype=np.float64)
                for k in range(n):
                    Ak = x[pos:pos + 4].reshape(2, 2)
                    pos += 4
                    Ms[k] = Ak @ Ak.T + 1e-4 * np.eye(2)
                M_avg = np.mean(Ms, axis=0)
                evals_m, evecs_m = np.linalg.eigh(M_avg)
                M_avg_inv_sqrt = evecs_m @ np.diag(1.0 / np.sqrt(evals_m)) @ evecs_m.T

                total = 0.0
                for k in range(n):
                    Gk = M_avg_inv_sqrt @ Ms[k] @ M_avg_inv_sqrt
                    ev_g, vec_g = np.linalg.eigh(Gk)
                    Gk_inv_sqrt = vec_g @ np.diag(1.0 / np.sqrt(ev_g)) @ vec_g.T
                    Sk = Gk_inv_sqrt @ F_hat[k] @ Gk_inv_sqrt
                    sv = np.linalg.svd(Sk, compute_uv=False)
                    total += float(np.sum(sv ** p))
                return total / denom

            dim = 1 + 4 * n_e + 4 * n
            for trial in range(10):
                x0 = rng.normal(0.0, 0.7, size=dim)
                if trial == 0:
                    x0[0] = 0.0
                opt = minimize(obj, x0, method="L-BFGS-B",
                               options={"maxiter": 100, "ftol": 1e-7})
                if opt.fun < best_val:
                    best_val = float(opt.fun)
            g_res[f"rk2_nonherm_p={p}"] = round(best_val, 6)
        results[name] = g_res
    return results


def main():
    t0 = time.perf_counter()
    print("=== Part A: Exact Directed 3-Cycle \\vec{C}_3 Witness (Theorem CS37-2) ===", flush=True)
    c3 = verify_directed_c3_exact()
    print(f"sv(F)={c3['sv_F']}, S_diag={c3['S_diag']}, max_nonarc_err={c3['max_nonarc_err']:.2e}", flush=True)
    print(f"p crossover below R=3: p < {c3['p_crossover_below_3']}", flush=True)
    for k, v in c3["bounds"].items():
        print(f"  {k}: witness={v['witness_val']:.6f} (closed={v['closed_form']:.6f})", flush=True)

    print("\n=== Part B: Exact Circulant Witnesses for Directed Cycles \\vec{C}_n ===", flush=True)
    cycles = {}
    for n in [3, 4, 5, 6, 7]:
        c_res = directed_cycle_fitting_bound(n, [0.1, 0.25, 0.5, 1.0, 1.5, 2.0])
        cycles[f"vec_C{n}"] = c_res
        print(f"  vec_C{n} (rk={c_res['rank']}): p=0.1->{c_res['p=0.1']:.4f}, p=0.5->{c_res['p=0.5']:.4f}, "
              f"p=1.0->{c_res['p=1.0']:.4f}, p=2.0->{c_res['p=2.0']:.4f}", flush=True)

    print("\n=== Part B2: Exact Closed-Form Regular/Paley Tournaments (T_5^reg, T_7^QR) ===", flush=True)
    tourneys_exact = verify_exact_tournaments()
    for name, d in tourneys_exact.items():
        print(f"  {name:18s} (rk={d['exact_rank']}/{d['n']}): p=0.05->{d['p=0.05']:.5f}, "
              f"p=0.5->{d['p=0.5']:.5f}, p=1.0->{d['p=1.0']:.5f}, p=2.0->{d['p=2.0']:.5f}", flush=True)

    print("\n=== Part C: Optimized Directed Circulants & Regular Tournaments ===", flush=True)
    dir_circ = test_directed_circulant_c5_c7_subsets()
    for name, d in dir_circ.items():
        print(f"  {name:20s}: p=0.1->{d['p=0.1']['bound']:.5f} (rk={d['p=0.1']['eff_rank']}), "
              f"p=0.5->{d['p=0.5']['bound']:.5f}, p=1.0->{d['p=1.0']['bound']:.5f}, "
              f"p=2.0->{d['p=2.0']['bound']:.5f}", flush=True)

    print("\n=== Part D: Non-Uniform Rank-2 Non-Hermitian Blocks on C_5, C_7, C_7^c ===", flush=True)
    rk2 = test_undirected_nonhermitian_rank2_sub1()
    for name, d in rk2.items():
        print(f"  {name:10s} (Hf_C={d['Hf_C_ref']:.4f}): p=0.25->{d['rk2_nonherm_p=0.25']:.5f}, "
              f"p=0.5->{d['rk2_nonherm_p=0.5']:.5f}, p=1.0->{d['rk2_nonherm_p=1.0']:.5f}", flush=True)

    out = {
        "part_A_vec_C3_exact": c3,
        "part_B_vec_Cn_exact": cycles,
        "part_B2_exact_tournaments": tourneys_exact,
        "part_C_directed_tournaments": dir_circ,
        "part_D_undirected_rk2_nonherm": rk2,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved {OUT_PATH} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
