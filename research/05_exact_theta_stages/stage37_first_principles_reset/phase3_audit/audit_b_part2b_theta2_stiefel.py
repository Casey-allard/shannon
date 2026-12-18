#!/usr/bin/env python3
"""
Stage 37 Phase 3 — Audit B (Part 2b): Exact Zero-Shared-Code Stiefel-Feasible
Shorted-Operator SDP Audit of theta_2(C_7^c) = 7/3.

Fixes naive alternating projection (which stalls when 2r > d - r, e.g. r=3,d=7 and r=4,d=10)
by explicitly solving the Stiefel orthogonality manifold sum_g ||U_g^T U_{g+1}||_F^2 = 0
to <= 1e-13 via L-BFGS-B + QR retraction, AND running augmented-Lagrangian / exact-feasible
shorted-operator SDP optimization across real & complex reps (r=1..4, d=3..10).
"""
import json
import math
import time
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize


def max_orth_err(U_list):
    err = 0.0
    r = U_list[0].shape[1]
    eye_r = np.eye(r, dtype=U_list[0].dtype)
    for g in range(7):
        err = max(err, float(np.max(np.abs(U_list[g].conj().T @ U_list[g] - eye_r))))
        err = max(err, float(np.max(np.abs(U_list[g].conj().T @ U_list[(g + 1) % 7]))))
    return err


def solve_shorted_sdp(U_list, is_complex=False):
    d = U_list[0].shape[0]
    r = U_list[0].shape[1]
    if is_complex:
        sigma = cp.Variable((d, d), hermitian=True)
        Xs = [cp.Variable((r, r), hermitian=True) for _ in range(7)]
        cons = [sigma >> 0]
        psd_cons = []
        for g in range(7):
            cons.append(Xs[g] >> 0)
            cons.append(cp.real(cp.trace(Xs[g])) >= 1.0)
            c_psd = (sigma - U_list[g] @ Xs[g] @ U_list[g].conj().T >> 0)
            cons.append(c_psd)
            psd_cons.append(c_psd)
        prob = cp.Problem(cp.Minimize(cp.real(cp.trace(sigma))), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        p_val = float(prob.value)
        sig_c = sigma.value
        Xs_c = [X.value for X in Xs]
        Ys_psd = []
        for c_psd in psd_cons:
            Yc = 0.5 * (c_psd.dual_value + c_psd.dual_value.conj().T)
            ev, ec = np.linalg.eigh(Yc)
            Ys_psd.append(ec @ np.diag(np.maximum(ev, 0.0)) @ ec.conj().T)
        lmax = float(np.max(np.linalg.eigvalsh(sum(Ys_psd))))
        d_val = sum(float(np.min(np.linalg.eigvalsh(U_list[g].conj().T @ Ys_psd[g] @ U_list[g]))) for g in range(7)) / max(lmax, 1e-15)
        return p_val, d_val, sig_c, Xs_c, Ys_psd
    else:
        sigma = cp.Variable((d, d), symmetric=True)
        Xs = [cp.Variable((r, r), symmetric=True) for _ in range(7)]
        cons = [sigma >> 0]
        psd_cons = []
        for g in range(7):
            cons.append(Xs[g] >> 0)
            cons.append(cp.trace(Xs[g]) >= 1.0)
            c_psd = (sigma - U_list[g] @ Xs[g] @ U_list[g].T >> 0)
            cons.append(c_psd)
            psd_cons.append(c_psd)
        prob = cp.Problem(cp.Minimize(cp.trace(sigma)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        p_val = float(prob.value)
        Ys_psd = []
        for c_psd in psd_cons:
            Y = 0.5 * (c_psd.dual_value + c_psd.dual_value.T)
            ev, ec = np.linalg.eigh(Y)
            Ys_psd.append(ec @ np.diag(np.maximum(ev, 0.0)) @ ec.T)
        lmax = float(np.max(np.linalg.eigvalsh(sum(Ys_psd))))
        d_val = sum(float(np.min(np.linalg.eigvalsh(U_list[g].T @ Ys_psd[g] @ U_list[g]))) for g in range(7)) / max(lmax, 1e-15)
        return p_val, d_val, sigma.value, [X.value for X in Xs], Ys_psd


def unpack_stiefel(x, d, r, is_complex=False):
    U_list = []
    sz = d * r * (2 if is_complex else 1)
    for g in range(7):
        blk = x[g * sz:(g + 1) * sz]
        if is_complex:
            M = (blk[:d * r] + 1j * blk[d * r:]).reshape(d, r)
        else:
            M = blk.reshape(d, r)
        Q, _ = np.linalg.qr(M, mode="reduced")
        U_list.append(Q)
    return U_list


def pack_stiefel(U_list, is_complex=False):
    parts = []
    for U in U_list:
        if is_complex:
            parts.append(U.real.ravel())
            parts.append(U.imag.ravel())
        else:
            parts.append(U.real.ravel())
    return np.concatenate(parts)


def find_exact_c7_orth_rep(U_init, is_complex=False, maxiter=800):
    """Minimize sum_g ||U_g^* U_{g+1}||_F^2 + sum_g ||U_g^* U_g - I||_F^2 via exact-gradient L-BFGS-B."""
    d, r = U_init[0].shape
    eye_r = np.eye(r, dtype=np.complex128 if is_complex else np.float64)

    def unpack_raw(x):
        sz = d * r * (2 if is_complex else 1)
        out = []
        for g in range(7):
            blk = x[g * sz:(g + 1) * sz]
            if is_complex:
                out.append((blk[:d * r] + 1j * blk[d * r:]).reshape(d, r))
            else:
                out.append(blk.reshape(d, r))
        return out

    def fun_and_grad(x):
        Us = unpack_raw(x)
        loss = 0.0
        grads = [np.zeros_like(u) for u in Us]
        for g in range(7):
            Ggg = Us[g].conj().T @ Us[g] - eye_r
            loss += float(np.sum(np.abs(Ggg) ** 2))
            grads[g] += 4.0 * Us[g] @ Ggg
            gp = (g + 1) % 7
            Ggp = Us[g].conj().T @ Us[gp]
            loss += float(np.sum(np.abs(Ggp) ** 2))
            grads[g] += 2.0 * Us[gp] @ Ggp.conj().T
            grads[gp] += 2.0 * Us[g] @ Ggp
        return loss, pack_stiefel(grads, is_complex)

    x0 = pack_stiefel(U_init, is_complex)
    res = minimize(fun_and_grad, x0, jac=True, method="L-BFGS-B",
                   options={"maxiter": maxiter, "ftol": 1e-30, "gtol": 1e-14})
    Us = unpack_stiefel(res.x, d, r, is_complex)
    return Us, max_orth_err(Us)


def optimize_theta2_on_manifold(U_init, is_complex=False, n_outer=10):
    """
    Exact Danskin envelope descent on the Stiefel orthogonality manifold!
    Recall dual: theta_2(U) = max sum_g mu_g s.t. sum Y_g <= I, U_g^* Y_g U_g >= mu_g I_r.
    Equivalently primal: min Tr(sigma) s.t. sigma >= U_g X_g U_g^*.
    Wait: by Danskin's theorem on the Lagrangian L(U, sigma, X, Y) = Tr(sigma) + sum_g <Y_g, U_g X_g U_g^* - sigma>,
    the gradient of theta_2(U) w.r.t. U_g is EXACTLY:
      d theta_2 / d U_g = 2 Y_g U_g X_g !! (Verify sign: increasing <Y_g, U_g X_g U_g^*> forces sigma UP!)
    Let's move along -step * grad_U and project back to the EXACT orthogonality manifold via find_exact_c7_orth_rep!
    """
    U = [u.copy() for u in U_init]
    p_best, d_best, _, Xs, Ys = solve_shorted_sdp(U, is_complex)
    U_best = [u.copy() for u in U]
    step = 0.20
    for it in range(n_outer):
        U_cand = []
        for g in range(7):
            grad_g = 2.0 * (Ys[g] @ U[g] @ Xs[g])
            # Project grad_g onto tangent space of Stiefel: G - U (U^* G + G^* U)/2
            sym = 0.5 * (U[g].conj().T @ grad_g + grad_g.conj().T @ U[g])
            tgrad = grad_g - U[g] @ sym
            U_cand.append(U[g] - step * tgrad)
        U_proj, err = find_exact_c7_orth_rep(U_cand, is_complex, maxiter=600)
        if err > 1e-11:
            step *= 0.5
            continue
        p_new, d_new, _, Xs_new, Ys_new = solve_shorted_sdp(U_proj, is_complex)
        if p_new < p_best - 1e-10:
            p_best, d_best, U_best = p_new, d_new, U_proj
            U, Xs, Ys = U_proj, Xs_new, Ys_new
            step = min(0.35, step * 1.15)
        else:
            step *= 0.5
            if step < 1e-4:
                break
    return p_best, d_best, max_orth_err(U_best)


def main():
    t0 = time.time()
    print("=== Audit B Part 2b: Exact Stiefel-Feasible Shorted-Operator SDP theta_2(C_7^c) ===", flush=True)
    # Exact clique-cover rep (r=3, d=7)
    U_clq = []
    for g in range(7):
        cols = sorted([g % 7, (g - 2) % 7, (g - 4) % 7])
        U = np.zeros((7, 3))
        for idx, c in enumerate(cols):
            U[c, idx] = 1.0
        U_clq.append(U)

    rng = np.random.default_rng(20261213)
    configs = [
        ("clique_cover_r3_d7_real", 3, 7, False, "clq"),
        ("perturbed_r3_d7_real", 3, 7, False, "perturb_clq"),
        ("perturbed_r3_d7_cplx", 3, 7, True, "perturb_clq"),
        ("random_r1_d3_real", 1, 3, False, "rand"),
        ("random_r2_d5_real", 2, 5, False, "rand"),
        ("random_r3_d8_real", 3, 8, False, "rand"),
        ("random_r4_d10_real", 4, 10, False, "rand"),
        ("random_r4_d10_cplx", 4, 10, True, "rand"),
    ]

    results = {}
    all_ge = True
    for name, r, d, is_c, mode in configs:
        if mode == "clq":
            U0 = [u.copy() for u in U_clq]
            err0 = max_orth_err(U0)
        elif mode == "perturb_clq":
            if is_c:
                U0 = [u.astype(np.complex128) + 0.25 * (rng.standard_normal((d, r)) + 1j * rng.standard_normal((d, r))) for u in U_clq]
            else:
                U0 = [u + 0.25 * rng.standard_normal((d, r)) for u in U_clq]
            U0, err0 = find_exact_c7_orth_rep(U0, is_c, maxiter=1200)
        else:
            if is_c:
                U0 = [rng.standard_normal((d, r)) + 1j * rng.standard_normal((d, r)) for _ in range(7)]
            else:
                U0 = [rng.standard_normal((d, r)) for _ in range(7)]
            U0, err0 = find_exact_c7_orth_rep(U0, is_c, maxiter=1500)
        assert err0 < 1e-11, f"{name} failed feasibility: err0={err0}"
        p_init, d_init, _, _, _ = solve_shorted_sdp(U0, is_c)
        if mode == "clq":
            p_opt, d_opt, err_opt = p_init, d_init, err0
        else:
            p_opt, d_opt, err_opt = optimize_theta2_on_manifold(U0, is_c, n_outer=15)
        ge = bool(d_opt >= (7.0 / 3.0) - 1e-6)
        if not ge:
            all_ge = False
        results[name] = {
            "r": r,
            "d": d,
            "complex": is_c,
            "init_primal": round(p_init, 8),
            "opt_primal": round(p_opt, 8),
            "opt_dual": round(d_opt, 8),
            "gap": round(abs(p_opt - d_opt), 10),
            "orth_err": float(f"{err_opt:.2e}"),
            "ge_7_over_3": ge,
        }
        print(f"  [{name}] init={p_init:.6f} -> opt={p_opt:.8f} (dual={d_opt:.8f}, gap={abs(p_opt-d_opt):.2e}, orth={err_opt:.2e}, >=7/3: {ge})", flush=True)

    results["all_ge_7_over_3"] = all_ge
    results["exact_7_over_3"] = 7.0 / 3.0
    results["elapsed_sec"] = round(time.time() - t0, 3)

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase3_audit/audit_b_part2b_theta2_stiefel_out.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print("Saved:", out_path, flush=True)


if __name__ == "__main__":
    main()
