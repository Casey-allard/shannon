#!/usr/bin/env python3
"""Calibration for W11: exact classical m=10 residual, common verifier, and
finite-difference validation of all analytic Wirtinger gradients."""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w11lib as L

OUT = L.OUT_DIR


def fd_check(fun, Z, grad, n=3, t=1e-6, seed=0, name=""):
    rng = np.random.default_rng(seed)
    rows = []
    for k in range(n):
        if np.iscomplexobj(Z):
            d = rng.normal(size=Z.shape) + 1j * rng.normal(size=Z.shape)
        else:
            d = rng.normal(size=Z.shape)
        d = d / np.linalg.norm(d)
        fp = fun(Z + t * d)
        fm = fun(Z - t * d)
        fd = (fp - fm) / (2 * t)
        an = float(np.real(np.sum(grad.conj() * d))) if np.iscomplexobj(Z) else float(np.sum(grad * d))
        rows.append({"k": k, "fd": float(fd), "analytic": float(an),
                     "abs_err": float(abs(fd - an)),
                     "rel_err": float(abs(fd - an) / max(abs(fd), abs(an), 1e-30))})
    return rows


def main():
    L.ensure_dirs()
    out = {"description": "W11 calibration: exact classical m=10 codes, shared verifier, gradient checks."}
    t0 = time.time()

    # ---- classical m=10 exact for r=3..8, uniform and non-uniform rho ----
    cal = []
    for r in range(3, 9):
        A = L.classical_m10_A(r)
        rng = np.random.default_rng(1234 + r)
        lam = L.softmax(rng.normal(size=r))
        rho = np.diag(lam.astype(np.complex128))
        res = L.eval_A_residuals(A, rho, compute_orth_max=True)
        vc = L.verify_against_common(A, rho)
        rec = {"r": r, "lam": lam.tolist(), "res_A": res,
               "common_verify": {k: vc[k] for k in vc if k != "note"}}
        cal.append(rec)
        print(f"classical m10 r={r}: sum={res['sum_residual_max_abs']:.3e} "
              f"orth_max={res['orth_frob_max']:.3e} common_feasible={vc['feasible_numeric_1e-12']} "
              f"metric={vc['residual_metric']:.3e}", flush=True)
    out["classical_m10"] = cal

    # ---- gradient check: stiefel ----
    r, m = 3, 3
    V = L.stiefel_random_V(m, r, seed=101)
    th = np.array([0.2, -0.3, 0.1])
    O0, gV, gth, diag = L.stiefel_obj_grad(V, th, w_orth=1.0)

    def fV(VV):
        return L.stiefel_obj_grad(VV, th, w_orth=1.0)[0]

    def fth(tt):
        return L.stiefel_obj_grad(V, tt, w_orth=1.0)[0]

    rowsV = fd_check(fV, V, gV, n=4, t=1e-6, seed=11, name="V")
    rowsT = fd_check(fth, th, gth, n=3, t=1e-6, seed=12, name="theta")
    out["grad_stiefel_V"] = rowsV
    out["grad_stiefel_theta"] = rowsT
    print("stiefel grad V max rel err:", max(x["rel_err"] for x in rowsV), flush=True)
    print("stiefel grad theta:", rowsT, flush=True)

    # ---- gradient check: penalty-A ----
    r, m = 3, 3
    X, Y = L.penalty_init(m, r, seed=202, rho_kind="random")
    P0, gX, gY, diag = L.penalty_A_obj_grad(X, Y, w_sum=3.0, w_orth=2.0)

    def fX(XX):
        return L.penalty_A_obj_grad(XX, Y, w_sum=3.0, w_orth=2.0)[0]

    def fY(YY):
        return L.penalty_A_obj_grad(X, YY, w_sum=3.0, w_orth=2.0)[0]

    rowsX = fd_check(fX, X, gX, n=4, t=1e-6, seed=21)
    rowsY = fd_check(fY, Y, gY, n=4, t=1e-6, seed=22)
    out["grad_penalty_A_X"] = rowsX
    out["grad_penalty_A_Y"] = rowsY
    print("penalty-A grad X max rel err:", max(x["rel_err"] for x in rowsX), flush=True)
    print("penalty-A grad Y max rel err:", max(x["rel_err"] for x in rowsY), flush=True)

    # ---- gradient check: penalty-BETA ----
    X, Y = L.penalty_init(m, r, seed=303, rho_kind="random")
    P0, gX, gY, diag = L.penalty_beta_obj_grad(X, Y, w_sum=3.0, w_orth=2.0)

    def fXb(XX):
        return L.penalty_beta_obj_grad(XX, Y, w_sum=3.0, w_orth=2.0)[0]

    def fYb(YY):
        return L.penalty_beta_obj_grad(X, YY, w_sum=3.0, w_orth=2.0)[0]

    rowsXb = fd_check(fXb, X, gX, n=4, t=1e-6, seed=31)
    rowsYb = fd_check(fYb, Y, gY, n=4, t=1e-6, seed=32)
    out["grad_penalty_beta_X"] = rowsXb
    out["grad_penalty_beta_Y"] = rowsYb
    print("penalty-beta grad X max rel err:", max(x["rel_err"] for x in rowsXb), flush=True)
    print("penalty-beta grad Y max rel err:", max(x["rel_err"] for x in rowsYb), flush=True)

    # ---- consistency: stiefel O equals direct eval_A_residuals O ----
    V = L.stiefel_random_V(4, 3, seed=404)
    th = np.array([0.1, 0.2, -0.3])
    A, rho, lam = L.stiefel_to_A_rho(V, th)
    res = L.eval_A_residuals(A, rho, compute_orth_max=True)
    O, _, _, diag = L.stiefel_obj_grad(V, th, w_orth=1.0)
    out["consistency_stiefel_vs_direct"] = {
        "O_stiefel": float(O),
        "O_direct": float(res["orth_frob_sq_sum_O"]),
        "abs_diff": float(abs(O - res["orth_frob_sq_sum_O"])),
        "sum_res": res["sum_residual_max_abs"],
    }
    print("O consistency diff:", out["consistency_stiefel_vs_direct"], flush=True)

    # ---- consistency: penalty-A O_raw equals direct on A/rho ----
    X, Y = L.penalty_init(3, 3, seed=505, rho_kind="random")
    P, gX, gY, diag = L.penalty_A_obj_grad(X, Y, w_sum=0.0, w_orth=1.0)
    resA = L.eval_A_residuals(diag["A"], diag["rho"], compute_orth_max=True)
    out["consistency_penaltyA_vs_direct"] = {
        "O_raw": float(diag["O_raw"]),
        "O_direct": float(resA["orth_frob_sq_sum_O"]),
        "abs_diff": float(abs(diag["O_raw"] - resA["orth_frob_sq_sum_O"])),
    }
    print("penaltyA O consistency:", out["consistency_penaltyA_vs_direct"], flush=True)


    # ---- gradient check: general-K block-frame Fo objective ----
    for K in (1, 3):
        r, m = 3, 3
        Q = L.blockframe_init(m, K, r, seed=600 + K)
        th = np.array([0.15, -0.25, 0.2])
        Fo0, gQ, gth_b, diag_b = L.blockframe_Fo_grad(Q, th)

        def fQ(QQ):
            return L.blockframe_Fo_grad(QQ, th)[0]

        def fT(tt):
            return L.blockframe_Fo_grad(Q, tt)[0]

        rowsQ = fd_check(fQ, Q, gQ, n=4, t=1e-6, seed=61 + K)
        rowsTb = fd_check(fT, th, gth_b, n=3, t=1e-6, seed=62 + K)
        out[f"grad_blockframe_K{K}_Q"] = rowsQ
        out[f"grad_blockframe_K{K}_theta"] = rowsTb
        print(f"blockframe K={K} grad Q max rel err:",
              max(x["rel_err"] for x in rowsQ),
              "theta:", max(x["rel_err"] for x in rowsTb), flush=True)

    # ---- classical m=10 Fo must vanish for K=1 and K=r ----
    cl_bf = []
    for r in range(3, 9):
        for K in sorted(set([1, min(2, r), r])):
            Q, th = L.blockframe_classical_init(r, K=K)
            Fo, _, _, _ = L.blockframe_Fo_grad(Q, th)
            cl_bf.append({"r": r, "K": K, "Fo": float(Fo)})
            print(f"classical block-frame r={r} K={K}: Fo={Fo:.3e}", flush=True)
    out["classical_m10_blockframe"] = cl_bf

    # ---- compare block-frame Fo with an independent direct W*W calculation ----
    r, m, K = 3, 3, 2
    Q = L.blockframe_init(m, K, r, seed=909)
    th = np.array([0.1, 0.3, -0.2])
    Fo, _, _, diag = L.blockframe_Fo_grad(Q, th)
    lam = L.softmax(th)
    W = Q * np.sqrt(lam)[None, None, None, :]  # lead: W_i = Q_i diag(lam), lam=sqrt(lambda)
    # direct Fo = 2 sum_{i<j} sum_{u,v:M=1} ||W_i^u (W_j^v)^*||_F^2
    Fo_direct = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            for u in range(L.NV):
                for v in range(L.NV):
                    if L.M[u, v] > 0:
                        Z = W[i, u] @ W[j, v].conj().T
                        Fo_direct += 2.0 * float(np.sum(np.abs(Z) ** 2))
    out["consistency_blockframe_Fo_vs_direct"] = {
        "Fo": float(Fo), "Fo_direct": float(Fo_direct),
        "abs_diff": float(abs(Fo - Fo_direct)),
    }
    print("blockframe Fo direct diff:", out["consistency_blockframe_Fo_vs_direct"], flush=True)

    out["elapsed_sec"] = float(time.time() - t0)
    L.write_json(OUT / "calibration.json", out)
    ok = True
    checks = []
    for r in range(3, 9):
        rec = cal[r - 3]
        c = (rec["res_A"]["sum_residual_max_abs"] < 1e-12 and
             rec["res_A"]["orth_frob_max"] < 1e-12 and
             rec["common_verify"]["feasible_numeric_1e-12"])
        checks.append(bool(c))
    for name, rows, thresh in [("V", rowsV, 1e-6), ("theta", rowsT, 1e-6),
                                ("X_A", rowsX, 1e-6), ("Y_A", rowsY, 1e-6),
                                ("X_B", rowsXb, 1e-6), ("Y_B", rowsYb, 1e-6)]:
        mx = max(x["rel_err"] for x in rows)
        checks.append(bool(mx < thresh))
    for K in (1, 3):
        checks.append(bool(max(x["rel_err"] for x in out[f"grad_blockframe_K{K}_Q"]) < 1e-6))
        checks.append(bool(max(x["rel_err"] for x in out[f"grad_blockframe_K{K}_theta"]) < 1e-6))
    checks.append(bool(all(c["Fo"] < 1e-24 for c in cl_bf)))
    checks.append(bool(out["consistency_blockframe_Fo_vs_direct"]["abs_diff"] < 1e-12))
    out["all_checks_pass"] = all(checks)
    out["checks"] = checks
    L.write_json(OUT / "calibration.json", out)
    print("all_checks_pass:", all(checks), "elapsed", round(time.time() - t0, 2), flush=True)
    if not all(checks):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
