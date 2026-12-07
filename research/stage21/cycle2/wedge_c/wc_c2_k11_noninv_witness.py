#!/usr/bin/env python3
"""Stage 21 Cycle 2 Wedge C (C2-1):
1) Save exact integer svc witnesses for K_{11/3}^2 (proving svc(K_{11/3}^2) <= 11 < 12 = svc_inv!)
   and test annealed L-BFGS down to k = 10, 9, 8!
2) Test non-invariant svc on K_{11/3} x C_7^c (77v, where svc_inv = 10 > 8!) at k = 8, 9, 10!
"""
import json, os, time
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))


def circ(p, q):
    A = np.zeros((p, p), dtype=bool)
    for i in range(p):
        for j in range(p):
            d = (i - j) % p
            if q <= d <= p - q:
                A[i, j] = True
    return A


def strong(A, B):
    C = np.kron(A | np.eye(len(A), dtype=bool), B | np.eye(len(B), dtype=bool)).astype(bool)
    np.fill_diagonal(C, False)
    return C


def solve_svc(name, A, k, restarts=15, seed=0, init_U=None, margins=(0.02, 0.005, 0.001)):
    n = len(A)
    E = np.array([(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]])
    rng = np.random.default_rng(seed)
    best = (1.0, None)
    for r in range(restarts):
        if r == 0 and init_U is not None:
            # Project init_U (n x k_old) to k dims via top-k SVD + tiny noise
            u, s, vt = np.linalg.svd(init_U, full_matrices=False)
            x0 = (u[:, :k] * s[:k] + rng.normal(0, 0.05, (n, k))).ravel()
        else:
            x0 = rng.standard_normal(n * k)
        cur = x0
        for mg in margins:
            def f(xflat):
                X = xflat.reshape(n, k)
                nr = np.linalg.norm(X, axis=1) + 1e-12
                U = X / nr[:, None]
                c = np.einsum("ij,ij->i", U[E[:, 0]], U[E[:, 1]])
                h = np.maximum(c + mg, 0.0)
                GU = np.zeros_like(U)
                np.add.at(GU, E[:, 0], 2 * h[:, None] * U[E[:, 1]])
                np.add.at(GU, E[:, 1], 2 * h[:, None] * U[E[:, 0]])
                GX = (GU - np.einsum("ij,ij->i", GU, U)[:, None] * U) / nr[:, None]
                return float(np.sum(h * h)), GX.ravel()
            res = minimize(f, cur, jac=True, method="L-BFGS-B", options={"maxiter": 2500, "gtol": 1e-12, "ftol": 1e-15})
            cur = res.x
            X = cur.reshape(n, k); U = X / np.linalg.norm(X, axis=1)[:, None]
            mx = float(np.max(np.einsum("ij,ij->i", U[E[:, 0]], U[E[:, 1]])))
            if mx < best[0]:
                best = (mx, U)
            if mx < -1e-5:
                break
        if best[0] < -1e-5:
            break
    mx, U = best
    Z = None
    worst_int = None
    if mx < 0:
        Z = np.rint(U * 10**6).astype(int)
        if np.all(np.any(Z != 0, axis=1)):
            worst_int = int(np.max(np.einsum("ij,ij->i", Z[E[:, 0]], Z[E[:, 1]])))
            if worst_int >= 0:
                Z = None
    print(f"{name} k={k}: best max-cos={mx:.6f}, exact_int={'YES ('+str(worst_int)+')' if Z is not None else 'no'}", flush=True)
    return mx, U, Z, worst_int


def main():
    K11 = circ(11, 3)
    C7c = circ(7, 2)
    # 1) K_{11/3} x C_7^c (77v, svc_inv = 10)
    A_mix = strong(K11, C7c)
    last_U = None
    for k in (10, 9, 8):
        mx, U, Z, wi = solve_svc("K11_3xC7c", A_mix, k, restarts=15, seed=20 + k, init_U=last_U)
        if Z is not None:
            last_U = U
            json.dump({"graph": "K_11/3 x C_7^c", "n": len(A_mix), "k": k, "max_edge_ip_int": wi,
                       "vectors_int": Z.tolist()},
                      open(os.path.join(HERE, f"wc_c2_svc_K11_3xC7c_k{k}.json"), "w"))
    # 2) K_{11/3}^2 (121v, exact svc_inv = 12!)
    A_sq = strong(K11, K11)
    last_U = None
    for k in (11, 10, 9, 8):
        mx, U, Z, wi = solve_svc("K11_3^2", A_sq, k, restarts=12, seed=50 + k, init_U=last_U)
        if Z is not None:
            last_U = U
            json.dump({"graph": "K_11/3^2", "n": len(A_sq), "k": k, "max_edge_ip_int": wi,
                       "vectors_int": Z.tolist()},
                      open(os.path.join(HERE, f"wc_c2_svc_K11_3_sq_k{k}.json"), "w"))


if __name__ == "__main__":
    main()
