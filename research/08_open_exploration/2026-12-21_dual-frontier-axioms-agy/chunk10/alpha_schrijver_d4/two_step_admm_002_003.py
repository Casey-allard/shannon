#!/usr/bin/env python3
"""Exact Frobenius-orthogonal ADMM for 2-step Schrijver theta'(C_7^3 \\ (N[0] U N[u]))
on u = (0, 0, 2) and (0, 0, 3) (where Clarabel active-set hit NumericalError at 400-800 cuts),
plus independent dual-UB cross-check on (2, 2, 2) and (3, 3, 3).
"""
from __future__ import annotations

import itertools
import json
import math
import os
import time

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_PATH = os.path.join(BASE_DIR, "two_step_admm_results.json")


def vartheta_cn(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


def pack_sym(M: np.ndarray) -> np.ndarray:
    m = M.shape[0]
    out = np.zeros(m * (m + 1) // 2, dtype=np.float64)
    idx = 0
    rt2 = math.sqrt(2.0)
    for j in range(m):
        for i in range(j + 1):
            out[idx] = M[i, j] if i == j else M[i, j] * rt2
            idx += 1
    return out


def unpack_sym(v: np.ndarray, m: int) -> np.ndarray:
    M = np.zeros((m, m), dtype=np.float64)
    idx = 0
    rt2 = math.sqrt(2.0)
    for j in range(m):
        for i in range(j + 1):
            val = v[idx] if i == j else v[idx] / rt2
            M[i, j] = val
            M[j, i] = val
            idx += 1
    return M


def solve_2step_admm(u: tuple[int, int, int], max_iters: int = 5000, rho: float = 30.0) -> dict:
    """Exact Frobenius-space ADMM on full G_u-symmetrized matrices (blocks U_bi) for
    theta'(C_7^3 \\ (N[0] U N[u])). Because G_u-symmetrization P_sym is orthogonal in F-norm
    and commutes with K_PSD, prox_{tr=1, E=0, NE>=0} is literally closed-form on the m x m matrix!
    """
    t0 = time.time()
    n, d = 7, 3
    z0 = (0, 0, 0)

    def is_e(a, b):
        return a != b and all(min((a[k] - b[k]) % n, (b[k] - a[k]) % n) <= 1 for k in range(d))

    verts = [
        v
        for v in itertools.product(range(n), repeat=d)
        if v != z0 and v != u and not is_e(z0, v) and not is_e(u, v)
    ]
    m = len(verts)
    v_idx = {v: i for i, v in enumerate(verts)}
    va = np.array(verts, dtype=np.int32)
    diff = np.abs(va[:, None, :] - va[None, :, :])
    cdist = np.minimum(diff, n - diff)
    adj = np.all(cdist <= 1, axis=2)
    np.fill_diagonal(adj, False)
    ne_mask = (~adj) & (~np.eye(m, dtype=bool))
    diag_idx = np.arange(m)

    # Symmetry group G_u
    if u in [(3, 3, 3), (2, 2, 2)]:
        s3 = list(itertools.permutations([0, 1, 2]))
        perms = []
        for p in s3:
            for sw in (0, 1):
                perm = []
                for v in verts:
                    w = tuple(v[p[j]] for j in range(3))
                    if sw:
                        w = tuple((u[j] - w[j]) % n for j in range(3))
                    perm.append(v_idx[w])
                perms.append(perm)
    else:
        perms = []
        for s0 in (1, -1):
            for s1 in (1, -1):
                for sw in (0, 1):
                    perms.append(
                        [
                            v_idx[
                                (
                                    ((s0 * v[0]) % n, (s1 * v[1]) % n, (u[2] - v[2]) % n)
                                    if sw
                                    else ((s0 * v[0]) % n, (s1 * v[1]) % n, v[2])
                                )
                            ]
                            for v in verts
                        ]
                    )
    perms_arr = np.array(perms, dtype=np.int32)
    G = perms_arr.shape[0]

    def sym(M: np.ndarray) -> np.ndarray:
        out = np.zeros_like(M)
        for g in range(G):
            p = perms_arr[g]
            out += M[np.ix_(p, p)]
        out *= 1.0 / G
        return 0.5 * (out + out.T)

    # m <= 298! Full 298x298 numpy eigh takes ~3 ms!
    # Wait: even faster, exact Frobenius-space ADMM on the 298x298 matrix (symmetrized)!
    # Notice: C = {tr=1, adj=0, ne>=0} is G_u-invariant, K_PSD is G_u-invariant, J is G_u-invariant!
    # So starting at G_u-invariant matrix stays G_u-invariant forever!
    J = np.ones((m, m), dtype=np.float64)
    Z = np.eye(m, dtype=np.float64) / float(m)
    X = Z.copy()
    W = np.zeros((m, m), dtype=np.float64)
    alpha = 1.6
    best_ub = float("inf")
    best_lb = -float("inf")
    best_it = 0
    best_sum_y = 0.0
    vd = vartheta_cn(7) ** 3

    print(f"=== 2-step ADMM C_7^3 u={u} [m={m}, G={G}, rho={rho}] ===", flush=True)
    hist = []
    for it in range(1, max_iters + 1):
        # X-update: prox_PSD(Z - W + J / rho)
        M_in = Z - W + J / rho
        M_in = 0.5 * (M_in + M_in.T)
        ev, ec = np.linalg.eigh(M_in)
        ev_p = np.maximum(0.0, ev)
        X = (ec * ev_p) @ ec.T
        X = 0.5 * (X + X.T)

        X_hat = alpha * X + (1.0 - alpha) * Z

        # Z-update: exact Frobenius projection onto {tr=1, E=0, NE>=0}
        Z_prev = Z
        Z = X_hat + W
        tr_z = float(np.trace(Z))
        Z[diag_idx, diag_idx] += (1.0 - tr_z) / float(m)
        Z[adj] = 0.0
        Z[ne_mask] = np.maximum(0.0, Z[ne_mask])
        Z = 0.5 * (Z + Z.T)

        W = W + (X_hat - Z)

        if it % 200 == 0 or it == 1:
            # Rigorous dual upper bound from lambda = rho * W (symmetrized)
            lam = sym(rho * W)
            lam_e = np.where(adj, lam, 0.0)
            y_ne = np.where(ne_mask, np.maximum(0.0, -lam), 0.0)
            cert = J - lam_e + y_ne
            cert = 0.5 * (cert + cert.T)
            ub = float(np.linalg.eigvalsh(cert)[-1])
            sum_y = float(np.sum(y_ne))

            # Primal LB from Z
            ez = float(np.linalg.eigvalsh(Z)[0])
            if ez < 0:
                shift = -ez + 1e-12
                lb = (float(np.sum(Z)) + m * shift) / (1.0 + m * shift)
            else:
                lb = float(np.sum(Z))

            tr_x = float(np.trace(X))
            p_val = float(np.sum(X)) / tr_x
            e_res = float(np.max(np.abs(X[adj])))
            min_ne = float(np.min(X[ne_mask]))
            rp = float(np.linalg.norm(X - Z, "fro"))
            rd = float(rho * np.linalg.norm(Z - Z_prev, "fro"))

            if ub < best_ub:
                best_ub = ub
                best_it = it
                best_sum_y = sum_y
            if lb > best_lb:
                best_lb = lb
            gap = best_ub - best_lb
            dt = time.time() - t0
            hist.append(
                {
                    "iter": it,
                    "p_val": p_val,
                    "lb": lb,
                    "ub": ub,
                    "best_lb": best_lb,
                    "best_ub": best_ub,
                    "gap": gap,
                    "e_res": e_res,
                    "min_ne": min_ne,
                    "rp": rp,
                    "rd": rd,
                    "rho": rho,
                    "elapsed_s": round(dt, 2),
                }
            )
            print(
                f"  [it={it:4d}] p={p_val:.6f} LB={best_lb:.6f} UB={best_ub:.6f} gap={gap:.2e} "
                f"e={e_res:.1e} minNE={min_ne:+.1e} rp={rp:.1e} rd={rd:.1e} sumY={sum_y:.1f} rho={rho:.1e} ({dt:.1f}s)",
                flush=True,
            )
            if gap < 1e-4:
                break
            if it >= 200:
                if rp > 10.0 * rd and rho < 1e5:
                    rho *= 2.0
                    W /= 2.0
                elif rd > 10.0 * rp and rho > 1e-1:
                    rho /= 2.0
                    W *= 2.0

    # Also compute exact theta_val from chunk9 / round 0 reference? No, quick record!
    return {
        "u": list(u),
        "n_V2": m,
        "group_order": G,
        "best_lb": best_lb,
        "best_ub": best_ub,
        "best_iter": best_it,
        "gap": best_ub - best_lb,
        "gamma2_prime_ub": (2.0 + best_ub) / vd,
        "gamma2_prime_lb": (2.0 + best_lb) / vd,
        "sum_y_full": best_sum_y,
        "history": hist,
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    res = {}
    for u in [(0, 0, 2), (0, 0, 3), (2, 2, 2), (3, 3, 3)]:
        r = solve_2step_admm(u, max_iters=3600, rho=30.0)
        res[str(list(u))] = r
        print(
            f"  SUMMARY u={u}: LB={r['best_lb']:.6f} UB={r['best_ub']:.6f} gap={r['gap']:.2e} "
            f"gamma2'_UB={r['gamma2_prime_ub']:.6f} ({r['elapsed_s']:.1f}s)",
            flush=True,
        )
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, allow_nan=False)
    print(f"Saved {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
