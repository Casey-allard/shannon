#!/usr/bin/env python3
r"""Fast sweep of compact m-parameter S_3 x B_d symmetric kernels B(i, j, k)
with exact linear marginal solve P_3(i, j, k) = B(i, j, k) * (a_i + a_j + a_k)
(or Sinkhorn-scaled B) on d = 4, 5, 6, 7!"""
import json
import math
import time
from fractions import Fraction
import numpy as np

from wc_s23_p1_all_d_ge4_p3_certs import (
    CERT_PATH, build_orbit_grid_and_T, qc_float, qc_pow, qc_sub, THETA_QC
)


def test_dim(d, cert_data, c_f):
    print(f"\n================ KERNEL SWEEP d = {d} ================", flush=True)
    orbs, reps, orb_sizes, orb_grid, T = build_orbit_grid_and_T(d)
    m = len(orbs)
    dim_rec = cert_data["dims"][f"d={d}"]
    q_qc = [tuple(Fraction(x) for x in dim_rec["q_exact_qc"][str(o)]) for o in orbs]
    q = np.array([qc_float(a, c_f) for a in q_qc], dtype=np.float64)
    th_m2 = qc_float(qc_sub(qc_pow(THETA_QC, d), (Fraction(2), Fraction(0), Fraction(0))), c_f)
    rhs = th_m2 * q
    T_f = T.astype(np.float64)
    axes = tuple(range(d))

    # Also compute exact 2-pt max_clq(q_d) for reference!
    val_q = np.zeros(orb_grid.shape, dtype=np.float64)
    val_q[orb_grid >= 0] = q[orb_grid[orb_grid >= 0]]
    bs_q = val_q
    for ax in range(d):
        bs_q = bs_q + np.roll(bs_q, shift=-1, axis=ax)
    print(f"  [d={d}] 2-pt max_clq(q_d) = {bs_q.max():.6f}, q in [{q.min():.5f}, {q.max():.5f}]", flush=True)

    # Precompute index grids
    qi = q[:, None, None]
    qj = q[None, :, None]
    qk = q[None, None, :]

    def eval_kernel(name, K, do_sinkhorn=True):
        # Optional 3-way Sinkhorn scaling lam_i lam_j lam_k * K[i,j,k]
        if do_sinkhorn:
            lam = np.ones(m, dtype=np.float64)
            TK = T_f * K
            for _ in range(100):
                S = np.einsum("ijk,j,k->i", TK, lam, lam)
                lam *= np.power(rhs / (lam * S), 0.35)
            # Check exact linear solve with a_i + a_j + a_k around 1/3
            W = K * lam[:, None, None] * lam[None, :, None] * lam[None, None, :]
        else:
            W = K.copy()
        TW = T_f * W
        M = 2.0 * TW.sum(axis=2)
        M[np.arange(m), np.arange(m)] += TW.sum(axis=(1, 2))
        a = np.linalg.solve(M, rhs)
        if a.min() <= 0:
            print(f"  [{name:28s}] a_min={a.min():.5f} <= 0 (INFEAS)", flush=True)
            return
        P = W * (a[:, None, None] + a[None, :, None] + a[None, None, :])
        # Check exact max 2^d-clique over ALL m * 7^d cliques!
        max_clq = 0.0
        worst_i = -1
        for i, rep in enumerate(reps):
            diff_grid = np.roll(orb_grid, shift=rep, axis=axes)
            valid = (orb_grid >= 0) & (diff_grid >= 0)
            val = np.zeros(orb_grid.shape, dtype=np.float64)
            val[valid] = P[i, orb_grid[valid], diff_grid[valid]] / q[i]
            bs = val
            for ax in range(d):
                bs = bs + np.roll(bs, shift=-1, axis=ax)
            mx = float(bs.max())
            if mx > max_clq:
                max_clq = mx
                worst_i = i
        p3_q = float(np.max(P / q[:, None, None]))
        tag = " <<< PASS < 1.0 !!!" if max_clq < 1.0 else ""
        print(f"  [{name:28s}] max_clq={max_clq:.6f} (orb {orbs[worst_i]}) | a in [{a.min():.4f},{a.max():.4f}] | max(P3/q)={p3_q:.5f}{tag}", flush=True)

    # Kernel 1: min(q_i q_j, q_j q_k, q_k q_i) [NO Sinkhorn]
    K_min2 = np.minimum(np.minimum(qi * qj, qj * qk), qk * qi)
    eval_kernel("min(qi*qj) [pure lin]", K_min2, do_sinkhorn=False)
    eval_kernel("min(qi*qj) [Sinkhorn]", K_min2, do_sinkhorn=True)

    # Kernel 2: Harmonic pair sum 1 / (1/(qi*qj) + 1/(qj*qk) + 1/(qk*qi)) = qi*qj*qk / (qi + qj + qk)
    K_harm = (qi * qj * qk) / (qi + qj + qk)
    eval_kernel("qi*qj*qk/(qi+qj+qk) [lin]", K_harm, do_sinkhorn=False)
    eval_kernel("qi*qj*qk/(qi+qj+qk) [Sink]", K_harm, do_sinkhorn=True)

    # Kernel 3: Power-p harmonic qi*qj*qk / (qi^p + qj^p + qk^p)^(1/p)
    for p in [2.0, 4.0]:
        Kp = (qi * qj * qk) / np.power(qi**p + qj**p + qk**p, 1.0 / p)
        eval_kernel(f"harm_p={p:.0f} [lin]", Kp, do_sinkhorn=False)
        eval_kernel(f"harm_p={p:.0f} [Sink]", Kp, do_sinkhorn=True)

    # Kernel 4: Pure qi*qj*qk [lin only, NO Sinkhorn!]
    K_prod = qi * qj * qk
    eval_kernel("qi*qj*qk [pure lin]", K_prod, do_sinkhorn=False)

    # Kernel 5: (qi*qj*qk)^(1/2) [lin + Sink]
    K_half = np.sqrt(qi * qj * qk)
    eval_kernel("sqrt(qi*qj*qk) [pure lin]", K_half, do_sinkhorn=False)

    # Kernel 6: Additive-product q_i q_j q_k * (1/q_i + 1/q_j + 1/q_k)^(-1) already harm,
    # try weighted: qi*qj*qk / (qi*qj + qj*qk + qk*qi) = 1 / (1/qi + 1/qj + 1/qk) [harmonic mean of q!]
    K_h1 = 1.0 / (1.0 / qi + 1.0 / qj + 1.0 / qk)
    eval_kernel("1/(1/qi+1/qj+1/qk) [lin]", K_h1, do_sinkhorn=False)
    eval_kernel("1/(1/qi+1/qj+1/qk) [Sink]", K_h1, do_sinkhorn=True)

    # Kernel 7: Pairwise geometric: min(qi, qj, qk) * (qi*qj*qk)^(1/3)
    K_mix = np.minimum(np.minimum(qi, qj), qk) * np.power(qi * qj * qk, 1.0 / 3.0)
    eval_kernel("min_q * gmean [lin]", K_mix, do_sinkhorn=False)
    eval_kernel("min_q * gmean [Sink]", K_mix, do_sinkhorn=True)


def main():
    with open(CERT_PATH) as f:
        cert_data = json.load(f)
    c_f = math.cos(math.pi / 7.0)
    for d in [4, 5, 6, 7]:
        test_dim(d, cert_data, c_f)


if __name__ == "__main__":
    main()
