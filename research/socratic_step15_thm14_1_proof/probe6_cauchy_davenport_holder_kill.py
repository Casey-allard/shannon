r"""Step 15 — Probe 6: Exact 1-Block Cauchy-Davenport + Holder Kill Test for
Open Lemma T4-DenseV (M = M_{H_5}^{oplus t} + U V^T)!

For every direction v in P^1(F_7), optimizes a 1-block Bochner-positive nonnegative function
psi >= 0 on F_7^2 with hat_psi >= 0, hat_psi(0) = 1, psi|_{Z(M_H5)} = 0, to minimize:
  J_q(v) := sum_{w in Sigma_1(v)} (49 * psi(w))^q
and compares J_q(v)^(1/q) * ||g_3||_p^{1/t} (via exact Hausdorff-Young / Parseval bound on ||g_3||_p)
directly against F_0^2 = 2.47249374!
Also tests 2-block (M_H5^{oplus 2}) if needed and checks exact 1-block feasibility!
"""

from __future__ import annotations

import math
from itertools import product

import cvxpy as cp
import numpy as np

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR7 = 1.0 + 2.0 * BETA0
F0 = 7.0 / (VBAR7 * VBAR7)
F0_2 = F0 * F0
U1 = (1.0 + 2.0 * BETA0 * math.cos(2.0 * math.pi / 7.0)) / VBAR7
U2 = (1.0 + 2.0 * BETA0 * math.cos(4.0 * math.pi / 7.0)) / VBAR7
H7_HAT = np.array([VBAR7, VBAR7 * U1, VBAR7 * U2, 0.0, 0.0, VBAR7 * U2, VBAR7 * U1], dtype=np.float64)
M3_PER_T = 2.0 * math.log(F0) / math.log(VBAR7)  # 2 * 0.606194 = 1.212388


def g3_lp_bound_per_t(p: float) -> float:
    """Exact upper bound on (sum_z g_3(z)^p)^(1/p) per block t at rate th7 (m3 = 1.212388 * t):
    1) Since 0 <= g_3(z) <= 1 everywhere, for p >= 2: sum g_3^p <= sum g_3^2 = 1.615956^m3 => ()^(1/p) <= 1.615956^(m3/p).
    2) Hausdorff-Young for p >= 2 (q = p/(p-1) <= 2):
         ||g_3||_p <= 7^{-2t/q} * ||hat_g3||_q  (Wait: DFT normalization!
         g(z) = (1/N) sum_xi hat_g(xi) chi_xi(z) => ||g||_p <= N^{-(1 - 1/p)} * ||hat_g||_q = N^{-1/q} * ||hat_g||_q!
         Wait: check p=2, q=2: ||g||_2 = N^{-1/2} ||hat_g||_2. Exact!
         Check p=inf, q=1: ||g||_inf <= N^{-1} ||hat_g||_1 = g(0) = 1. Exact!
         Here ||hat_g3||_q^q = 7^{2t - m3} * (sum_c hat_h7(c)^q)^m3!
         So ||g_3||_p <= (7^{2t})^{-1/q} * 7^{(2t - m3)/q} * (sum_c hat_h7(c)^q)^{m3/q}
                      = ( (1/7) * sum_c hat_h7(c)^q )^{m3 / q}!!
       WAIT A SECOND! That's SO CLEAN AND 100% EXACT!)
    3) Also check p <= 2 via interpolation between p=1 (||g_3||_1 = vbar^m3 = F_0^{2t}) and p=2 (||g_3||_2 = 1.615956^{m3/2}):
       For 1 <= p <= 2: theta = (2 - p)/p => ||g_3||_p^p <= ||g_3||_1^{2 - p} * ||g_3||_2^{2(p - 1)}!
    """
    if p == float("inf"):
        return 1.0
    if p >= 2.0:
        q = p / (p - 1.0)
        # Bound A: Hausdorff-Young
        hy_base = (float(np.sum(H7_HAT**q)) / 7.0) ** (1.0 / q)
        b_hy = hy_base**M3_PER_T
        # Bound B: g_3 <= 1 => sum g_3^p <= sum g_3^2
        l2_base = (float(np.sum(H7_HAT**2)) / 7.0) ** (1.0 / p)
        b_l2 = l2_base**M3_PER_T
        return min(b_hy, b_l2)
    else:
        # 1 <= p < 2: log-convexity of L^p between p=1 and p=2
        l1 = F0_2
        l2 = ((float(np.sum(H7_HAT**2)) / 7.0) ** 0.5) ** M3_PER_T
        # ||g||_p <= ||g||_1^(2/p - 1) * ||g||_2^(2 - 2/p)
        return (l1 ** (2.0 / p - 1.0)) * (l2 ** (2.0 - 2.0 / p))


def main():
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    coords = np.array(list(product(range(Q), repeat=2)), dtype=np.int64)
    pows = np.array([Q, 1], dtype=np.int64)

    preim = {}
    for ab in product([-1, 0, 1], repeat=4):
        a = np.array(ab[:2], dtype=np.int64)
        b = np.array(ab[2:], dtype=np.int64)
        z = tuple(int(x) for x in (a + M_H5 @ b) % Q)
        preim.setdefault(z, []).append(b)

    Z_idx = [i for i in range(49) if tuple(coords[i].tolist()) not in preim]
    # 2D DFT matrix (real even part, since we can restrict to even psi(z) = psi(-z))
    cos_mat = np.cos(2.0 * math.pi * ((coords @ coords.T) % Q) / Q)  # (49, 49): hat_psi = cos_mat @ psi

    print(f"Target F_0^2 = {F0_2:.6f} (m3/t = {M3_PER_T:.6f})")
    print("Exact ||g_3||_p per-t upper bounds (Hausdorff-Young):")
    for p in [1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0, float("inf")]:
        print(f"  p={p:5}: ||g_3||_p^(1/t) <= {g3_lp_bound_per_t(p):.6f}")

    # Test ALL 8 directions v in P^1(F_7) across q in [1, 1.25, 1.5, 2, 3, 4, inf]!
    dirs = [(1, 3), (1, 4), (1, 5), (1, 6), (1, 0), (0, 1), (1, 1), (1, 2)]
    print("\n=== 1-BLOCK BOCHNER-POSITIVE OPTIMUM J_q(v)^(1/q) * ||g_3||_p^(1/t) VS F_0^2 = 2.472494 ===")
    for v in dirs:
        va = np.array(v, dtype=np.int64)
        sig1_idx = []
        for i in range(49):
            zt = tuple(coords[i].tolist())
            if zt in preim:
                vals = set(int((va @ b) % Q) for b in preim[zt])
                if len(vals) == 1:
                    sig1_idx.append(i)
        # Variables: f = 49 * psi >= 0 (size 49), sum(f) = 49 (so hat_psi(0) = 1),
        # cos_mat @ f >= 0 (hat_psi >= 0 everywhere!), f[Z_idx] == 0!
        best_prod = 1e9
        best_info = None
        row_str = []
        for q in [1.0, 1.25, 1.5, 2.0, 3.0, 4.0, 6.0]:
            p = float("inf") if q == 1.0 else q / (q - 1.0)
            g_bd = g3_lp_bound_per_t(p)
            f_var = cp.Variable(49, nonneg=True)
            cons = [
                cp.sum(f_var) == 49.0,
                cos_mat @ f_var >= 0.0,
                f_var[Z_idx] == 0.0,
            ]
            # Even symmetry f(z) = f(-z)
            neg_idx = ((-coords) % Q) @ pows
            cons.append(f_var == f_var[neg_idx])
            obj = cp.Minimize(cp.pnorm(f_var[sig1_idx], q))
            prob = cp.Problem(obj, cons)
            prob.solve(solver=cp.CLARABEL)
            j_norm = float(prob.value)
            prod_val = j_norm * g_bd
            row_str.append(f"q={q:4.2f}:{j_norm:.3f}*{g_bd:.3f}={prod_val:.4f}")
            if prod_val < best_prod:
                best_prod = prod_val
                best_info = (q, p, j_norm, g_bd, f_var.value.copy())
        # Also test q = inf (p = 1)!
        f_var = cp.Variable(49, nonneg=True)
        neg_idx = ((-coords) % Q) @ pows
        prob = cp.Problem(
            cp.Minimize(cp.max(f_var[sig1_idx])),
            [cp.sum(f_var) == 49.0, cos_mat @ f_var >= 0.0, f_var[Z_idx] == 0.0, f_var == f_var[neg_idx]],
        )
        prob.solve(solver=cp.CLARABEL)
        j_inf = float(prob.value)
        prod_inf = j_inf * F0_2
        status = "KILL!! < F0^2!" if best_prod < F0_2 else "above F0^2"
        print(f"  v={v} (|Sig1|={len(sig1_idx):2d}): BEST={best_prod:.5f} (q={best_info[0]}) [{status}] | q=inf:{j_inf:.3f}*F0^2={prod_inf:.4f}")
        print(f"     {' | '.join(row_str[:4])}")
        print(f"     {' | '.join(row_str[4:])}")
        # Print f(0) and min/max on Sig1 for best q!
        fv = best_info[4]
        print(f"     best psi: 49*psi(0)={fv[0]:.5f}, sum_Sig1={np.sum(fv[sig1_idx]):.5f}, max_Sig1={np.max(fv[sig1_idx]):.5f}, #Sig1>1e-4={int(np.sum(fv[sig1_idx]>1e-4))}")


if __name__ == "__main__":
    main()
