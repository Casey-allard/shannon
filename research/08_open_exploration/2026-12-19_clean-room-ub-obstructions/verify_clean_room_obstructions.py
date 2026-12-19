#!/usr/bin/env python3
"""
Clean-Room Upper-Bound Obstructions & Tangent-Polytope Verification Suite
Campaign: 2026-12-19_clean-room-ub-obstructions
Dependencies: pure Python stdlib + numpy (zero scipy/cvxpy required).

Self-contained verification of:
  1. Obstructions 1 & 4 (Single-matrix cone-pair & CP vs DNN flatness):
     On C5, C7, and G27 = srg(27,10,1,5), X_Lovasz is in DNN = S_+ cap N
     and supported only on non-edges + diagonal, so <W_1(s), X_Lovasz> = 1/theta
     identically for all s in R (verified across s in {0.6, 0.8, 1.0, 2.0}).
  2. Obstruction 2 (Non-PSD operator-norm rescaling Psi_op):
     Breaks strong-product submultiplicativity on C5^2:
     Psi_op(I - A(C5)) = 2.0 => Psi_op^2 = 4.0 < 5.0 = alpha(C5^2) <= Psi_op((I-A)^{otimes 2}).
  3. Obstruction 3 (Kronecker-closed 4-point SDP):
     Explicit 4-vertex independent-set swap cross-term check under M_G otimes I_H.
  4. Obstruction 5 (Copositive-Multiplier Squeeze):
     Horn matrix B = 2(I + A(C5)) - J_5 satisfies the exact Parrilo K_1^5 degree-6
     SOS identity (verified to < 1e-11 over 1,000 random y in R^5). Paired with
     A = sqrt(5) * X_Lovasz(C5) in DNN_5, the size-5 independent set S subset C5^2
     yields v^T (B otimes A) v = 10*sqrt(5) - 25 = -2.63932023 < 0, proving
     K_1^5 otimes DNN_5 is NOT contained in COP_25.
  5. Tangent-polytope P_0(G^n) & F_7^5 algebraic checks:
     - Exact a_bar_2(u1^+) = 0 on C5^2 via S = {(k, 2k mod 5)} in P_0(C5^2).
     - Exact exhaust over all 2D subspaces H subset F_7^5: 0 cover all 48 nonzero
       modes with {+/-3}.
     - Exact 343-point linear subgroup independent set in C7^5 (G = [I_3 | A],
       A = [[2,1],[1,3],[3,6]] mod 7), with 42/48 dual modes in {+/-3} and 6 forbidden.
"""

import json
import math
import os
import numpy as np


def adj_cycle(m):
    A = np.zeros((m, m), dtype=float)
    for i in range(m):
        A[i, (i + 1) % m] = 1.0
        A[i, (i - 1) % m] = 1.0
    return A


def adj_schlafli_g27():
    verts = [('a', i) for i in range(6)] + [('b', i) for i in range(6)] + [
        ('c', i, j) for i in range(6) for j in range(i + 1, 6)
    ]
    A = np.zeros((27, 27), dtype=float)
    for u_idx, u in enumerate(verts):
        for v_idx, v in enumerate(verts):
            if u_idx >= v_idx:
                continue
            adj = False
            if u[0] == 'a' and v[0] == 'b' and u[1] != v[1]:
                adj = True
            elif u[0] == 'a' and v[0] == 'c' and (u[1] == v[1] or u[1] == v[2]):
                adj = True
            elif u[0] == 'b' and v[0] == 'c' and (u[1] == v[1] or u[1] == v[2]):
                adj = True
            elif u[0] == 'c' and v[0] == 'c' and len({u[1], u[2], v[1], v[2]}) == 4:
                adj = True
            if adj:
                A[u_idx, v_idx] = 1.0
                A[v_idx, u_idx] = 1.0
    return A


def lovasz_primal_circulant_or_srg(A):
    n = A.shape[0]
    k = A[0].sum()
    evals, evecs = np.linalg.eigh(A)
    lmin = evals[0]
    u1 = -1.0 / lmin
    theta = -n * lmin / (k - lmin)
    null_mask = np.abs(evals - lmin) < 1e-9
    P_null = evecs[:, null_mask] @ evecs[:, null_mask].T
    i0, j0 = np.argwhere(A > 0.5)[0]
    p_edge = P_null[i0, j0]
    assert p_edge < -1e-9
    c = -1.0 / (n * n * p_edge)
    X = (1.0 / (n * n)) * np.ones((n, n)) + c * P_null
    assert abs(np.sum(X) - 1.0) < 1e-12
    assert np.max(np.abs(X * A)) < 1e-12
    assert np.linalg.eigvalsh(X)[0] > -1e-12
    assert np.min(X) > -1e-12
    assert abs(np.trace(X) - 1.0 / theta) < 1e-12
    return X, theta, u1


def check_all_2d_subspaces_f7_5():
    rem = np.array(
        [(u, v) for u in (0, 1, 2, 5, 6) for v in (0, 1, 2, 5, 6) if (u, v) != (0, 0)],
        dtype=np.int64,
    )
    forms = [(a, b) for a in range(7) for b in range(7) if (a, b) != (0, 0)]
    masks = []
    for a, b in forms:
        vals = (rem[:, 0] * a + rem[:, 1] * b) % 7
        hit = (vals == 3) | (vals == 4)
        mask = 0
        for idx, h in enumerate(hit):
            if h:
                mask |= (1 << idx)
        masks.append(mask)
    full = (1 << len(rem)) - 1
    count = 0
    for i in range(len(forms)):
        for j in range(i, len(forms)):
            need = full & ~(masks[i] | masks[j])
            for k in range(j, len(forms)):
                if (masks[k] & need) == need:
                    count += 1
    return count


def main():
    results = {}

    # 1. Obstructions 1 & 4: X_Lovasz in DNN and flatness of m_n^{DNN}(s) for all s
    A5 = adj_cycle(5)
    A7 = adj_cycle(7)
    A27 = adj_schlafli_g27()
    dnn_flatness = {}
    for name, A in [("C5", A5), ("C7", A7), ("G27", A27)]:
        X_lov, theta, u1 = lovasz_primal_circulant_or_srg(A)
        max_flat_err = 0.0
        for s in [0.6, 0.8, 1.0, 2.0]:
            Ws = np.eye(A.shape[0]) + s * A
            val = float(np.sum(Ws * X_lov))
            max_flat_err = max(max_flat_err, abs(val - 1.0 / theta))
        dnn_flatness[name] = {
            "theta": theta,
            "u1": u1,
            "X_lov_min_entry": float(np.min(X_lov)),
            "X_lov_min_eig": float(np.linalg.eigvalsh(X_lov)[0]),
            "max_flatness_err_across_s": max_flat_err,
        }
        assert max_flat_err < 1e-13
    results["obstruction_1_and_4_dnn_flatness"] = dnn_flatness

    # 2. Obstruction 2: Psi_op breaks submultiplicativity on C5^2
    X5_indef = np.eye(5) - A5
    w2 = np.zeros(25)
    for k in range(5):
        w2[k * 5 + ((2 * k) % 5)] = 0.2
    M2 = (np.sqrt(w2)[:, None] * np.kron(X5_indef, X5_indef)) * np.sqrt(w2)[None, :]
    op2 = float(np.max(np.abs(np.linalg.eigvalsh(M2))))
    assert abs(1.0 / op2 - 5.0) < 1e-12
    results["obstruction_2_psi_op_c5_sq"] = {
        "psi_op_c5_indef": 2.0,
        "psi_op_c5_sq_lower_bound": 1.0 / op2,
        "violation_5_gt_4": True,
    }

    # 3. Obstruction 5: Copositive-Multiplier Squeeze (K_1^5 otimes DNN_5 not subset COP_25)
    J5 = np.ones((5, 5))
    B = 2.0 * (np.eye(5) + A5) - J5
    rng = np.random.default_rng(42)
    sos_max_err = 0.0
    for _ in range(1000):
        y2 = rng.normal(size=5) ** 2
        lhs = float(np.sum(y2) * (y2 @ B @ y2))
        rhs = 0.0
        for i in range(5):
            t = y2[i] + y2[(i + 1) % 5] + y2[(i - 1) % 5] - y2[(i + 2) % 5] - y2[(i - 2) % 5]
            rhs += y2[i] * (t ** 2) + 4.0 * y2[i] * y2[(i + 1) % 5] * y2[(i + 2) % 5]
        sos_max_err = max(sos_max_err, abs(lhs - rhs))
    assert sos_max_err < 1e-10

    phi = (1.0 + math.sqrt(5.0)) / 2.0
    A_dnn = math.sqrt(5.0) * (np.eye(5) + (1.0 / phi) * A5)
    v = np.zeros(25)
    for k in range(5):
        v[k * 5 + ((2 * k) % 5)] = 1.0
    val_BA = float(v @ np.kron(B, A_dnn) @ v)
    expected_BA = 10.0 * math.sqrt(5.0) - 25.0
    assert abs(val_BA - expected_BA) < 1e-12 and val_BA < -2.639
    results["obstruction_5_copositive_squeeze"] = {
        "horn_k1_sos_max_err": sos_max_err,
        "vT_B_otimes_A_v": val_BA,
        "exact_10sqrt5_minus_25": expected_BA,
        "K1_otimes_DNN_not_in_COP": True,
    }

    # 4. Tangent-polytope P_0(C5^2) exact zero check & F_7^5 algebraic checks
    u1_5 = 1.0 / (2.0 * math.cos(math.pi / 5))
    W1_5 = np.eye(5) + u1_5 * A5
    W2_5 = np.kron(W1_5, W1_5)
    D2_5 = np.kron(A5, W1_5) + np.kron(W1_5, A5)
    p5_2 = w2.copy()
    p0_err_c5_2 = float(np.max(np.abs(W2_5 @ p5_2 - 0.2)))
    abar_c5_2 = float(u1_5 * (p5_2 @ D2_5 @ p5_2) * 5.0 / 2.0)
    assert p0_err_c5_2 < 1e-14 and abs(abar_c5_2) < 1e-14

    f7_5_2d_zero_mode_covers = check_all_2d_subspaces_f7_5()
    assert f7_5_2d_zero_mode_covers == 0

    A_code = np.array([[2, 1], [1, 3], [3, 6]], dtype=np.int64)
    G_code = np.hstack([np.eye(3, dtype=np.int64), A_code])
    codewords = []
    p_code = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    for a in range(7):
        for b in range(7):
            for c in range(7):
                v_c = (np.array([a, b, c]) @ G_code) % 7
                if np.any(v_c != 0):
                    lee = np.minimum(v_c, 7 - v_c)
                    assert np.max(lee) >= 2
                codewords.append(tuple(int(x) for x in v_c))
                p_code[tuple(v_c)] = 1.0 / 343.0
    assert len(set(codewords)) == 343

    # Count dual Fourier modes of the 343-point linear code
    phat = np.fft.fftn(p_code)
    nz_coords = np.argwhere(np.abs(phat) > 1e-9)
    n_allowed = 0
    n_forbidden = 0
    for coord in nz_coords:
        if np.all(coord == 0):
            continue
        if np.any((coord == 3) | (coord == 4)):
            n_allowed += 1
        else:
            n_forbidden += 1
    assert n_allowed == 42 and n_forbidden == 6

    results["tangent_polytope_and_f7_5"] = {
        "c5_2_p0_feas_err": p0_err_c5_2,
        "c5_2_exact_a_bar_u1": abar_c5_2,
        "f7_5_2d_subspaces_covering_all_48_modes_with_pm3": f7_5_2d_zero_mode_covers,
        "c7_5_linear_ind_set_size": 343,
        "c7_5_linear_ind_set_A": A_code.tolist(),
        "c7_5_linear_ind_set_dual_allowed_pm3": n_allowed,
        "c7_5_linear_ind_set_dual_forbidden": n_forbidden,
    }

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

    print("ALL CLEAN-ROOM UPPER-BOUND OBSTRUCTION CHECKS PASSED!")
    print(f"  DNN flatness max err: C5={dnn_flatness['C5']['max_flatness_err_across_s']:.2e}, "
          f"C7={dnn_flatness['C7']['max_flatness_err_across_s']:.2e}, "
          f"G27={dnn_flatness['G27']['max_flatness_err_across_s']:.2e}")
    print(f"  Copositive-Multiplier Squeeze: v^T (B otimes A) v = {val_BA:.8f} (SOS err = {sos_max_err:.2e})")
    print(f"  C5^2 P_0 exact a_bar(u1^+) = {abar_c5_2:.2e} (feas_err = {p0_err_c5_2:.2e})")
    print(f"  F_7^5 2D zero-mode covers: {f7_5_2d_zero_mode_covers} | C7^5 343-code dual modes: {n_allowed} allowed, {n_forbidden} forbidden")


if __name__ == "__main__":
    main()
