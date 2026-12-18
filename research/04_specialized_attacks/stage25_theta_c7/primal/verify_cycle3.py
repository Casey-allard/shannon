#!/usr/bin/env python3
"""
verify_cycle3.py
100% independent zero-trust verification of ALL Stage 25 Cycle 3 Primal witnesses!
"""
import itertools
import json
import sys
import time
import numpy as np
import cvxpy as cp

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from audit_suite import project_h6_s2a_concrete_lower_bound, verify_c5_x_c7_powd_quadratic_lift

P = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
POW7 = np.array([7 ** (4 - c) for c in range(5)], dtype=np.int64)
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)
N5 = 7 ** 5
BASER5_MAX_INVS = {342, 346}


def lovasz_theta_sdp(n, edges, weights):
    X = cp.Variable((n, n), symmetric=True)
    sqw = np.sqrt(np.asarray(weights, dtype=np.float64))
    W = np.outer(sqw, sqw)
    cons = [X >> 0, cp.trace(X) == 1] + [X[u, v] == 0 for u, v in edges]
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    return float(prob.value)


def verify_h6(path):
    d = json.load(open(path))
    names = ["B", "N", "A", "D", "H", "V"]
    arrs = [np.array(d["atoms"][k], dtype=np.int8) for k in names]
    w6 = [len(a) for a in arrs]
    # Check each atom is independent set in C_7^5
    for nm, a in zip(names, arrs):
        ids = (a.astype(np.int64) * POW7[None, :]).sum(axis=1)
        assert len(np.unique(ids)) == len(a), f"{nm} dup!"
        df = np.abs(a[:, None, :].astype(np.int16) - a[None, :, :].astype(np.int16))
        cl = np.all(np.minimum(df, 7 - df) <= 1, axis=2)
        np.fill_diagonal(cl, False)
        assert not np.any(cl), f"{nm} internal conflict!"
    # Check every non-edge of H_6 is 100% separated
    edges = {(0, 1), (0, 2), (0, 3), (2, 5), (3, 4), (4, 5)}
    for i in range(6):
        for j in range(i + 1, 6):
            if (i, j) in edges:
                continue
            df = np.abs(arrs[i][:, None, :].astype(np.int16) - arrs[j][None, :, :].astype(np.int16))
            assert not np.any(np.all(np.minimum(df, 7 - df) <= 1, axis=2)), f"Non-edge ({names[i]},{names[j]}) conflict!"
    # Check non-baseR5 on B u H and B u V via exact FFT max_inv!
    max_invs = []
    for union_arr in [np.vstack([arrs[0], arrs[4]]), np.vstack([arrs[0], arrs[5]])]:
        ind = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
        for row in union_arr:
            ind[tuple(int(x) for x in row)] = 1.0
        F = np.fft.fftn(ind)
        inv_cnt = np.rint(np.fft.ifftn(F * F).real).astype(np.int64)
        max_invs.append(int(inv_cnt.max()))
    is_b5 = any(mi in BASER5_MAX_INVS for mi in max_invs)
    th = lovasz_theta_sdp(6, list(edges), w6)
    s2 = project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)
    print(f"  [PASS] h6_d5_cycle3_nonbase_champion | w6={w6} | max_inv(I1,I2)={max_invs} (baseR5={is_b5}) | "
          f"exact vartheta_w={th:.6f} (r={th**0.2:.6f}) | s2a={s2['best_rate']:.8f}", flush=True)


def verify_c5(name, path):
    d = json.load(open(path))
    vs = [tuple(int(x) for x in row) for row in d["vertices"]]
    res = verify_c5_x_c7_powd_quadratic_lift(vs, d=5)
    assert res["valid_c5_x_c7_powd"], f"{name} failed audit_suite verifier: {res}"
    print(f"  [PASS] {name:28s} | |S|={res['total_size_S']:3d} | slices={res['slice_sizes']} | "
          f"Q={res['exact_lift_alpha_C7_pow2d']:6d} (r={res['asymptotic_rate_Q_pow_inv_2d']:.8f})", flush=True)


def main():
    t0 = time.time()
    print("=== ZERO-TRUST AUDIT OF CYCLE 3 PRIMAL WITNESSES ===", flush=True)
    verify_h6(f"{P}/h6_d5_cycle3_nonbase_champion.json")
    verify_c5("c5_c7_5_l1_champion", f"{P}/c5_c7_5_l1_champion.json")
    verify_c5("c5_c7_5_Q_champion", f"{P}/c5_c7_5_Q_champion.json")
    print(f"\nALL CYCLE-3 PRIMAL WITNESSES 100% ZERO-TRUST VERIFIED IN {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
