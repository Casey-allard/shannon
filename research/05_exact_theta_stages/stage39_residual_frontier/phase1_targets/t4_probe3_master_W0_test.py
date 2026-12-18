r"""Stage 39 Target 4 Probe 3: Killer Test of Conjectured Master Inequality
    theta(C_7^{2r + m_3}[W_0]) <= 7^r * theta(G(M_0)) * vartheta_7^{m_3}
across:
  (1) ZERO-HOLE M_0 = 2 I_2 (predicts <= 49 * 1.0 * vartheta_7^2 = 539.3389 on ALL B_3!)
  (2) M_0 = M_{H5} (8 holes, predicts <= 49 * vartheta_bar * vartheta_7^2 = 1137.9599 on ALL B_3!)
  (3) M_0 = M_{H5} at m_3 = 3 (predicts <= 343 * vartheta_7^2 = 3775.3721 on ALL B_3!)
  (4) Inspects the EXACT dual support h*(b, c) to extract the all-r analytic proof!
"""

from __future__ import annotations

import itertools
import json
import math
import time
import numpy as np
from scipy.optimize import linprog


def solve_W0_theta_exact(M0: np.ndarray, B3: np.ndarray) -> dict:
    """Exact Lovasz theta of C_7^{2r + m3}[W_0] where W_0 = ker([I_r | M_0 | B_3]) <= F_7^{2r + m3}."""
    r = M0.shape[0]
    m3 = B3.shape[1]
    dimW = r + m3
    N = 7 ** dimW

    tern_r = np.array(list(itertools.product((-1, 0, 1), repeat=r)), dtype=np.int64)
    tern_r_set = set(map(tuple, (tern_r % 7).tolist()))
    tern_w = np.array(list(itertools.product((-1, 0, 1), repeat=dimW)), dtype=np.int64)

    # Edges of C_7^{2r+m3}[W_0]: nonzero (b, c) in {-1,0,1}^{r+m3} with (M0 b + B3 c) mod 7 in {-1,0,1}^r
    edges_pos = []
    seen = set()
    for row in tern_w:
        if not np.any(row):
            continue
        b_v = row[:r]
        c_v = row[r:]
        a_v = (M0 @ b_v + B3 @ c_v) % 7
        if tuple(int(x) for x in a_v) in tern_r_set:
            t = tuple(int(x % 7) for x in row)
            nt = tuple(int((-x) % 7) for x in row)
            if t not in seen:
                edges_pos.append(t)
                seen.add(t)
                seen.add(nt)
    if not edges_pos:
        return {"n_edge_pairs": 0, "theta_W0": float(N), "dual_nnz": 0}

    E_arr = np.array(edges_pos, dtype=np.int64)  # (ne, dimW)
    # Build all 7^{dimW} characters xi
    idx = np.arange(N, dtype=np.int64)
    grid = np.empty((N, dimW), dtype=np.int64)
    tmp = idx.copy()
    for j in range(dimW):
        grid[:, j] = tmp % 7
        tmp //= 7
    # Since h(e) = h(-e), only need half the characters (up to +- sign) for speed!
    C_mat = 2.0 * np.cos(2.0 * math.pi * ((grid @ E_arr.T) % 7) / 7.0)
    c_obj = -2.0 * np.ones(len(edges_pos), dtype=np.float64)
    lp = linprog(c_obj, A_ub=-C_mat, b_ub=np.ones(N, dtype=np.float64), bounds=(None, None), method="highs")
    assert lp.success, f"LP failed: {lp.message}"
    hat_h0 = 1.0 - float(lp.fun)
    h_opt = lp.x
    nz_edges = [(edges_pos[i], round(float(h_opt[i]), 6)) for i in range(len(edges_pos)) if abs(h_opt[i]) > 1e-5]
    return {
        "n_edge_pairs": len(edges_pos),
        "theta_W0": round(N / hat_h0, 6),
        "dual_nnz": len(nz_edges),
        "top_dual_edges": sorted(nz_edges, key=lambda kv: -abs(kv[1]))[:6],
    }


def main():
    t0 = time.perf_counter()
    c1 = math.cos(math.pi / 7.0)
    vartheta_7 = 7.0 * c1 / (1.0 + c1)
    vartheta_bar = 7.0 / vartheta_7
    rng = np.random.default_rng(3943)

    # Test 1: ZERO-HOLE M_0 = 2 I_2 at r=2, m3=2 (predicted <= 49 * 1.0 * vartheta_7^2 = 539.3389)
    M_2I = np.array([[2, 0], [0, 2]], dtype=np.int64)
    pred_2I_m2 = 49.0 * 1.0 * (vartheta_7 ** 2)
    print(f"=== [Test 1] ZERO-HOLE M_0 = 2 I_2 (r=2, m3=2) | Conjectured UB = {pred_2I_m2:.6f} ===")
    t1_res = []
    # Test B3 = [0, 0] (trivial control -> 49 * vartheta_7^2 = 539.3389!), plus 15 non-zero B3 pairs!
    test_B3s = [
        np.array([[0, 0], [0, 0]], dtype=np.int64),
        np.array([[1, 0], [0, 1]], dtype=np.int64),
        np.array([[1, 2], [3, 4]], dtype=np.int64),
        np.array([[3, 1], [2, 3]], dtype=np.int64),
        np.array([[3, 3], [0, 3]], dtype=np.int64),
    ]
    for _ in range(12):
        test_B3s.append(rng.integers(0, 7, size=(2, 2), dtype=np.int64))
    for i, B3 in enumerate(test_B3s):
        res = solve_W0_theta_exact(M_2I, B3)
        t1_res.append({"B3": B3.tolist(), **res})
        if i < 6 or res["theta_W0"] > pred_2I_m2 + 1e-4:
            print(f"  case {i:2d} B3={B3.tolist()}: theta_W0={res['theta_W0']:10.6f} (edges={res['n_edge_pairs']:2d}, nnz={res['dual_nnz']}) top={res['top_dual_edges'][:2]}")
    print(f"  MAX over all 17 B3 on 2 I_2: {max(x['theta_W0'] for x in t1_res):.6f} vs pred {pred_2I_m2:.6f} (EXCEEDS? {max(x['theta_W0'] for x in t1_res) > pred_2I_m2 + 1e-4})")

    # Test 2: M_0 = M_{H5} at r=2, m3=2 (ALL 17 cases + non-hole B3s!)
    M_h5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    pred_h5_m2 = 49.0 * vartheta_bar * (vartheta_7 ** 2)
    print(f"\n=== [Test 2] M_0 = M_H5 (r=2, m3=2) | Conjectured UB = {pred_h5_m2:.6f} ===")
    t2_res = []
    for i, B3 in enumerate(test_B3s):
        res = solve_W0_theta_exact(M_h5, B3)
        t2_res.append({"B3": B3.tolist(), **res})
    print(f"  MIN={min(x['theta_W0'] for x in t2_res):.6f}, MAX={max(x['theta_W0'] for x in t2_res):.6f} vs pred {pred_h5_m2:.6f} (EXCEEDS? {max(x['theta_W0'] for x in t2_res) > pred_h5_m2 + 1e-4})")
    for x in t2_res[:4]:
        print(f"    B3={x['B3']}: theta_W0={x['theta_W0']} edges={x['n_edge_pairs']} top={x['top_dual_edges'][:2]}")

    # Test 3: M_0 = M_{H5} at r=2, m3=3 (7^5 = 16,807v! Conjectured UB = 343 * vartheta_7^2 = 3775.3721 vs vartheta_7^7 = 4424.1490!)
    pred_h5_m3 = 343.0 * (vartheta_7 ** 2)
    print(f"\n=== [Test 3] M_0 = M_H5 (r=2, m3=3, 16807v) | Conjectured UB = {pred_h5_m3:.6f} vs vartheta_7^7 = {vartheta_7**7:.6f} ===")
    # Pick 3 distinct holes [3,1], [3,2], [3,3], plus [3,1],[3,2],[3,4], plus random B3s!
    m3_B3s = [
        np.array([[3, 0, 0], [1, 0, 0]], dtype=np.int64),   # [h1, 0, 0] control
        np.array([[3, 3, 3], [1, 2, 3]], dtype=np.int64),   # 3 distinct holes!
        np.array([[3, 3, 3], [1, 2, 4]], dtype=np.int64),   # 3 distinct holes!
        np.array([[3, 3, 4], [1, 3, 3]], dtype=np.int64),   # 3 holes!
        rng.integers(0, 7, size=(2, 3), dtype=np.int64),
        rng.integers(0, 7, size=(2, 3), dtype=np.int64),
    ]
    t3_res = []
    for i, B3 in enumerate(m3_B3s):
        res = solve_W0_theta_exact(M_h5, B3)
        t3_res.append({"B3": B3.tolist(), **res})
        print(f"  m3 case {i}: B3={B3.tolist()} -> theta_W0={res['theta_W0']:10.6f} (edges={res['n_edge_pairs']:2d}, nnz={res['dual_nnz']})")
    print(f"  MAX over m3=3 on M_H5: {max(x['theta_W0'] for x in t3_res):.6f} vs pred {pred_h5_m3:.6f} (EXCEEDS? {max(x['theta_W0'] for x in t3_res) > pred_h5_m3 + 1e-4})")

    out = {
        "Test1_2I2_m2": {"pred_ub": round(pred_2I_m2, 6), "max_theta": max(x["theta_W0"] for x in t1_res), "cases": t1_res},
        "Test2_MH5_m2": {"pred_ub": round(pred_h5_m2, 6), "max_theta": max(x["theta_W0"] for x in t2_res), "cases": t2_res},
        "Test3_MH5_m3": {"pred_ub": round(pred_h5_m3, 6), "max_theta": max(x["theta_W0"] for x in t3_res), "cases": t3_res},
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/t4_probe3_master_W0_test.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_s']}s.")


if __name__ == "__main__":
    main()
