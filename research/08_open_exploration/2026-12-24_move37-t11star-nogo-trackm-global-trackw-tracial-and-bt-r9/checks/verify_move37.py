#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 37 (37A, 37B, 37C, 37D).

Run locally, single-threaded, zero warnings:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error checks/verify_move37.py
"""
from __future__ import annotations

import itertools
import json
import math
import re
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
CAMP = HERE.parent
REPO = CAMP.parents[2]
GRAPHS_PATH = (
    REPO
    / "research/08_open_exploration/2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz/move26_graphs.json"
)

PASS = 0
FAIL = 0


def check(name: str, ok: bool, detail: str = "") -> None:
    global PASS, FAIL
    if ok:
        PASS += 1
        print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {name}" + (f" ({detail})" if detail else ""))


def parse_trie(txt: str, name: str, dim: int) -> np.ndarray:
    m = re.search(rf"def {name}\s*:\s*Trie7\s+{dim}\s*:=\s*(.*?)(?=\n\n|\n/--|\nprivate |\ndef |\ntheorem )", txt, re.S)
    assert m, f"Missing {name}"
    toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(1))
    pos = 0
    def rd():
        nonlocal pos
        t = toks[pos]; pos += 1
        if t == "(":
            v = rd(); assert toks[pos] == ")"; pos += 1; return v
        if t == ".empty": return None
        if t == ".leaf": return "L"
        if t == ".node": return [rd() for _ in range(7)]
        raise ValueError(t)
    pts = []
    def walk(node, pre):
        if node is None: return
        if node == "L": pts.append(pre); return
        for i, ch in enumerate(node):
            walk(ch, pre + (i,))
    walk(rd(), ())
    return np.array(pts, dtype=np.uint8)


def solve_vt_and_vtp(A: np.ndarray) -> tuple[float, float, np.ndarray]:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0.0)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        p1 = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        p1.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        vt = float(p1.value)
        X0 = 0.5 * (np.asarray(X.value) + np.asarray(X.value).T)
        p2 = cp.Problem(cp.Maximize(cp.sum(X)), cons + [X >= 0])
        p2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        vtp = float(p2.value)
    return vt, vtp, X0


def verify_37a() -> None:
    print("=== Verify 37A (Thm T1-1*-NoGo & H_9^k Primal) ===")
    d = json.loads((CAMP / "move37a_t11star_nogo_and_h9_primal_wick_out.json").read_text())
    graphs = json.loads(GRAPHS_PATH.read_text())
    H9 = np.array(graphs["H_9"], dtype=np.int64)
    vt9, vtp9, X0_9 = solve_vt_and_vtp(H9)
    n9 = d["nogo_results"]["H_9"]
    check("37A H_9 vt match", abs(n9["vt"] - vt9) < 1e-6, f"{n9['vt']:.8f} vs {vt9:.8f}")
    check("37A H_9 vtp match", abs(n9["vtp"] - vtp9) < 1e-6, f"{n9['vtp']:.8f} vs {vtp9:.8f}")

    # Independently solve generalized NoGo SDP on H_9
    J = np.ones((9, 9))
    Y = cp.Variable((9, 9), symmetric=True)
    W = cp.Variable((9, 9), symmetric=True)
    a = cp.Variable((9, 9), symmetric=True)
    R = cp.Variable()
    cons = [Y - J >> 0, W >> 0, a >= 0]
    for i in range(9):
        cons += [a[i, i] == 0, W[i, i] >= Y[i, i], Y[i, i] <= R, W[i, i] + cp.sum(a[i, :]) <= R]
    for i in range(9):
        for j in range(i + 1, 9):
            if H9[i, j]:
                cons += [a[i, j] == 0, Y[i, j] >= 0, W[i, j] >= Y[i, j]]
            else:
                cons += [Y[i, j] == -a[i, j], W[i, j] == 0]
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        pr = cp.Problem(cp.Minimize(R), cons)
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    R_ind = float(pr.value)
    check("37A H_9 NoGo R* == vt(H_9)", abs(R_ind - vt9) < 1e-5, f"R_ind={R_ind:.8f}")
    check("37A H_9 JSON R* == vt(H_9)", abs(n9["R_star_gen_T11star"] - vt9) < 1e-5)

    # Verify Cauchy-Schwarz pairing inequality explicitly on X0_9
    Yv = np.asarray(Y.value); av = np.asarray(a.value)
    lhs = float(np.sum(Yv * X0_9))
    rhs = float(np.sum((np.diag(Yv) + av.sum(axis=1)) * np.diag(X0_9)))
    check("37A CS pairing inequality on X0(H_9)", lhs <= rhs + 1e-7 and n9["cs_holds"], f"lhs={lhs:.6f} <= rhs={rhs:.6f}")

    # Verify H_12b strict overshoot, H_12 & C_7 exact equality
    H12b = np.array(graphs["H_12b"], dtype=np.int64)
    vt12b, _, _ = solve_vt_and_vtp(H12b)
    n12b = d["nogo_results"]["H_12b"]
    check("37A H_12b vt match", abs(n12b["vt"] - vt12b) < 1e-6)
    check("37A H_12b overshoot > vt", n12b["R_star_gen_T11star"] > vt12b + 5e-4, f"diff={n12b['diff_R_vs_vt']:+.6f}")
    check("37A H_12 NoGo R* == vt", abs(d["nogo_results"]["H_12"]["diff_R_vs_vt"]) < 1e-5)
    check("37A C_7 NoGo R* == vt", abs(d["nogo_results"]["C_7"]["diff_R_vs_vt"]) < 1e-5)

    # Verify H_9 O(1/k) collapse curve locks to ~ -0.0229
    dec = {r["k"]: r for r in d["H9_T11star_k_decay"]}
    check("37A H_9 k=50,100,200 O(1/k) lock",
          all(abs(dec[k]["k_times_gap"] - (-0.0229)) < 0.001 for k in (50, 100, 200)),
          f"k*gap = {[round(dec[k]['k_times_gap'], 4) for k in (50, 100, 200)]}")

    # Verify primal H_9^2 M2 feasibility and vtp_2 >= vtp_1
    p9 = d["primal_results"]["H_9"]
    check("37A H_9 vtp_2_rt >= vtp_1", p9["vtp_2_rt"] >= p9["vtp_1"] - 1e-6, f"{p9['vtp_2_rt']:.6f} vs {p9['vtp_1']:.6f}")
    check("37A H_9 M2 valid (PSD, >=0, edge=0)",
          p9["M2_min_eig"] >= -1e-7 and p9["M2_min_entry"] >= -1e-7 and p9["M2_max_edge"] <= 1e-7)
    check("37A H_9 V_raw_ratio <= vtp_1", p9["V_raw_ratio"] <= vtp9 + 1e-6, f"{p9['V_raw_ratio']:.6f}")


def verify_37b() -> None:
    print("=== Verify 37B (Global Track M Psi_{d,k} & Log-Rate) ===")
    d = json.loads((CAMP / "move37b_trackm_global_lograte_wick_out.json").read_text())
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)
    lL7 = np.array([1.0 + 2.0 * u1_7 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    lL7[3] = lL7[4] = 0.0
    lQ7 = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])

    sp_txt = (REPO / "ShannonC7/SmallPowers.lean").read_text()
    lean = {
        2: np.array([(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)], dtype=np.uint8),
        3: parse_trie(sp_txt, "c7Pow3Trie", 3),
        4: parse_trie(sp_txt, "c7Pow4Trie", 4),
        5: np.vstack([np.hstack([np.full((len(sl), 1), i, dtype=np.uint8), sl])
                      for i in range(7) for sl in [parse_trie(sp_txt, f"ps367Slice{i}", 4)]]),
    }
    for dim, pts in lean.items():
        p = np.zeros(7 ** dim)
        idx = np.zeros(len(pts), dtype=np.int64)
        for j in range(dim):
            idx = idx * 7 + pts[:, j].astype(np.int64)
        p[idx] = 1.0 / len(pts)
        pwr = np.abs(np.fft.fftn(p.reshape((7,) * dim))) ** 2
        wL = np.array(1.0)
        for _ in range(dim):
            wL = np.multiply.outer(wL, lL7)
        wL *= (vt_7 / 7.0) ** dim
        fL = float(np.sum(wL * pwr))
        check(f"37B Lean C7^{dim} I_{len(pts)} fL == vt^d/|I|", abs(fL - (vt_7 ** dim) / len(pts)) < 1e-10)
        wM = np.array(1.0)
        for j in range(dim):
            wM = np.multiply.outer(wM, lL7 if j == 0 else lQ7)
        wM *= (vt_7 / 7.0) ** dim
        fE = float(np.sum((wM - wL) * pwr))
        check(f"37B Lean C7^{dim} I_{len(pts)} E_{{d,d-1}} == 0", abs(fE) < 1e-11, f"E={fE:.2e}")

    # Verify C_5^4 KF control
    u1_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    vt_5 = math.sqrt(5.0)
    c5_kf = np.array([(a, (2 * a) % 5, (b + a * a) % 5, (2 * b) % 5) for a in range(5) for b in range(5)], dtype=np.uint8)
    p5 = np.zeros(625)
    for r in c5_kf:
        p5[((int(r[0]) * 5 + int(r[1])) * 5 + int(r[2])) * 5 + int(r[3])] = 1.0 / 25.0
    pwr5 = np.abs(np.fft.fftn(p5.reshape((5, 5, 5, 5)))) ** 2
    lL5 = np.array([1.0 + 2.0 * u1_5 * math.cos(2.0 * math.pi * k / 5.0) for k in range(5)])
    lL5[2] = lL5[3] = 0.0
    lQ5 = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / 5.0) for k in range(5)])
    w5 = np.array(1.0)
    for j in range(4):
        w5 = np.multiply.outer(w5, lL5 if j < 2 else lQ5)
    w5 *= (vt_5 / 5.0) ** 4
    check("37B C_5^4 KF control == 1.0", abs(float(np.sum(w5 * pwr5)) - 1.0) < 1e-12)
    check("37B JSON C_5^4 KF err < 1e-12", d["c5_4_kf_max_err"] < 1e-12)

    # Check all 20 (d,k) rows satisfy Psi >= alpha_Lean and (2,1) == 7 + vt_7
    rows = {(r["d"], r["k"]): r for r in d["results"]}
    check("37B count == 20 (d,k) pairs", len(rows) == 20)
    all_ge = all(r["global"]["psi_lb"] >= r["alpha_lean"] - 1e-5 for r in rows.values())
    check("37B all 20 Psi >= alpha_Lean", all_ge)
    check("37B (2,1) == 7 + vt_7", abs(rows[(2, 1)]["global"]["psi_lb"] - (7.0 + vt_7)) < 1e-4,
          f"{rows[(2,1)]['global']['psi_lb']:.6f} vs {7.0+vt_7:.6f}")
    check("37B (3,1) >= Stage 26 U20-2 (34.2248)", rows[(3, 1)]["global"]["psi_lb"] >= 34.2248,
          f"{rows[(3,1)]['global']['psi_lb']:.4f}")
    check("37B (6,1) > 367 * vt_7", rows[(6, 1)]["global"]["psi_lb"] > 367.0 * vt_7,
          f"{rows[(6,1)]['global']['psi_lb']:.4f} vs {367.0*vt_7:.4f}")


def verify_37c() -> None:
    print("=== Verify 37C (Track W TH(C_5bar) & B49 Fixed-Type Graphs) ===")
    d = json.loads((CAMP / "move37c_trackw_th_face_and_b49_tracial_wick_out.json").read_text())
    A5 = np.array([[int(min((i - j) % 5, (j - i) % 5) == 1) for j in range(5)] for i in range(5)], dtype=np.int8)
    P_star = np.array([359, 19, 8, 8, 348], dtype=np.float64) / 742.0
    Y = cp.Variable((6, 6), symmetric=True)
    dv = cp.Variable(5, nonneg=True)
    cons = [Y >> 0, Y[0, 0] == 1.0, Y[0, 1:] == dv, cp.diag(Y[1:, 1:]) == dv]
    for i in range(5):
        for j in range(i + 1, 5):
            if A5[i, j] == 1:
                cons.append(Y[1 + i, 1 + j] == 0.0)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(P_star, cp.log(dv)))), cons)
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    H_p = float(-np.sum(P_star * np.log(P_star)))
    lam = math.exp(H_p + float(pr.value))
    check("37C TH(C_5bar) lambda == 1.2135175175", abs(lam - 1.2135175175) < 1e-5, f"{lam:.10f}")
    check("37C JSON lambda match (not 2.0226)", abs(d["marton_P_star"]["lambda"] - lam) < 1e-6 and abs(lam - 2.022588) > 0.5)
    p1 = d["part1_th_face_markov"]
    check("37C T=I violates B_0(2)", p1["T_id_b0_2_viol"] > 0.01, f"{p1['T_id_b0_2_viol']:.4f}")
    check("37C 0/48 B_0(2) feas", p1["opt_B0_2_only"]["n_feas"] == 0)
    check("37C 0/48 B_0(2)+B_0(3) feas", p1["opt_B0_2_and_3"]["n_feas"] == 0)

    ctrl = d["ctrl_C7sq"]
    check("37C C_7^2 ctrl k=10 feas, k=11 refuted",
          ctrl["npa2"]["k_10.0_qc"]["feas"] is True and ctrl["npa2"]["k_11.0_qc"]["feas"] is False,
          f"alpha_qc_cont={ctrl['npa2']['alpha_qc_cont']:.6f}")

    # Independently verify alpha & vt on C5^5_T(2,2,1,0,0) and C5^5_T(2,1,1,1,0)
    def build_type_adj(counts):
        let = [c for c, cnt in enumerate(counts) for _ in range(cnt)]
        T = sorted(set(itertools.permutations(let)))
        arr = np.array(T, dtype=np.int8)
        N = len(T)
        A = np.zeros((N, N), dtype=np.int8)
        for i in range(N):
            diff = (arr[i + 1:] - arr[i]) % 5
            adj = np.all((diff == 0) | (diff == 1) | (diff == 4), axis=1)
            js = np.where(adj)[0] + (i + 1)
            A[i, js] = 1; A[js, i] = 1
        return A

    by_name = {r["name"]: r for r in d["type_results"]}
    for nm, counts, exp_a in [("C5^5_T(2, 2, 1, 0, 0)", (2, 2, 1, 0, 0), 5),
                              ("C5^5_T(2, 1, 1, 1, 0)", (2, 1, 1, 1, 0), 10)]:
        A = build_type_adj(counts)
        vt, _, _ = solve_vt_and_vtp(A)
        rows, cols = [], []
        ke = 0
        for i in range(A.shape[0]):
            for j in range(i + 1, A.shape[0]):
                if A[i, j]:
                    rows.extend([ke, ke]); cols.extend([i, j]); ke += 1
        res = milp(-np.ones(A.shape[0]), integrality=np.ones(A.shape[0], dtype=int), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(ke, A.shape[0])), -np.inf, np.ones(ke)))
        alp = int(np.sum(res.x > 0.5))
        r = by_name[nm]
        check(f"37C {nm} exact alpha & vt", alp == exp_a and abs(vt - exp_a) < 1e-5 and r["alpha"] == exp_a,
              f"alpha={alp}, vt={vt:.6f}")

    # Consistency checks on N=120, 180, 360
    r120 = by_name["C5^5_T(1, 1, 1, 1, 1)"]
    check("37C C5^5_T(1,1,1,1,1) vt=30, vtp<30, alpha=25",
          r120["alpha"] == 25 and abs(r120["vt"] - 30.0) < 1e-3 and r120["vtp"] < 29.1,
          f"vt={r120['vt']:.4f}, vtp={r120['vtp']:.4f}")
    r180 = by_name["C5^6_T(2, 2, 1, 1, 0)"]
    check("37C C5^6_T(2,2,1,1,0) alpha=vt=15", r180["alpha"] == 15 and abs(r180["vt"] - 15.0) < 1e-3)
    r360 = by_name["C5^6_T(2, 1, 1, 1, 1)"]
    check("37C C5^6_T(2,1,1,1,1) alpha=vt=45 < 108",
          r360["alpha"] == 45 and abs(r360["vt"] - 45.0) < 1e-2 and r360["marton_pow_n"] > 107.9)


def verify_37d() -> None:
    print("=== Verify 37D (Theta_lin Adaptive FFT PDHG r=4,6,8,9) ===")
    d = json.loads((CAMP / "move37d_bt_r8_tight_and_r9_fft_pdhg_wick_out.json").read_text())
    # Independently solve r=4 S41_11_ORIG via HiGHS
    b0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vb = 1.0 + 2.0 * b0
    th = 7.0 / vb
    F0 = (th ** 2) / 7.0
    u1 = (1.0 + 2.0 * b0 * math.cos(2.0 * math.pi / 7.0)) / vb
    u2 = (1.0 + 2.0 * b0 * math.cos(4.0 * math.pi / 7.0)) / vb
    W7 = np.array([1.0, u1, u2, 0.0, 0.0, u2, u1])
    M4 = np.array([[1, 1, 5, 2], [6, 2, 2, 5], [5, 2, 5, 2], [1, 6, 4, 1]], dtype=np.int64)
    r = 4; N = 7 ** r; sh = (7,) * r
    P = np.hstack([np.eye(r, dtype=np.int64), M4])
    coords = np.indices(sh).reshape(r, -1).T
    W = np.prod(W7[(coords @ P) % 7], axis=1)
    f0 = np.fft.ifftn(W.reshape(sh)).real.ravel() * float(N)
    z_idx = np.where((f0 < 1e-9) & (np.arange(N) != 0))[0]
    c_idx = np.where((W > 1e-14) & (np.arange(N) != 0))[0]
    zh = []; seen = set()
    for z in coords[z_idx]:
        zt = tuple(int(x) for x in z)
        if tuple((7 - x) % 7 for x in zt) not in seen:
            seen.add(zt); zh.append(z)
    C_mat = np.cos((2.0 * math.pi / 7.0) * (coords[c_idx] @ np.array(zh).T))
    lp = linprog(np.ones(len(c_idx)), A_ub=C_mat.T, b_ub=-np.ones(len(zh)), bounds=(0.0, None), method="highs")
    rt_exact = ((1.0 + float(lp.fun)) / (F0 ** r)) ** (1.0 / r)
    anc = d["r4_anchor"]
    check("37D r=4 HiGHS anchor bracket",
          anc["rt_Dir_star_lb"] - 1e-6 <= rt_exact <= anc["rt_Dir_star_ub"] + 1e-6,
          f"exact={rt_exact:.6f} in [{anc['rt_Dir_star_lb']:.6f}, {anc['rt_Dir_star_ub']:.6f}]")

    all_rows = [anc] + d["r8_tight"] + d["r6_b3_scan"] + d["r8_b4_scan"] + [d["r9_best_b3"]]
    check("37D all LB_rig <= UB_rig", all(row["rt_Dir_star_lb"] <= row["rt_Dir_star_ub"] + 1e-8 for row in all_rows))
    r8t = {row["name"]: row for row in d["r8_tight"]}
    diag = r8t["T2_S41_B4_diag_r8"]
    # Consistent with Move 35C [0.983074, 0.990247] (intervals must overlap!)
    check("37D T2_S41_B4_diag_r8 overlaps Move 35C [0.983074, 0.990247]",
          diag["rt_Dir_star_lb"] <= 0.990247 + 1e-5 and diag["rt_Dir_star_ub"] >= 0.983074 - 1e-5,
          f"[{diag['rt_Dir_star_lb']:.6f}, {diag['rt_Dir_star_ub']:.6f}]")
    check("37D r=9 valid interval",
          d["r9_best_b3"]["N"] == 7 ** 9 and 0.9 < d["r9_best_b3"]["rt_Dir_star_lb"] <= d["r9_best_b3"]["rt_Dir_star_ub"] <= 1.20,
          f"{d['r9_best_b3']['name']}: [{d['r9_best_b3']['rt_Dir_star_lb']:.6f}, {d['r9_best_b3']['rt_Dir_star_ub']:.6f}]")


def main() -> None:
    verify_37a()
    verify_37b()
    verify_37c()
    verify_37d()
    print(f"\nSUMMARY: {PASS}/{PASS + FAIL} PASS, {FAIL} FAIL")
    if FAIL:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
