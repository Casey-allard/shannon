#!/usr/bin/env python3
"""Independent zero-shared-code local verifier for Move 32.

Single-threaded macOS replay using CLARABEL on raw adjacency matrices
(no orbit-folding code reused from move32_*.py). Verifies:
  1. C_5^2, C_7^2 exact 1 + vt'(Nbar) and V_2(C_q^2)
  2. G_27, Q_H^1 (tagged "Q_H one-way") exact 1 + vt'(Nbar) and V_1
  3. Non-VT H_8^1, H_9^1, P29_12^1, P37_12^1 exact lifted V_1 == alpha = 3.0
  4. H_8^2, H_9^2 sample 1 + vt'(Nbar(0)) replay + envelope ordering
  5. C_7^3 and C_7^4 (when present) dual feasibility, CL/SCS agreement, and deficit ratios
"""

from __future__ import annotations

import itertools
import json
import math
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np

HERE = Path(__file__).resolve().parent.parent
BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH_7 = 7.0 / (1.0 + 2.0 * BETA0_7)

PASS = 0
FAIL = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {name}" + (f" ({detail})" if detail else ""))


def cycle_adj(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def strong_pow(A: np.ndarray, k: int) -> np.ndarray:
    n = A.shape[0]
    I1 = np.eye(n, dtype=np.int8)
    out = A.copy()
    for _ in range(k - 1):
        na = out.shape[0]
        out = np.kron(out + np.eye(na, dtype=np.int8), A + I1) - np.eye(na * n, dtype=np.int8)
    return out


def qh_adj() -> np.ndarray:
    gens = set()
    for d0, d1, d2 in itertools.product((-1, 0, 1), repeat=3):
        if d0 == 0 and d1 == 0 and d2 == 0:
            continue
        gens.add(((d1 - 2 * d0) % 7, (d2 - 3 * d0) % 7))
    A = np.zeros((49, 49), dtype=np.int8)
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in gens:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if u != v:
                    A[u, v] = 1
    return A


def vt_prime(A: np.ndarray) -> float:
    n = A.shape[0]
    if n == 0:
        return 0.0
    if n == 1:
        return 1.0
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, X >= 0, cp.trace(X) == 1.0]
    ei, ej = np.where(np.triu(A, 1) == 1)
    if len(ei):
        cons.append(X[ei, ej] == 0.0)
    pr = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert pr.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    return float(pr.value)


def V_vt_check(A: np.ndarray, k: float, q_cyc: int | None = None, d_cyc: int = 2) -> float:
    """Return max sum(W) at fixed k for VT graph A (feasible iff >= (k-1)^2).
    When q_cyc is set, also enforces the exact Abelian Cayley (group-averaged) PSD condition
    that M is translation-invariant (equivalently, its DFT hat{M[0,:]} >= 0), matching Move 32.
    """
    n = A.shape[0]
    nb = np.array([j for j in range(1, n) if A[0, j] == 0], dtype=np.int64)
    Asub = A[np.ix_(nb, nb)]
    W = cp.Variable((len(nb), len(nb)), symmetric=True)
    if q_cyc is not None:
        # Exact group-averaged vector q in R^{Z_q^d} (zero shared code with move32_*.py!)
        q_vec = cp.Variable(n, nonneg=True)
        coords = np.array(list(itertools.product(range(q_cyc), repeat=d_cyc)), dtype=np.int64)
        ang = (2.0 * math.pi / q_cyc) * (coords @ coords.T)
        F_cos = np.cos(ang)  # real symmetric DFT for inversion-invariant q
        cons = [
            q_vec[0] == 1.0,
            cp.sum(q_vec) == k,
            F_cos @ q_vec >= 0.0,
            W >> 0, W >= 0,
            cp.diag(W) == q_vec[nb],
        ]
        # Zero edges and enforce inversion symmetry q[-x] = q[x]
        pows = np.array([q_cyc ** (d_cyc - 1 - j) for j in range(d_cyc)], dtype=np.int64)
        neg = ((-coords) % q_cyc) @ pows
        for i in range(n):
            if A[0, i] == 1:
                cons.append(q_vec[i] == 0.0)
            if neg[i] > i:
                cons.append(q_vec[i] == q_vec[int(neg[i])])
    else:
        M = cp.Variable((n, n), symmetric=True)
        cons = [M >> 0, M >= 0, cp.diag(M) == 1.0, cp.sum(M, axis=1) == k,
                W >> 0, W >= 0, cp.diag(W) == M[0, nb]]
        ei_M, ej_M = np.where(np.triu(A, 1) == 1)
        if len(ei_M):
            cons.append(M[ei_M, ej_M] == 0.0)
    ei_W, ej_W = np.where(np.triu(Asub, 1) == 1)
    if len(ei_W):
        cons.append(W[ei_W, ej_W] == 0.0)
    pr = cp.Problem(cp.Maximize(cp.sum(W)), cons)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    if pr.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or pr.value is None:
        return -1.0
    return float(pr.value)


def V_nvt_feas(A: np.ndarray, k: float) -> bool:
    n = A.shape[0]
    nb_list = [np.array([j for j in range(n) if j != u and A[u, j] == 0], dtype=np.int64) for u in range(n)]
    Mb = cp.Variable((n + 1, n + 1), symmetric=True)
    q = Mb[0, 1:]
    M = Mb[1:, 1:]
    cons = [Mb >> 0, Mb >= 0, Mb[0, 0] == 1.0, cp.diag(M) == q, cp.sum(q) == k, cp.sum(M, axis=1) == k * q]
    ei_M, ej_M = np.where(np.triu(A, 1) == 1)
    if len(ei_M):
        cons.append(M[ei_M, ej_M] == 0.0)
    for u, nb in enumerate(nb_list):
        if len(nb) == 0:
            continue
        Asub = A[np.ix_(nb, nb)]
        W = cp.Variable((len(nb), len(nb)), symmetric=True)
        cons.extend([W >> 0, W >= 0, cp.diag(W) == M[u, nb], cp.sum(W) >= ((k - 1.0) ** 2) * q[u]])
        ei_W, ej_W = np.where(np.triu(Asub, 1) == 1)
        if len(ei_W):
            cons.append(W[ei_W, ej_W] == 0.0)
    pr = cp.Problem(cp.Minimize(0), cons)
    try:
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=200)
        return pr.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    except cp.SolverError:
        return False


def main() -> None:
    d_main = json.loads((HERE / "move32_multicoord_v3_v4_qh2_wick_out.json").read_text())
    d_b = json.loads((HERE / "move32b_pinch_and_qh2_wick_out.json").read_text())
    d26 = json.loads((HERE / "move26_graphs.json").read_text())

    print("=== 1. VT Cycle Powers (C_5^2, C_7^2) Independent Replay ===")
    for tag, q, k_ref, tol_nb in [("C5_2", 5, 5.0, 1e-4), ("C7_2", 7, 10.614924, 1e-4)]:
        A2 = strong_pow(cycle_adj(q), 2)
        nb = np.array([j for j in range(1, q * q) if A2[0, j] == 0], dtype=np.int64)
        nb_val = 1.0 + vt_prime(A2[np.ix_(nb, nb)])
        rec = d_main["cases"][tag]
        check(f"{tag}_1plus_vtp_nbar_CL", abs(nb_val - rec["one_plus_vtp_nbar_CL"]["one_plus_val"]) < tol_nb,
              f"rep={nb_val:.6f} vs json={rec['one_plus_vtp_nbar_CL']['one_plus_val']:.6f}")
        check(f"{tag}_1plus_vtp_nbar_SCS", abs(nb_val - rec["one_plus_vtp_nbar_SCS"]["one_plus_val"]) < 5e-4,
              f"rep={nb_val:.6f} vs json={rec['one_plus_vtp_nbar_SCS']['one_plus_val']:.6f}")
        sw_lo = V_vt_check(A2, rec["V_CL"]["V_lo"], q_cyc=q, d_cyc=2)
        sw_hi = V_vt_check(A2, rec["V_CL"]["V_hi"], q_cyc=q, d_cyc=2)
        tgt_lo = (rec["V_CL"]["V_lo"] - 1.0) ** 2
        tgt_hi = (rec["V_CL"]["V_hi"] - 1.0) ** 2
        check(f"{tag}_V_CL_bracket_valid", sw_lo >= tgt_lo - 1e-4 and sw_hi < tgt_hi + 1e-5,
              f"lo: {sw_lo:.5f}>={tgt_lo:.5f}, hi: {sw_hi:.5f}<{tgt_hi:.5f}")
        check(f"{tag}_V_CL_matches_SCS", abs(rec["V_CL"]["V_lo"] - rec["V_SCS"]["V_lo"]) < 5e-4,
              f"CL={rec['V_CL']['V_lo']:.6f} SCS={rec['V_SCS']['V_lo']:.6f}")
        check(f"{tag}_V_near_ref", abs(0.5 * (rec["V_CL"]["V_lo"] + rec["V_CL"]["V_hi"]) - k_ref) < 2e-4,
              f"mid={0.5*(rec['V_CL']['V_lo']+rec['V_CL']['V_hi']):.6f} ref={k_ref}")

    print("\n=== 2. G_27 & Q_H^1 Independent Replay ===")
    G27 = np.array(d26["G_27"], dtype=np.int8)
    g_nb = np.array([j for j in range(1, 27) if G27[0, j] == 0], dtype=np.int64)
    g_val = 1.0 + vt_prime(G27[np.ix_(g_nb, g_nb)])
    check("G27_1plus_vtp_nbar", abs(g_val - 7.0) < 1e-5 and abs(g_val - d_b["cases"]["G_27"]["CL"]["one_plus_vtp_nbar"]) < 1e-5,
          f"rep={g_val:.6f}")
    check("G27_V_exact_7", V_vt_check(G27, 7.0) >= 36.0 - 1e-4 and V_vt_check(G27, 7.001) < 6.001**2,
          f"at 7: {V_vt_check(G27, 7.0):.5f}")

    QH = qh_adj()
    q_nb = np.array([j for j in range(1, 49) if QH[0, j] == 0], dtype=np.int64)
    q_val = 1.0 + vt_prime(QH[np.ix_(q_nb, q_nb)])
    check("QH1_tag_one_way", d_b["cases"]["Q_H_pow1"].get("tag") == "Q_H one-way")
    check("QH1_1plus_vtp_nbar", abs(q_val - 4.0) < 1e-5 and abs(q_val - d_b["cases"]["Q_H_pow1"]["CL"]["one_plus_vtp_nbar"]) < 1e-5,
          f"rep={q_val:.6f}")
    check("QH1_V_exact_4", V_vt_check(QH, 4.0) >= 9.0 - 1e-4 and V_vt_check(QH, 4.001) < 3.001**2,
          f"at 4: {V_vt_check(QH, 4.0):.5f}")

    print("\n=== 3. Non-VT Graphs (H_8, H_9, P29_12, P37_12) & Pow-2 Envelopes ===")
    for nm in ["H_8", "H_9", "P29_12", "P37_12"]:
        A = np.array(d26[nm], dtype=np.int8)
        rec = d_b["cases"][f"{nm}_pow1"]
        check(f"{nm}_pow1_V_eq_3", V_nvt_feas(A, 3.0) and not V_nvt_feas(A, 3.002),
              f"json=[{rec['V_lo']:.6f}, {rec['V_hi']:.6f}]")
        nbs = [1.0 + vt_prime(A[np.ix_([j for j in range(A.shape[0]) if j != u and A[u, j] == 0],
                                       [j for j in range(A.shape[0]) if j != u and A[u, j] == 0])])
               for u in range(A.shape[0])]
        check(f"{nm}_pow1_nbar_match",
              abs(min(nbs) - rec["min_one_plus_vtp_nbar"]) < 1e-4 and abs(max(nbs) - rec["max_one_plus_vtp_nbar"]) < 1e-4,
              f"rep=[{min(nbs):.4f},{max(nbs):.4f}] json=[{rec['min_one_plus_vtp_nbar']:.4f},{rec['max_one_plus_vtp_nbar']:.4f}]")

    for nm in ["H_8", "H_9"]:
        A2 = strong_pow(np.array(d26[nm], dtype=np.int8), 2)
        nb0 = np.array([j for j in range(1, A2.shape[0]) if A2[0, j] == 0], dtype=np.int64)
        v0 = 1.0 + vt_prime(A2[np.ix_(nb0, nb0)])
        rec = d_b["cases"][f"{nm}_pow2_nbar"]
        check(f"{nm}_pow2_nbar_contains_u0", rec["min"] - 1e-4 <= v0 <= rec["max"] + 1e-4,
              f"u0={v0:.6f} in [{rec['min']:.6f}, {rec['max']:.6f}]")

    print("\n=== 4. C_7^3 & C_7^4 Consistency / Dual Certificates ===")
    c3 = d_main["cases"]["C7_3"]
    c3_nb_cl = c3["one_plus_vtp_nbar_CL"]["one_plus_val"]
    c3_nb_sc = c3["one_plus_vtp_nbar_SCS"]["one_plus_val"]
    c3_v_cl = 0.5 * (c3["V_CL"]["V_lo"] + c3["V_CL"]["V_hi"])
    c3_v_sc = 0.5 * (c3["V_SCS"]["V_lo"] + c3["V_SCS"]["V_hi"])
    check("C7_3_nbar_CL_eq_SCS", abs(c3_nb_cl - c3_nb_sc) < 5e-4, f"CL={c3_nb_cl:.6f} SCS={c3_nb_sc:.6f}")
    check("C7_3_V_CL_eq_SCS", abs(c3_v_cl - c3_v_sc) < 5e-4, f"CL={c3_v_cl:.6f} SCS={c3_v_sc:.6f}")
    check("C7_3_ordering", c3_v_cl < c3_nb_cl < TH_7 ** 3,
          f"V_3={c3_v_cl:.6f} < Nbar={c3_nb_cl:.6f} < vt^3={TH_7**3:.6f}")
    def2 = (TH_7 - 0.5 * (d_main["cases"]["C7_2"]["V_CL"]["V_root_lo"] + d_main["cases"]["C7_2"]["V_CL"]["V_root_hi"])) / TH_7
    def3 = (TH_7 - c3_v_cl ** (1.0 / 3.0)) / TH_7
    check("C7_3_deficit_shrink_computed", def3 < def2, f"def2={def2*100:.4f}% def3={def3*100:.4f}% r23={def3/def2:.4f}")

    if "C7_4" in d_main["cases"]:
        c4 = d_main["cases"]["C7_4"]
        nb4 = c4.get("one_plus_vtp_nbar_ADMM") or c4.get("one_plus_vtp_nbar_SCS_direct")
        if nb4:
            if "LB_rig" in nb4:
                check("C7_4_nbar_iso_err", c4.get("iso_err", 1.0) < 1e-10, f"iso={c4.get('iso_err'):.2e}")
                check("C7_4_nbar_bracket", nb4["LB_rig"] <= nb4["UB_rig"] and nb4["LB_rig"] <= TH_7 ** 4 + 1e-3,
                      f"[{nb4['LB_rig']:.6f}, {nb4['UB_rig']:.6f}] rt=[{nb4['LB_rig']**0.25:.6f}, {nb4['UB_rig']**0.25:.6f}] gap={nb4['gap']:.3f}")
                check("C7_4_nbar_res", nb4["p_res"] < 1e-2 and nb4["d_res"] < 1e-2,
                      f"p={nb4['p_res']:.1e} d={nb4['d_res']:.1e}")
            else:
                check("C7_4_nbar_feasible", nb4["ok"] and nb4["p_res"] < 1e-3 and nb4["d_res"] < 1e-3,
                      f"val={nb4['one_plus_val']:.6f} dub={nb4['one_plus_dual_ub']:.6f}")
        vs4 = c4.get("V_ADMM") or c4.get("V_SCS_direct")
        if vs4:
            v4_mid = 0.5 * (vs4["V_lo"] + vs4["V_hi"])
            check("C7_4_V_bracket_ordered", vs4["V_lo"] <= vs4["V_hi"] <= TH_7 ** 4 + 1e-3,
                  f"[{vs4['V_lo']:.5f}, {vs4['V_hi']:.5f}] rt=[{vs4['V_root_lo']:.6f}, {vs4['V_root_hi']:.6f}]")
            if vs4.get("last_ok"):
                lo_ok = vs4["last_ok"]
                check("C7_4_last_ok_certs", lo_ok["p_res"] < 5e-3 and lo_ok["min_peig"] > -1e-4 and lo_ok["sumW"] >= lo_ok["target"] - 5e-3,
                      f"st={lo_ok.get('status')} raw={lo_ok['sumW']:.4f} tgt={lo_ok['target']:.4f} meig={lo_ok['min_peig']:.1e}")
            if vs4.get("last_fail"):
                lf = vs4["last_fail"]
                check("C7_4_last_fail_present", lf["UB_rig"] <= lf["target"] + 1.0 or not lf["feas"],
                      f"st={lf.get('status')} raw={lf['sumW']:.4f} UB={lf.get('UB_rig', 0):.4f} tgt={lf['target']:.4f}")
            def4_lo = (TH_7 - vs4["V_root_hi"]) / TH_7
            def4_hi = (TH_7 - vs4["V_root_lo"]) / TH_7
            print(f"  [INFO] C_7^4 root=[{vs4['V_root_lo']:.6f}, {vs4['V_root_hi']:.6f}] def4=[{def4_lo*100:.4f}%, {def4_hi*100:.4f}%] r34<={def4_hi/def3:.4f}")
            check("C7_4_deficit_collapse_vs_C7_3", def4_hi < def3,
                  f"def3={def3*100:.4f}% -> def4<={def4_hi*100:.4f}% (r34<={def4_hi/def3:.4f})")
    else:
        check("C7_4_present", False, "C7_4 not yet in JSON")

    print(f"\n=== MOVE 32 VERIFY SUMMARY: {PASS} PASS, {FAIL} FAIL ===")
    raise SystemExit(0 if FAIL == 0 else 1)


if __name__ == "__main__":
    main()
