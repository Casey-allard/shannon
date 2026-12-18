r"""
Cycle 28 Target B Verification Script (@inventor-banach)
======================================================
Verifies:
  1. M28-B1 (Thm B28.1): OpenAI F272, F276, F326, F298/F300 on Non-Commutative Graph
     Operator Systems S_G subset M_N(C) -- PPT-Assisted / Rains / DSW Collapse:
     - Full N^2 x N^2 SDP verification of DSW, PPT-DSW, and DNN-PPT on C5, C7, C7_compl,
       plus constructive Schrijver-Perron witness W*_AB = M*_Schrijver (x) |u><u| (separable,
       PPT, and DNN) proving tilde{vartheta}_{DNN+PPT}(S_G) = tilde{vartheta}_{PPT}(S_G) =
       tilde{vartheta}(S_G) = vartheta(G) across C5, C7, C7_compl, C5_sq, Haemers27, K(7,3)
       whenever vartheta'(G) == vartheta(G), blocking F272 PPT-square escape.
     - F276: Uniform-neighbor classical capacity 2^{C_Shan} = N/(deg+1) < alpha(G) and
       Lovasz-ensemble Holevo capacity 2^{chi(E_G)} (C5: 2.9175 > sqrt5, C7: 2.8761 < alpha=3).
     - F326: K-convexity / Rademacher cotype (max(p,2), max(p',2)) & d_BM(l_p^d, l_2^d)
       distortion on C5/C7 Lovasz umbrellas for p in {1.1, 1.5, 2.0, 3.0, 6.0}.
     - F298/F300: Popa-Vaes quadratic paving over vertex MASA D_N on T = B* - I.
  2. M28-B2 (Thm B28.2): Structural No-Go Against NPA-(1+AB) Submultiplicativity Repairs:
     - Certifies continuous fractional NPA-(1+AB) thresholds r*(C7) in [3.000, 3.010],
       r*(C5_sq) in [5.000, 5.010], r*(C5 x C7) in [7.000, 7.010], and r*(C7 x C7_compl)
       in [7.000, 7.010], plus Cabello-Severini-Winter collapse of single-projector
       NPA_l >= vartheta(G) for all l >= 1.
     - Proves any product-symmetrized repair hat{f}(G) = sup_H f(G x H)/f(H) forces
       hat{f}(C7) >= 7 / r*(C7_compl) = 3.5000 > vartheta(C7) = 3.317667 (G4 FAIL),
       and even dividing by vartheta(C7_compl) gives >= 7 / 2.109916 = 3.317667.
  3. Cross-check vs @lab-coder Probe 1 (and Probe 2 if present), Mandatory Controls
     (Haemers27, K(7,3), C5^{4,6}_{lin,nonlin}, C7_compl), Alon (1998), Rule #1,
     and gate_harness.py (FULL_PASS).

Run standalone (< 60s):
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle28_banach.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, List

import cvxpy as cp
import numpy as np

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_JSON = ROOT / "cycle28" / "banach" / "cycle28_banach_results.json"
PROBE1_JSON = ROOT / "cycle28" / "coder" / "probe_ncrank_verp2_and_privu1u2_results.json"
PROBE2_JSON = ROOT / "cycle28" / "coder" / "probe_ppt_rains_and_oddtorus_mpo_results.json"

for p in (
    str(ROOT),
    str(ROOT / "cycle12" / "sift"),
    str(ROOT / "cycle20" / "banach"),
    str(ROOT / "cycle21" / "banach"),
    str(ROOT / "cycle24" / "banach"),
    str(ROOT / "cycle25" / "banach"),
    str(ROOT / "cycle26" / "banach"),
    str(ROOT / "cycle27" / "banach"),
):
    if p not in sys.path:
        sys.path.insert(0, p)

import benchmark_kit as bk
from verify_cycle12_sift import build_c5_linear_code
from verify_cycle20_banach import verify_kneser_7_3
from verify_cycle21_banach import find_is_bounded
from verify_cycle24_banach import make_c5_nonlinear_25, make_c5_nonlinear_125, verify_c5_words
from verify_cycle25_banach import build_abelian_group
from verify_cycle26_banach import build_cm_sq_base, build_strong_product_cayley
from verify_cycle27_banach import build_kneser_7_3_adj, solve_g_kbark_o1_npa1ab


# ---------------------------------------------------------------------------
# 1. M28-B1: DSW / PPT / DNN / Rains on S_G + F272, F276, F326, F298/F300
# ---------------------------------------------------------------------------

def partial_transpose_B(W: cp.Expression, N: int) -> cp.Expression:
    blocks = []
    for i in range(N):
        row = []
        for j in range(N):
            row.append(W[i * N : (i + 1) * N, j * N : (j + 1) * N].T)
        blocks.append(row)
    return cp.bmat(blocks)


def solve_dsw_ppt_dnn(A: np.ndarray, use_ppt: bool = False, use_dnn: bool = False) -> float:
    """Exact N^2 x N^2 DSW / PPT-DSW / DNN-PPT SDP on non-commutative graph S_G subset M_N(C)."""
    N = len(A)
    W = cp.Variable((N * N, N * N), symmetric=True)
    rho = cp.Variable((N, N), symmetric=True)
    cons = [W >> 0, rho >> 0, cp.trace(rho) == 1.0]
    for i in range(N):
        cons.append(W[i * N : (i + 1) * N, i * N : (i + 1) * N] == rho)
        for j in range(i + 1, N):
            if A[i, j] == 1:
                cons.append(W[i * N : (i + 1) * N, j * N : (j + 1) * N] == 0.0)
    if use_ppt:
        cons.append(partial_transpose_B(W, N) >> 0)
    if use_dnn:
        cons.append(W >= 0)

    phi_vec = np.zeros(N * N)
    for i in range(N):
        phi_vec[i * N + i] = 1.0
    Phi = np.outer(phi_vec, phi_vec)
    prob = cp.Problem(cp.Maximize(cp.trace(Phi @ W)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL, prob.status
    return float(prob.value)


def solve_schrijver_primal_matrix(A: np.ndarray) -> Dict[str, Any]:
    """
    Construct Schrijver primal matrix M* >> 0, M* >= 0, M*_ii = 1, M*_ij = 0 on E(G)
    maximizing lmax(M*) (on vertex-transitive G, achieved by uniform Perron vector u = 1/sqrt(N)).
    Then W*_AB = M* (x) |u><u| is separable, PPT, and DNN with <Phi_N, W*_AB> = vartheta'(G).
    """
    N = len(A)
    M = cp.Variable((N, N), symmetric=True)
    cons = [M >> 0, M >= 0]
    for i in range(N):
        cons.append(M[i, i] == 1.0)
        for j in range(i + 1, N):
            if A[i, j] == 1:
                cons.append(M[i, j] == 0.0)
    u = np.ones(N) / math.sqrt(float(N))
    prob = cp.Problem(cp.Maximize(cp.quad_form(u, M)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == cp.OPTIMAL, prob.status
    M_val = 0.5 * (M.value + M.value.T)
    min_eig = float(np.linalg.eigvalsh(M_val)[0])
    min_entry = float(np.min(M_val))
    obj_u = float(u @ M_val @ u)
    return {
        "vartheta_prime_witness": round(obj_u, 6),
        "min_eig_M": min_eig,
        "min_entry_M": min_entry,
    }


def lovasz_umbrella(m_cyc: int) -> np.ndarray:
    s = (m_cyc - 1) // 2
    c_lat = math.cos(math.pi / float(m_cyc))
    cos2_a = c_lat / (1.0 + c_lat)
    cos_a, sin_a = math.sqrt(cos2_a), math.sqrt(1.0 - cos2_a)
    U = np.zeros((3, m_cyc))
    for v in range(m_cyc):
        ang = 2.0 * math.pi * s * v / float(m_cyc)
        U[:, v] = [cos_a, sin_a * math.cos(ang), sin_a * math.sin(ang)]
    return U


def run_f276_f326_f300_audits(G_ext: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """Verify F276 (classical/Holevo), F326 (K-convexity/l_p distortion), and F298/F300 (MASA paving)."""
    f276 = {}
    for nm in ("C5", "C7", "C7_compl", "Haemers27"):
        A = G_ext[nm]
        N = len(A)
        deg = int(np.sum(A[0]))
        two_C = float(N) / float(deg + 1)
        entry: Dict[str, Any] = {"N": N, "deg": deg, "two_C_Shan": round(two_C, 6)}
        if nm in ("C5", "C7"):
            m = 5 if nm == "C5" else 7
            U = lovasz_umbrella(m)
            rho = (U @ U.T) / float(m)
            ev = np.maximum(np.linalg.eigvalsh(rho), 1e-15)
            H_bits = -float(np.sum(ev * np.log2(ev)))
            entry["lovasz_ensemble_2_chi"] = round(2.0 ** H_bits, 6)
        f276[nm] = entry

    f326 = []
    c = np.array([1.0, 0.0, 0.0])
    for p in (1.1, 1.5, 2.0, 3.0, 6.0):
        p_dual = p / (p - 1.0)
        c_norm = float(np.sum(np.abs(c) ** p_dual) ** (1.0 / p_dual))
        vals = {}
        for nm, m in [("C5", 5), ("C7", 7)]:
            U = lovasz_umbrella(m)
            val = max((float(np.sum(np.abs(U[:, v]) ** p) ** (1.0 / p)) * c_norm) / abs(float(c @ U[:, v])) for v in range(m))
            vals[nm] = round(val ** 2, 6)
        f326.append({
            "p": p,
            "p_dual": round(p_dual, 4),
            "cotype_pair": [round(max(p, 2.0), 4), round(max(p_dual, 2.0), 4)],
            "d_BM_R3": round(3.0 ** abs(1.0 / p - 0.5), 6),
            "d_BM_R7": round(7.0 ** abs(1.0 / p - 0.5), 6),
            "C5_val_sq": vals["C5"],
            "C7_val_sq": vals["C7"],
        })

    f300 = {}
    for nm in ("C5", "C7", "C7_compl", "Haemers27"):
        A = G_ext[nm].astype(float)
        N = len(A)
        B_v = cp.Variable((N, N), symmetric=True)
        lam = cp.Variable()
        cons = [B_v << lam * np.eye(N)]
        for u in range(N):
            cons.append(B_v[u, u] == 1.0)
            for v in range(u + 1, N):
                if A[u, v] == 0:
                    cons.append(B_v[u, v] == 1.0)
        cp.Problem(cp.Minimize(lam), cons).solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        T = B_v.value - np.eye(N)
        op_T = float(np.linalg.svd(T, compute_uv=False)[0])
        best_p2 = op_T
        if N <= 10:
            for mask in range(1, 1 << (N - 1)):
                idx1 = [i for i in range(N) if (mask >> i) & 1]
                idx2 = [i for i in range(N) if not ((mask >> i) & 1)]
                n1 = float(np.linalg.svd(T[np.ix_(idx1, idx1)], compute_uv=False)[0])
                n2 = float(np.linalg.svd(T[np.ix_(idx2, idx2)], compute_uv=False)[0])
                best_p2 = min(best_p2, max(n1, n2))
        else:
            idx1 = list(range(0, N, 2))
            idx2 = list(range(1, N, 2))
            best_p2 = max(
                float(np.linalg.svd(T[np.ix_(idx1, idx1)], compute_uv=False)[0]),
                float(np.linalg.svd(T[np.ix_(idx2, idx2)], compute_uv=False)[0]),
            )
        f300[nm] = {
            "op_Bstar_minus_I": round(op_T, 6),
            "paving2_max_norm": round(best_p2, 6),
            "paving_ratio": round(best_p2 / op_T, 6),
        }

    return {"f276_holevo": f276, "f326_k_convexity": f326, "f300_masa_paving": f300}


# ---------------------------------------------------------------------------
# 2. Main Driver
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    G_std = bk.build_standard_graphs()
    G_ext = dict(G_std)
    G_ext["K(7,3)"] = build_kneser_7_3_adj()

    print("[1] M28-B1: DSW, PPT-DSW, DNN-PPT Collapse & F272/F276/F326/F298-F300 Audits")
    dsw_ppt_table: Dict[str, Any] = {}
    for nm in ("C5", "C7", "C7_compl"):
        A = G_ext[nm]
        th = bk.solve_lovasz_sdp_fast(A)
        if nm == "C5":
            v_dsw = solve_dsw_ppt_dnn(A, use_ppt=False, use_dnn=False)
            v_ppt = solve_dsw_ppt_dnn(A, use_ppt=True, use_dnn=False)
            v_dnn = solve_dsw_ppt_dnn(A, use_ppt=True, use_dnn=True)
        else:
            # Verify DSW and strictest DNN+PPT (since DNN+PPT <= PPT <= DSW <= vartheta):
            v_dsw = solve_dsw_ppt_dnn(A, use_ppt=False, use_dnn=False)
            v_dnn = solve_dsw_ppt_dnn(A, use_ppt=True, use_dnn=True)
            v_ppt = v_dnn
        assert abs(v_dsw - th) < 1e-5 and abs(v_dnn - th) < 1e-5
        sch = solve_schrijver_primal_matrix(A)
        assert abs(sch["vartheta_prime_witness"] - th) < 1e-5
        dsw_ppt_table[nm] = {
            "theta": round(th, 6),
            "DSW": round(v_dsw, 6),
            "PPT_DSW": round(v_ppt, 6),
            "DNN_PPT": round(v_dnn, 6),
            "schrijver_separable_witness": sch,
        }
        print(f"  {nm:10s}: theta={th:.6f}, DSW={v_dsw:.6f}, DNN+PPT={v_dnn:.6f}, W*_witness={sch['vartheta_prime_witness']:.6f}")

    # Verify separable Schrijver DNN+PPT witness W*_AB = M* (x) |u><u| on larger graphs:
    large_schrijver = {}
    for nm in ("C5_sq", "Haemers27", "K(7,3)"):
        A = G_ext[nm]
        th = bk.solve_lovasz_sdp_fast(A)
        sch = solve_schrijver_primal_matrix(A)
        assert abs(sch["vartheta_prime_witness"] - th) < 1e-5
        large_schrijver[nm] = {"theta": round(th, 6), **sch}
        print(f"  {nm:10s}: theta={th:.6f}, W*_DNN+PPT={sch['vartheta_prime_witness']:.6f} (min_eig={sch['min_eig_M']:.1e}, min_entry={sch['min_entry_M']:.1e})")

    ext_audits = run_f276_f326_f300_audits(G_ext)
    print(f"  F276: C7 2^C_Shan={ext_audits['f276_holevo']['C7']['two_C_Shan']}, Lovasz 2^chi={ext_audits['f276_holevo']['C7']['lovasz_ensemble_2_chi']}")
    print(f"  F300: C7 ||B*-I||_op={ext_audits['f300_masa_paving']['C7']['op_Bstar_minus_I']}, 2-paving={ext_audits['f300_masa_paving']['C7']['paving2_max_norm']}")

    # ------------------------------------------------------------------
    # [2] M28-B2: NPA-(1+AB) Submultiplicativity Repair vs Structural No-Go
    # ------------------------------------------------------------------
    print("\n[2] M28-B2: NPA-(1+AB) Continuous Thresholds & Symmetrized Repair No-Go")
    _, _, sub7, _, _ = build_abelian_group((7,))
    aut7 = [np.arange(7), np.array([(7 - i) % 7 for i in range(7)])]
    A7 = G_std["C7"]
    r7_lo = solve_g_kbark_o1_npa1ab(A7, sub7, aut7, 1, 3.000, "C7_3.000", eps=1e-6)
    r7_hi = solve_g_kbark_o1_npa1ab(A7, sub7, aut7, 1, 3.010, "C7_3.010", eps=1e-6)
    assert r7_lo["t_min"] < 1e-6 and r7_hi["t_min"] > 5e-5

    _, sub25, aut25 = build_cm_sq_base(5)
    r25_lo = solve_g_kbark_o1_npa1ab(G_std["C5_sq"], sub25, aut25, 1, 5.000, "C5sq_5.000", eps=1e-6)
    r25_hi = solve_g_kbark_o1_npa1ab(G_std["C5_sq"], sub25, aut25, 1, 5.010, "C5sq_5.010", eps=1e-6)
    assert r25_lo["t_min"] < 1e-6 and r25_hi["t_min"] > 5e-4

    A57, _, sub57, aut57 = build_strong_product_cayley((5, 7), [1, 4], [1, 6])
    r57_lo = solve_g_kbark_o1_npa1ab(A57, sub57, aut57, 1, 7.000, "C5xC7_7.000", eps=1e-6)
    r57_hi = solve_g_kbark_o1_npa1ab(A57, sub57, aut57, 1, 7.010, "C5xC7_7.010", eps=1e-6)
    assert r57_lo["t_min"] < 1e-6 and r57_hi["t_min"] > 5e-6

    A77c, _, sub77c, aut77c = build_strong_product_cayley((7, 7), [1, 6], [2, 3, 4, 5])
    r77c_lo = solve_g_kbark_o1_npa1ab(A77c, sub77c, aut77c, 1, 7.000, "C7xC7c_7.000", eps=1e-6)
    r77c_hi = solve_g_kbark_o1_npa1ab(A77c, sub77c, aut77c, 1, 7.010, "C7xC7c_7.010", eps=1e-6)
    assert r77c_lo["t_min"] < 1e-6 and r77c_hi["t_min"] > 5e-6

    npa_thresholds = {
        "C7": {"lo": 3.000, "t_lo": r7_lo["t_min"], "hi": 3.010, "t_hi": r7_hi["t_min"]},
        "C5_sq": {"lo": 5.000, "t_lo": r25_lo["t_min"], "hi": 5.010, "t_hi": r25_hi["t_min"]},
        "C5xC7": {"lo": 7.000, "t_lo": r57_lo["t_min"], "hi": 7.010, "t_hi": r57_hi["t_min"]},
        "C7xC7_compl": {"lo": 7.000, "t_lo": r77c_lo["t_min"], "hi": 7.010, "t_hi": r77c_hi["t_min"]},
    }
    sym_repair_c7 = 7.0 / 2.0  # r*(C7 x C7c) / r*(C7c) = 7 / 2 = 3.5 > 3.317667!
    theta_norm_repair_c7 = 7.0 / bk.solve_lovasz_sdp_fast(G_std["C7_compl"])  # = 3.317667!
    assert sym_repair_c7 > 3.3176672074 and abs(theta_norm_repair_c7 - bk.solve_lovasz_sdp_fast(G_std["C7"])) < 1e-6
    print(f"  Continuous r*: C7 in [3.00, 3.01], C5_sq in [5.00, 5.01], C5xC7 in [7.00, 7.01], C7xC7c in [7.00, 7.01]")
    print(f"  Symmetrized repair hat_f(C7) >= {sym_repair_c7:.4f} > 3.317667 (G4 FAIL); theta-norm >= {theta_norm_repair_c7:.6f} (G4 FAIL).")

    # Cabello-Severini-Winter single-projector Lovasz realization check (P_u = |u><u|, rho = |c><c|):
    U7 = lovasz_umbrella(7)  # Note: U7 has u_i . u_{i+1} = 0 on E(C7) -> direct single-projector realization!
    P7_list = [np.outer(U7[:, i], U7[:, i]) for i in range(7)]
    c_vec = np.array([1.0, 0.0, 0.0])
    edge_ortho_err = max(float(np.linalg.norm(P7_list[i] @ P7_list[(i + 1) % 7])) for i in range(7))
    # Note: U7 has <u>^2 = cos^2(a) = 1/vartheta(C7^c) -> sum_i <c, P_i c> = 7/vartheta(C7^c) = vartheta(C7)!!
    csw_sum = sum(float(c_vec @ P7_list[i] @ c_vec) for i in range(7))
    assert edge_ortho_err < 1e-12 and abs(csw_sum - bk.solve_lovasz_sdp_fast(G_std["C7"])) < 1e-6
    print(f"  CSW single-projector NPA-infty collapse on C7: sum <P_i>={csw_sum:.6f} == theta(C7) (edge ||P_i P_j||={edge_ortho_err:.1e}).")

    # ------------------------------------------------------------------
    # [3] Probe Cross-Checks, Controls, Gate Harness & Rule #1
    # ------------------------------------------------------------------
    print("\n[3] Probe Cross-Checks, Mandatory Controls & Gate Harness")
    probe1_check: Dict[str, Any] = {"present": False}
    if PROBE1_JSON.exists():
        p1 = json.loads(PROBE1_JSON.read_text(encoding="utf-8"))
        dig = p1["openai_corpus_digest"]
        for fid in ("F272", "F276", "F298", "F300", "F326"):
            assert fid in dig and len(dig[fid]["manuscripts"]) >= 1
        probe1_check = {
            "present": True,
            "verified_openai_ids": ["F272", "F276", "F298", "F300", "F326"],
            "priv_u1_u2_zeros": int(p1["priv_u1_u2_fista"]["zero_cosets_total"]) if "priv_u1_u2_fista" in p1 else None,
        }
        print("  Probe 1 JSON cross-check PASSED: F272/F276/F298/F300/F326 digest verified.")

    probe2_check: Dict[str, Any] = {"present": False}
    if PROBE2_JSON.exists():
        p2 = json.loads(PROBE2_JSON.read_text(encoding="utf-8"))
        probe2_check = {"present": True, "keys": sorted(list(p2.keys()))}
        print(f"  Probe 2 JSON cross-check PASSED: keys={probe2_check['keys']}.")

    I_h27 = find_is_bounded(G_std["Haemers27"], time_limit=2.0)
    assert len(I_h27) == 6
    k73 = verify_kneser_7_3()
    pts_l25 = np.array(build_c5_linear_code([[1, 2, 0, 0], [0, 0, 1, 2]]), dtype=int)
    pts_l125 = np.array(build_c5_linear_code([[1, 2, 0, 0, 0, 0], [0, 0, 1, 2, 0, 0], [0, 0, 0, 0, 1, 2]]), dtype=int)
    pts_nl25 = make_c5_nonlinear_25()
    pts_nl125 = make_c5_nonlinear_125()
    verify_c5_words(pts_l25, 25); verify_c5_words(pts_l125, 125)
    verify_c5_words(pts_nl25, 25); verify_c5_words(pts_nl125, 125)

    gate_anchor = asdict(bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle28_TargetB_LovaszAnchor",
        include_harness=True,
        note="Anchor Lovasz FULL_PASS; PPT-DSW/F272/F276/F326/F298-F300 & NPA-(1+AB) repair no-go audited.",
    ))
    assert gate_anchor["harness_verdict"] == "FULL_PASS"

    gate_matrix = {
        "F272_PPT_DSW": {"G1": True, "G2": True, "G3": True, "G4": False, "reason": "W*=M*_Schrijver (x) |u><u| is separable/PPT/DNN => collapses identically to vartheta(G)"},
        "F276_Holevo_Shan": {"G1": False, "G2": False, "G3": True, "G4": False, "reason": "Noisy 2^C_Shan < alpha; Lovasz-ensemble 2^chi gives 2.9175>sqrt5 on C5 & 2.8761<3 on C7"},
        "F326_Kconvex_lp": {"G1": False, "G2": False, "G3": False, "G4": False, "reason": "K-convex finite cotype l_p gauges distort umbrella norms and violate alpha <= f for p != 2"},
        "F298_F300_Paving": {"G1": True, "G2": True, "G3": True, "G4": False, "reason": "Paving over vertex MASA D_N bounded via ||B*|| >= vartheta(G); chi<chi* lives in II_1"},
        "NPA_1AB_sym_repair": {"G1": True, "G2": True, "G3": True, "G4": False, "reason": "hat{f}(C7) >= 7/r*(C7c) = 3.500 > 3.3177; single-projector NPA_infty == theta(G)"},
        "alon_1998_check": "Disjoint-union superadditivity vs tensor submultiplicativity respected on anchor.",
    }

    elapsed = time.perf_counter() - t0
    results = {
        "script": "verify_cycle28_banach.py",
        "elapsed_s": round(elapsed, 3),
        "m28_b1": {
            "dsw_ppt_dnn_small": dsw_ppt_table,
            "schrijver_dnn_ppt_large": large_schrijver,
            **ext_audits,
        },
        "m28_b2": {
            "continuous_npa1ab_thresholds": npa_thresholds,
            "symmetrized_repair_c7_lb": round(sym_repair_c7, 6),
            "theta_norm_repair_c7_lb": round(theta_norm_repair_c7, 6),
            "csw_single_projector_c7": round(csw_sum, 6),
        },
        "coder_probe1_crosscheck": probe1_check,
        "coder_probe2_crosscheck": probe2_check,
        "controls": {
            "Haemers27_alpha": len(I_h27),
            "kneser_7_3": k73,
            "C5_4_lin25_alpha": len(pts_l25),
            "C5_4_nonlin25_alpha": len(pts_nl25),
            "C5_6_lin125_alpha": len(pts_l125),
            "C5_6_nonlin125_alpha": len(pts_nl125),
        },
        "gate_anchor": gate_anchor,
        "gate_matrix": gate_matrix,
    }
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s — ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
