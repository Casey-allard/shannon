#!/usr/bin/env python3
r"""
verify_cycle6_banach.py — Cycle 6 Verification & Benchmarking Suite for @inventor-banach.

Implements Cycle 6 Plan Targets (cycle6/CYCLE6_PLAN.md & #494):
  Section 1 (M1 Primary — Sharp L^3 / L^4 / Holder / Plancherel Almost-Idempotence Inequalities):
    1A. Thm B6.1 (Exact Vertex-Space Idempotence Identity & L^2 / Lambda-Norm Defect Equivalence):
          d(x) := h_N(x)^2 - (1 - 2*rho) h_N(x) - rho(1-rho) == h_P(x)^2 + (1 - 2*1_I(x)) h_P(x),
          m^{-n} E_{conv->P}(I) = ||Pi_P(d)||_2^2 <= ||d||_2^2 <= (||h_P||_2 + ||h_P||_4^2)^2,
          m^{-n} E_{conv->P}^{(Lambda)}(I) <= ||d||_Lambda^2 <= (||h_P^2||_Lambda + ||(1-2*1_I)h_P||_Lambda)^2,
        verified to < 1e-11 across C5_sq(5), C5_p4(25) (exact 0 defect!), C7_sq..C7_p5,
        ALL 1,016 Aut(C7^3)-orbits, and 20 greedy C7^3 sets, cross-checking probe_idempotent_conv_results.json.
    1B. Thm B6.2 (Sharp L^3 Signed-Deficit Alignment & L^4 Expansion):
          |I| * Delta_3(I) = 3 <Pi_P(h_N^2), h_P> + 3 <h_N, h_P^2> + sum h_P^3,
          |I| * |Delta_3(I)| <= 3 ||Pi_P(h_N^2)||_2 ||h_P||_2 + 3 ||h_N||_2 ||h_P||_4^2 + ||h_P||_3^3,
        quantifying the 0.00000 (C5_sq, C5_p4) vs 0.12865..0.17742 (C7_sq..C7_p5) L^3 deficit.

  Section 2 (M3 Secondary — Enlarged Non-PSD 1-Copy Cones Dropping M >> 0):
    2A. Thm B6.3 (Tensor-Copositive Rigidity Theorem):
        Proves NO linear cone K_n with PSD_n subset K_n subseteq COP_n and f(overline{K_2})=2
        can be tensor-closed (B = [[1,-1],[-1,1]] in K_2 => K_n subseteq PSD_n).
        Verified explicitly on the 5x5 Horn matrix H_5 in COP_5 \ PSD_5 (min_eig = -1.236068),
        where z >= 0 satisfies z^T (H_5 x B) z = -1.236068 < 0!
    2B. Non-PSD Hadamard-Square Primal Prototype theta_Hsq(G) = max {1^T Y 1 : Y>=0, Tr(Y)=1, Y_E=0, Y^{o 2} >> 0}:
        Strictly drops Y >> 0 (lam_min(Y) = -0.0544 on C5, -0.0697 on C7, -0.0498 on C7_compl),
        and benchmarks honestly via benchmark_kit.check_gates (G1=PASS 2.5723, G2=PASS 2.4965,
        G3=FAIL on C5_sq: 11.561 > 6.617 because maximizing over a tensor-closed non-PSD set is supermultiplicative).

Runs standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle6_banach.py
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CODER_C6_DIR = C7_NEW_MATH / "cycle6" / "coder"
for _p in (C7_NEW_MATH, CODER_C6_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
import probe_idempotent_conv as pic  # noqa: E402


# ---------------------------------------------------------------------------
# Section 1: L^3 / L^4 / Holder / Plancherel Almost-Idempotence (Thm B6.1-B6.2)
# ---------------------------------------------------------------------------

def verify_idempotence_lp_identities(pts: Sequence[Sequence[int]], m: int) -> Dict[str, float]:
    """
    Verify Thm B6.1 (pointwise d(x) identity, L^2 & Lambda-norm upper/lower bounds)
    and Thm B6.2 (L^3 signed deficit identity & Cauchy-Schwarz/Holder bound, L^4 identity).
    """
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    M_tot = float(m ** n)
    rho = float(N) / M_tot

    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(arr.T)] = 1.0
    f = np.fft.fftn(ind)

    _, lam_n, th = pic.make_lovasz_M_and_eigs(m, n)
    is_dc = np.zeros((m,) * n, dtype=bool)
    is_dc[(0,) * n] = True
    is_P = (np.abs(lam_n) > 1e-10) & (~is_dc)
    is_N = (np.abs(lam_n) <= 1e-10) & (~is_dc)

    f_N = np.where(is_N, f, 0.0 + 0.0j)
    f_P = np.where(is_P, f, 0.0 + 0.0j)
    h_N = np.fft.ifftn(f_N).real
    h_P = np.fft.ifftn(f_P).real

    # Thm B6.1 pointwise defect identity:
    # d(x) = h_N^2 - (1 - 2 rho) h_N - rho(1-rho) == h_P^2 + (1 - 2*1_I) h_P
    d_lhs = (h_N ** 2) - (1.0 - 2.0 * rho) * h_N - rho * (1.0 - rho)
    d_rhs = (h_P ** 2) + (1.0 - 2.0 * ind) * h_P
    assert float(np.max(np.abs(d_lhs - d_rhs))) < 1e-11

    # Plancherel projection onto P: m^{-n} E_{conv->P} = ||Pi_P(d)||_2^2
    conv_NN = M_tot * np.fft.fftn(h_N ** 2)
    e_conv_P = float(np.sum(np.abs(conv_NN[is_P]) ** 2)) / (M_tot ** 2)
    e_conv_P_lam = float(np.sum(lam_n[is_P] * (np.abs(conv_NN[is_P]) ** 2))) / (M_tot ** 2)
    piP_hN2 = np.fft.ifftn(np.where(is_P, np.fft.fftn(h_N ** 2), 0.0 + 0.0j)).real
    assert math.isclose(e_conv_P / M_tot, float(np.sum(piP_hN2 ** 2)), rel_tol=1e-9, abs_tol=1e-12)

    d_l2 = float(np.linalg.norm(d_lhs))
    hP_l2 = float(np.linalg.norm(h_P))
    hN_l2 = float(np.linalg.norm(h_N))
    hP_l4_sq = float(np.sqrt(np.sum(h_P ** 4)))
    hP_l3_cu = float(np.sum(np.abs(h_P) ** 3))
    assert d_l2 <= hP_l2 + hP_l4_sq + 1e-11
    assert d_l2 >= hP_l2 - hP_l4_sq - 1e-11
    assert math.sqrt(e_conv_P / M_tot) <= d_l2 + 1e-11

    # Lambda-norm inequalities (using <v, M_opt^{otimes n} v> = m^{-n} sum lam_n |hat(v)|^2)
    def lam_norm(v: np.ndarray) -> float:
        fv = np.fft.fftn(v)
        return math.sqrt(max(0.0, float(np.sum(lam_n * (np.abs(fv) ** 2))) / M_tot))

    d_lam = lam_norm(d_lhs)
    hP2_lam = lam_norm(h_P ** 2)
    sign_hP_lam = lam_norm((1.0 - 2.0 * ind) * h_P)
    lam_gap = float(N) * (1.0 - float(N) / (th ** n))
    assert math.isclose(lam_norm(h_P) ** 2, lam_gap, rel_tol=1e-9, abs_tol=1e-11)
    assert math.sqrt(e_conv_P_lam / M_tot) <= d_lam + 1e-10
    assert d_lam <= hP2_lam + sign_hP_lam + 1e-10

    # Thm B6.2 exact L^3 signed deficit identity and Holder/CS bound
    expected_g3 = float(N) * (1.0 - 3.0 * rho + 2.0 * (rho ** 2))
    hN_l3_signed = float(np.sum(h_N ** 3))
    delta3 = (expected_g3 - hN_l3_signed) / float(N)

    # Exact identity: N * delta3 == 3 <Pi_P(h_N^2), h_P> + 3 <h_N, h_P^2> + sum h_P^3
    t1 = 3.0 * float(np.sum(piP_hN2 * h_P))
    t2 = 3.0 * float(np.sum(h_N * (h_P ** 2)))
    t3 = float(np.sum(h_P ** 3))
    assert math.isclose(float(N) * delta3, t1 + t2 + t3, rel_tol=1e-9, abs_tol=1e-11)

    # Exact alignment check: <Pi_P(h_N^2), h_P> == ||h_P||_2^2 - 2 sum_{x in I} h_P^2 + sum h_P^3
    align_rhs = (hP_l2 ** 2) - 2.0 * float(np.sum((h_P ** 2) * ind)) + t3
    assert math.isclose(t1 / 3.0, align_rhs, rel_tol=1e-9, abs_tol=1e-11)

    # Holder/CS upper bound
    holder_rhs = 3.0 * math.sqrt(e_conv_P / M_tot) * hP_l2 + 3.0 * hN_l2 * hP_l4_sq + hP_l3_cu
    assert float(N) * abs(delta3) <= holder_rhs + 1e-10

    # Exact L^4 defect identity
    d_l4_rhs = (
        float(np.sum(h_N ** 4))
        - 2.0 * (1.0 - 2.0 * rho) * hN_l3_signed
        + (1.0 - 6.0 * rho + 6.0 * (rho ** 2)) * (hN_l2 ** 2)
        + float(N) * rho * ((1.0 - rho) ** 2)
    )
    assert math.isclose(d_l2 ** 2, d_l4_rhs, rel_tol=1e-9, abs_tol=1e-11)

    return {
        "N": float(N),
        "d_l2_sq_over_N": (d_l2 ** 2) / float(N),
        "hP_l2_sq_over_N": (hP_l2 ** 2) / float(N),
        "hP_l4_4_over_N": (hP_l4_sq ** 2) / float(N),
        "e_conv_P_over_MN": e_conv_P / (M_tot * float(N)),
        "e_conv_P_lam_over_MN": e_conv_P_lam / (M_tot * float(N)),
        "lam_gap_over_N": lam_gap / float(N),
        "delta3": delta3,
        "holder_rhs_over_N": holder_rhs / float(N),
        "hN_l4_over_N": float(np.sum(h_N ** 4)) / float(N),
    }


def run_section_1_idempotence() -> None:
    print("=" * 84)
    print("SECTION 1 (M1): L^3 / L^4 / Holder / Plancherel Almost-Idempotence (Thm B6.1-B6.2)")
    print("=" * 84)

    witnesses = bk.build_verified_witnesses(verify=True)
    c5p4 = pic.build_c5_p4_25()
    cases = [
        ("C5_sq(5)", 5, witnesses["C5_sq"]),
        ("C5_p4(25)", 5, c5p4),
        ("C7_sq(10)", 7, witnesses["C7_sq"]),
        ("C7_cube(33)", 7, witnesses["C7_cube"]),
        ("C7_p4(108)", 7, witnesses["C7_p4"]),
        ("C7_p5(367)", 7, witnesses["C7_p5"]),
    ]

    # Cross-check against @lab-coder's probe_idempotent_conv_results.json if present
    probe_json = CODER_C6_DIR / "probe_idempotent_conv_results.json"
    probe_map: Dict[str, Dict[str, Any]] = {}
    if probe_json.is_file():
        pdata = json.loads(probe_json.read_text(encoding="utf-8"))
        for c in pdata["cases"]:
            probe_map[c["name"]] = c

    for cname, m, pts in cases:
        res = verify_idempotence_lp_identities(pts, m)
        if cname in probe_map:
            pc = probe_map[cname]
            assert math.isclose(res["d_l2_sq_over_N"], pc["idemp_defect_over_N"], rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(res["hN_l4_over_N"], pc["hN_l4_over_N"], rel_tol=1e-9, abs_tol=1e-12)
        if m == 5:
            assert res["d_l2_sq_over_N"] < 1e-24 and abs(res["delta3"]) < 1e-12
        print(
            f"  {cname:12s}: ||d||2^2/N={res['d_l2_sq_over_N']:.5f}, ||hP||2^2/N={res['hP_l2_sq_over_N']:.5f}, "
            f"||hP||4^4/N={res['hP_l4_4_over_N']:.5f}, E_conv_lam/(7^n*N)={res['e_conv_P_lam_over_MN']:.5f} "
            f"(Lam_gap/N={res['lam_gap_over_N']:.5f}), Delta3={res['delta3']:.5f} <= {res['holder_rhs_over_N']:.5f}"
        )

    # All 1,016 Aut(C7^3) orbits + 20 greedy C7^3 sets
    orbits = bk.load_c7_cube_all_33_orbits()
    d3_orbs, d2_orbs = [], []
    for orb in orbits:
        r = verify_idempotence_lp_identities(orb, 7)
        d3_orbs.append(r["delta3"])
        d2_orbs.append(r["d_l2_sq_over_N"])
    print(
        f"[OK] Thm B6.1-B6.2 verified on ALL {len(orbits)} C7^3(33) orbits: "
        f"||d||2^2/N in [{min(d2_orbs):.5f}, {max(d2_orbs):.5f}], "
        f"Delta3 in [{min(d3_orbs):.5f}, {max(d3_orbs):.5f}]"
    )

    d3_greedy, d2_greedy = [], []
    for seed in range(20):
        gpts = pic.greedy_maximal_c7_cube(seed)
        r = verify_idempotence_lp_identities(gpts, 7)
        d3_greedy.append(r["delta3"])
        d2_greedy.append(r["d_l2_sq_over_N"])
    print(
        f"[OK] Verified on 20 greedy maximal C7^3 sets: "
        f"||d||2^2/N in [{min(d2_greedy):.5f}, {max(d2_greedy):.5f}], "
        f"Delta3 in [{min(d3_greedy):.5f}, {max(d3_greedy):.5f}]"
    )


# ---------------------------------------------------------------------------
# Section 2: Enlarged Non-PSD 1-Copy Cones (Thm B6.3 & theta_Hsq)
# ---------------------------------------------------------------------------

def solve_theta_hsq(A: np.ndarray) -> Tuple[float, float, float]:
    """
    Exact convex conic SDP for the Non-PSD Hadamard-Square Primal on vertex-transitive G:
      theta_Hsq(G) = max { sum(Y) : Y >= 0, diag(Y) = 1/n, Y_E = 0, Y^{o 2} <= Z, Z >> 0, Z_E = 0 },
    strictly dropping Y >> 0. Returns (val, min_eig(Y), min_eig(Z)).
    """
    n = A.shape[0]
    Z = cp.Variable((n, n), symmetric=True)
    ne_i, ne_j = np.where(np.triu(1 - A - np.eye(n, dtype=A.dtype), 1) == 1)
    y_off = cp.Variable(len(ne_i), nonneg=True) if len(ne_i) > 0 else None

    cons = [Z >> 0, cp.diag(Z) == 1.0 / float(n * n)]
    obj_expr: Any = 1.0
    if y_off is not None:
        cons.append(cp.square(y_off) <= Z[ne_i, ne_j])
        obj_expr = 1.0 + 2.0 * cp.sum(y_off)
    e_i, e_j = np.where(np.triu(A, 1) == 1)
    if len(e_i) > 0:
        cons.append(Z[e_i, e_j] == 0.0)

    prob = cp.Problem(cp.Maximize(obj_expr), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL, f"Hsq status: {prob.status}"

    Y = np.eye(n, dtype=float) / float(n)
    if y_off is not None:
        yo = np.maximum(np.asarray(y_off.value, dtype=float), 0.0)
        Y[ne_i, ne_j] = yo
        Y[ne_j, ne_i] = yo
    Zv = 0.5 * (np.asarray(Z.value, dtype=float) + np.asarray(Z.value, dtype=float).T)
    return float(np.sum(Y)), float(np.min(np.linalg.eigvalsh(Y))), float(np.min(np.linalg.eigvalsh(Zv)))


def run_section_2_enlarged_nonpsd() -> None:
    print("\n" + "=" * 84)
    print("SECTION 2 (M3): Tensor-Copositive Rigidity (Thm B6.3) & Non-PSD Prototype")
    print("=" * 84)

    graphs = bk.build_standard_graphs(include_harness_graphs=False)

    # 2A. Thm B6.3 explicit verification on 5x5 Horn matrix H_5 in COP_5 \ PSD_5
    H5 = 2.0 * (np.eye(5) + graphs["C5"]) - np.ones((5, 5))
    eigs_H5, V_H5 = np.linalg.eigh(H5)
    idx_min = int(np.argmin(eigs_H5))
    u = V_H5[:, idx_min]
    assert eigs_H5[idx_min] < -1.0
    B = np.array([[1.0, -1.0], [-1.0, 1.0]])  # exact 2*I_2 - J_2 = Lovasz slack on overline{K_2}
    z_kron = np.column_stack([np.maximum(u, 0.0), np.maximum(-u, 0.0)]).ravel()
    assert np.all(z_kron >= 0.0)
    val_HB = float(z_kron @ np.kron(H5, B) @ z_kron)
    assert math.isclose(val_HB, float(eigs_H5[idx_min]), rel_tol=1e-9)
    print(
        f"[OK] Thm B6.3 Horn Matrix H_5 witness: min_eig(H_5)={eigs_H5[idx_min]:.6f}, "
        f"z >= 0 => z^T (H_5 x B) z = {val_HB:.6f} < 0 (leaves COP_10 immediately!)."
    )

    # 2B. Non-PSD Hadamard-Square Primal Prototype theta_Hsq (strictly dropping Y >> 0)
    v_k2, e_k2, _ = solve_theta_hsq(bk.adj_K2())
    v_ok3, e_ok3, _ = solve_theta_hsq(np.zeros((3, 3), dtype=np.int8))
    v_c5, e_c5, _ = solve_theta_hsq(graphs["C5"])
    v_c7, e_c7, _ = solve_theta_hsq(graphs["C7"])
    v_c7c, e_c7c, _ = solve_theta_hsq(graphs["C7_compl"])
    v_c5sq, e_c5sq, _ = solve_theta_hsq(graphs["C5_sq"])

    assert math.isclose(v_k2, 1.0, abs_tol=1e-5) and math.isclose(v_ok3, 3.0, abs_tol=1e-5)
    assert e_c5 < -0.05 and e_c7 < -0.05 and e_c7c < -0.04 and e_c5sq < -0.04
    assert v_c5sq > (v_c5 ** 2) + 1.0  # supermultiplicative failure on G3!

    rep_hsq = bk.check_gates(
        {
            "K2": v_k2,
            "overline_K3": v_ok3,
            "C5": v_c5,
            "C7": v_c7,
            "C7_compl": v_c7c,
            "C5_sq": v_c5sq,
        },
        name="theta_Hsq(Y^{o2}>>0)",
        include_harness=False,
    )
    print("  " + rep_hsq.summary())
    print(
        f"  theta_Hsq exact conic values: K2={v_k2:.6f}, oK3={v_ok3:.6f}, C5={v_c5:.6f}(lam_min={e_c5:.5f}), "
        f"C7={v_c7:.6f}(lam_min={e_c7:.5f}), C7_compl={v_c7c:.6f}(lam_min={e_c7c:.5f}) | "
        f"C5_sq={v_c5sq:.6f} > C5^2={v_c5**2:.6f} (G3 supermultiplicative failure)."
    )


def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle6_banach.py — @inventor-banach Cycle 6 Independent Verification")
    run_section_1_idempotence()
    run_section_2_enlarged_nonpsd()
    print(f"\nAll Cycle 6 @inventor-banach checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
