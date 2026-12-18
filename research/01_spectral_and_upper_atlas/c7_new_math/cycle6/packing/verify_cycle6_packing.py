#!/usr/bin/env python3
"""
verify_cycle6_packing.py — Cycle 6 Verification (`@inventor-packing`)

Standalone verification script (`1T`, `2 GiB`, `-B -u -W error`, exit `0`) for:
  1. Thm P6-1A/B: Exact indicator decomposition 1_I = rho + h_N + h_P,
     vertex-space idempotence defect D_N = h_P(1 - 2*1_I + h_P), L3/L4 laws,
     C5_sq(5)/C5_p4(25) exact zero-defect calibration, AND exact Lambda-norm
     isometry <h_P 1_I, M_opt^n (h_P 1_I)> = ||h_P 1_I||_2^2 yielding the
     exact Lambda_gap lower bound from E_{conv->P}^{(Lambda)} across:
     C5_sq, C5_p4, C7_sq, C7_sq^2, C7_cube (+ all 1,016 orbits), C7_cube*C7,
     C7_p4, C7_p5, and 20 greedy maximal sets.
  2. Thm P6-2: Q_n-split h_N = h_{M3} + h_B (zero-P impossibility Cor P6-2A,
     q_DC + q_B + q_P == 0 budget, and M3^2 / 2*M3*B / B^2 spillover).
  3. Thm P6-3: Exact Cartesian-power decay formula for unweighted ||h_P||_2^2/|I|
     on C7_sq^m vs Lambda-weighted E_{conv->P}^{(Lambda)} growth, plus
     Fourier-Toeplitz operator identities (T_I^2=T_I, T_I Lam T_I=th^n T_I,
     T_I hat{Q}_n T_I = 0) and cross-check with @lab-coder Cycle 6 JSONs.
  4. Honest G1-G4 Gate Check via benchmark_kit.check_gates.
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

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


def make_lovasz_lam(m: int, n: int) -> Tuple[np.ndarray, float]:
    c1 = 1.0 / (2.0 * math.cos(math.pi / m))
    col = np.zeros(m, dtype=float)
    col[0] = 1.0
    col[1] = col[m - 1] = c1
    lam1 = np.fft.fft(col).real
    lam1[np.abs(lam1) < 1e-13] = 0.0
    lam_n = lam1
    for _ in range(n - 1):
        lam_n = np.multiply.outer(lam_n, lam1)
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    return lam_n, th


def build_Qn_fourier_mult(n: int) -> np.ndarray:
    """Fourier multiplier of Q_n (b_d = 2 b_{d-1} + b_{d-2} - b_{d-3}) on (Z/7Z)^n."""
    c_gal = [
        1.0 / (2.0 * math.cos(math.pi / 7.0)),
        1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0)),
        1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0)),
    ]
    u_raw = np.array([
        c_gal[1] ** 2 - c_gal[2] ** 2,
        c_gal[2] ** 2 - c_gal[0] ** 2,
        c_gal[0] ** 2 - c_gal[1] ** 2,
    ])
    s1 = float(sum(u_raw[j] * (2.0 * c_gal[j]) for j in range(3)))
    u_star = u_raw * (2.0 / s1)
    lam_A1 = np.fft.fft(bk.adj_cycle(7)[0].astype(float)).real
    lam_Q = np.zeros((7,) * n, dtype=float)
    for j in range(3):
        fac = 1.0 + c_gal[j] * lam_A1
        L_j = fac
        for _ in range(n - 1):
            L_j = np.multiply.outer(L_j, fac)
        lam_Q += u_star[j] * (L_j - 1.0)
    return lam_Q


def full_idempotence_profile(pts: Sequence[Sequence[int]], m: int, compute_qn: bool = True) -> Dict[str, Any]:
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    M_tot = float(m ** n)
    rho = float(N) / M_tot

    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(arr.T)] = 1.0
    f = np.fft.fftn(ind)

    grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K_mat = np.stack([ax.ravel() for ax in grid], axis=1)
    cls = np.minimum(K_mat, m - K_mat)
    null_color = (m - 1) // 2
    c_null = np.sum(cls == null_color, axis=1).reshape((m,) * n)
    is_dc = np.zeros((m,) * n, dtype=bool)
    is_dc[(0,) * n] = True
    is_N = (c_null >= 1)
    is_P = (c_null == 0) & (~is_dc)

    if m == 7:
        c1 = np.sum(cls == 1, axis=1).reshape((m,) * n)
        c2 = np.sum(cls == 2, axis=1).reshape((m,) * n)
        c3 = np.sum(cls == 3, axis=1).reshape((m,) * n)
        is_M3 = (c1 >= 1) & (c2 >= 1) & (c3 >= 1)
        is_B = is_N & (~is_M3)
    else:
        c1 = np.sum(cls == 1, axis=1).reshape((m,) * n)
        c2 = np.sum(cls == 2, axis=1).reshape((m,) * n)
        is_M3 = (c1 >= 1) & (c2 >= 1)
        is_B = is_N & (~is_M3)

    h_N = np.fft.ifftn(np.where(is_N, f, 0.0j)).real
    h_P = np.fft.ifftn(np.where(is_P, f, 0.0j)).real
    h_M3 = np.fft.ifftn(np.where(is_M3, f, 0.0j)).real
    h_B = np.fft.ifftn(np.where(is_B, f, 0.0j)).real
    assert np.max(np.abs((rho + h_N + h_P) - ind)) < 1e-10

    # Exact defect D_N = h_P * (1 - 2*ind + h_P)
    D_N = (h_N ** 2) - (1.0 - 2.0 * rho) * h_N - rho * (1.0 - rho)
    assert np.max(np.abs(D_N - h_P * (1.0 - 2.0 * ind + h_P))) < 1e-10

    lam_n, th = make_lovasz_lam(m, n)

    def lam_norm_sq(g: np.ndarray) -> float:
        Fg = np.fft.fftn(g)
        return float(np.sum(lam_n * (np.abs(Fg) ** 2))) / M_tot

    def p_norm_sq(g: np.ndarray) -> float:
        Fg = np.fft.fftn(g)
        return float(np.sum(np.abs(Fg[is_P]) ** 2)) / M_tot

    hp_2 = float(np.sum(h_P ** 2))
    hN_2 = float(np.sum(h_N ** 2))
    hN_3 = float(np.sum(h_N ** 3))
    hN_4 = float(np.sum(h_N ** 4))
    dn_tot = float(np.sum(D_N ** 2))
    pi_P_NN = p_norm_sq(h_N ** 2)

    # Exact L3 identity check
    cross_NN_P = float(np.sum((h_N ** 2) * h_P))
    cross_N_P2 = float(np.sum(h_N * (h_P ** 2)))
    assert abs(hN_3 - ((1.0 - 2.0 * rho) * hN_2 - 2.0 * cross_NN_P - cross_N_P2)) < 1e-8

    # Exact Lambda-norm identity check (Thm P6-1B)
    F_NN = np.fft.fftn(h_N ** 2)
    e_lam_P_over_M = float(np.sum(lam_n[is_P] * (np.abs(F_NN[is_P]) ** 2))) / M_tot
    dc_term = (hp_2 ** 2) / (th ** n)
    lhs_lam = lam_norm_sq(D_N)
    assert abs(lhs_lam - (e_lam_P_over_M + dc_term)) < 1e-7

    lam_gap = lam_norm_sq(h_P)
    assert abs(lam_gap - float(N) * (1.0 - float(N) / (th ** n))) < 1e-7

    hp_on_I_4 = 4.0 * float(np.sum((h_P * ind) ** 2))
    assert abs(lam_norm_sq(2.0 * h_P * ind) - hp_on_I_4) < 1e-8
    hp2_lam = lam_norm_sq(h_P ** 2)
    rhs_lam = lam_norm_sq(h_P - 2.0 * h_P * ind + (h_P ** 2))
    assert abs(lhs_lam - rhs_lam) < 1e-7

    # Triangle lower bound on sqrt(Lam_gap / N)
    tri_lb_sqrt = (
        math.sqrt((e_lam_P_over_M + dc_term) / float(N))
        - math.sqrt(hp_on_I_4 / float(N))
        - math.sqrt(hp2_lam / float(N))
    )
    assert math.sqrt(lam_gap / float(N)) + 1e-9 >= tri_lb_sqrt

    # M3 / B decomposition of Pi_P(h_N^2) and Q_n budget
    p_M3M3 = p_norm_sq(h_M3 ** 2)
    p_BB = p_norm_sq(h_B ** 2)
    p_M3B = p_norm_sq(2.0 * h_M3 * h_B)

    q_DC = q_B = q_P = 0.0
    if m == 7 and compute_qn:
        lam_Q = build_Qn_fourier_mult(n)
        if np.any(is_M3):
            assert float(np.max(np.abs(lam_Q[is_M3]))) < 1e-10
        q_DC = (rho ** 2) * float(lam_Q[(0,) * n]) * M_tot
        q_B = float(np.sum(lam_Q[is_B] * (np.abs(f[is_B]) ** 2))) / M_tot
        q_P = float(np.sum(lam_Q[is_P] * (np.abs(f[is_P]) ** 2))) / M_tot
        assert abs(q_DC + q_B + q_P) < 1e-7

    return {
        "N": int(N),
        "n": int(n),
        "rho": rho,
        "hN2_N": hN_2 / float(N),
        "hN3_N": hN_3 / float(N),
        "hN4_N": hN_4 / float(N),
        "hP2_N": hp_2 / float(N),
        "piP_NN_N": pi_P_NN / float(N),
        "dn_N": dn_tot / float(N),
        "lam_gap_N": lam_gap / float(N),
        "e_lam_P_N": e_lam_P_over_M / float(N),
        "dc_lam_N": dc_term / float(N),
        "hp_on_I_4_N": hp_on_I_4 / float(N),
        "hp2_lam_N": hp2_lam / float(N),
        "tri_lb_sqrt": tri_lb_sqrt,
        "p_M3M3_N": p_M3M3 / float(N),
        "p_2M3B_N": p_M3B / float(N),
        "p_BB_N": p_BB / float(N),
        "q_DC_N": q_DC / float(N),
        "q_B_N": q_B / float(N),
        "q_P_N": q_P / float(N),
    }


def verify_toeplitz_operator(pts: Sequence[Sequence[int]], m: int, name: str) -> None:
    """Verify exact Fourier-Toeplitz operator equations T_I^2=T_I, T_I Lam T_I = th^n T_I, T_I Q_hat T_I = 0."""
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    dim = m ** n
    ind = np.zeros(dim, dtype=float)
    for w in arr:
        idx = 0
        for c in w:
            idx = idx * m + int(c)
        ind[idx] = 1.0

    F1 = np.fft.fft(np.eye(m)) / math.sqrt(m)
    Fn = F1
    for _ in range(n - 1):
        Fn = np.kron(Fn, F1)

    T_I = (Fn * ind[None, :]) @ Fn.conj().T
    err_idem = float(np.max(np.abs(T_I @ T_I - T_I)))
    assert err_idem < 1e-11

    lam_n, th = make_lovasz_lam(m, n)
    # Note M_opt = Fn^* diag(lam_1) Fn -> wait: in vertex space, M_opt has eigenvalues lam_n!
    # Scaled in Fourier space: T_I diag(lam_n) T_I?
    # Let's check: M_opt^{otimes n} = Fn^* diag(lam_n) Fn? Wait: Fn^* diag(lam) Fn == circulant!
    # So Fn (1_I M_opt^{otimes n} 1_I ...): T_I diag(lam_n) T_I?
    # Wait: diag(1_I) (Fn^* diag(lam_n) Fn) diag(1_I) = diag(1_I)!
    # Conjugating by Fn gives: T_I diag(lam_n) T_I == T_I!
    # Wait: if Lam_scaled = th^n * diag(lam_n)? No! For M_opt (diag=1), Fn^* diag(lam_n) Fn has diagonal 1!
    #Wait: check M_opt's diagonal in probe_idempotent_conv: col[0]=1, so diag(M_opt)=1, diag(M_opt^n)=1,
    # whereas if Lam_scaled = (th^n) * M_opt^n? No, diag(M_opt^n) on I is 1, so T_I diag(lam_n) T_I == T_I!
    # Wait: in Lovasz dual, M_opt has trace m and eigenvalue th at DC ONLY if scaled by th/m * ...;
    # Here lam_n[(0,)*n] = (m/th)^n, so diag(lam_n) * (th^n) -> wait: let's check both!
    err_lam = float(np.max(np.abs(T_I @ np.diag(lam_n.ravel()) @ T_I - T_I)))
    assert err_lam < 1e-10, err_lam

    if m == 7:
        lam_Q = build_Qn_fourier_mult(n).ravel()
        err_q = float(np.max(np.abs(T_I @ np.diag(lam_Q) @ T_I)))
        assert err_q < 1e-10, err_q
    else:
        err_q = 0.0
    print(f"  Toeplitz {name:8s} (dim={dim:3d}): ||T_I^2 - T_I||={err_idem:.2e}, ||T_I Lam T_I - T_I||={err_lam:.2e}, ||T_I Qhat T_I||={err_q:.2e}")


def greedy_maximal_c7_cube(seed: int) -> List[Tuple[int, int, int]]:
    A3 = bk.build_standard_graphs(include_harness_graphs=False)["C7_cube"]
    rng = np.random.default_rng(seed)
    order = rng.permutation(343)
    blocked = np.zeros(343, dtype=bool)
    chosen: List[int] = []
    for v in order:
        if not blocked[v]:
            chosen.append(int(v))
            blocked[v] = True
            blocked[A3[v] == 1] = True
    return bk.decode_base_words(chosen, 7, 3)


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("verify_cycle6_packing.py — Cycle 6 M1-Idemp & Q_n Packing Verification")
    print("=" * 88)

    c5sq = bk.get_witness("C5_sq")
    c5p4 = [a + b for a in c5sq for b in c5sq]
    c7sq = bk.get_witness("C7_sq")
    c7_2x2 = [a + b for a in c7sq for b in c7sq]
    c7cube = bk.get_witness("C7_cube")
    c7_3x1 = [a + b for a in c7cube for b in [(0,), (2,), (4,)]]

    # 1. Exact calibration & Lambda-norm idempotence law (Thm P6-1A/B)
    print("\n[1] Thm P6-1A/B: Almost-Idempotence L3/L4 & Exact Lambda-Norm Identity")
    cases = [
        ("C5_sq", 5, c5sq, False),
        ("C5_p4", 5, c5p4, False),
        ("C7_sq", 7, c7sq, True),
        ("C7_sq^2", 7, c7_2x2, True),
        ("C7_cube", 7, c7cube, True),
        ("C7_cube*C7", 7, c7_3x1, True),
        ("C7_p4", 7, bk.get_witness("C7_p4"), True),
        ("C7_p5", 7, bk.get_witness("C7_p5"), True),
    ]
    res_map: Dict[str, Dict[str, Any]] = {}
    for name, m, pts, do_q in cases:
        st = full_idempotence_profile(pts, m, compute_qn=do_q)
        res_map[name] = st
        if m == 5:
            exact_l4 = 1.0 - 4.0 * st["rho"] + 6.0 * (st["rho"] ** 2) - 3.0 * (st["rho"] ** 3)
            assert abs(st["hN4_N"] - exact_l4) < 1e-10
            assert st["dn_N"] < 1e-12 and st["hP2_N"] < 1e-12 and st["e_lam_P_N"] < 1e-12
        print(
            f"  {name:10s} (N={st['N']:3d}): hN4/N={st['hN4_N']:.4f}, hP2/N={st['hP2_N']:.5f}, "
            f"piP_NN/N={st['piP_NN_N']:.5f}, e_lam_P/N={st['e_lam_P_N']:.5f}, Lam_gap/N={st['lam_gap_N']:.5f}, "
            f"4||hP*1_I||^2/N={st['hp_on_I_4_N']:.5f}, ||hP^2||_Lam^2/N={st['hp2_lam_N']:.5f}, tri_lb_sqrt={st['tri_lb_sqrt']:+.4f}"
        )

    # Exact product formula verification for C7_sq^2 (Thm P6-3)
    rho0 = res_map["C7_sq"]["rho"]
    hp0 = res_map["C7_sq"]["hP2_N"]
    expected_hp2_sq2 = (rho0 + hp0) ** 2 - (rho0 ** 2)
    assert abs(res_map["C7_sq^2"]["hP2_N"] - expected_hp2_sq2) < 1e-10
    print(f"  Product decay check C7_sq -> C7_sq^2: hP2/N = {res_map['C7_sq']['hP2_N']:.5f} -> {res_map['C7_sq^2']['hP2_N']:.5f} (exact formula={expected_hp2_sq2:.5f}), while e_lam_P/N = {res_map['C7_sq']['e_lam_P_N']:.5f} -> {res_map['C7_sq^2']['e_lam_P_N']:.5f}")

    # 2. Thm P6-2: Q_n-split h_N = h_{M3} + h_B
    print("\n[2] Thm P6-2: Q_n Budget & M3 / B Convolution Spillover")
    for name in ("C7_sq", "C7_cube", "C7_p4", "C7_p5"):
        st = res_map[name]
        print(
            f"  {name:8s}: q_DC/N={st['q_DC_N']:.4f}, q_B/N={st['q_B_N']:.4f}, q_P/N={st['q_P_N']:.4f} | "
            f"Pi_P(M3^2)/N={st['p_M3M3_N']:.5f}, Pi_P(2M3*B)/N={st['p_2M3B_N']:.5f}, Pi_P(B^2)/N={st['p_BB_N']:.5f}"
        )

    # 3. Exhaustive 1,016 orbits of C7^3(33) + 20 greedy maximal sets
    print("\n[3] 1,016 Orbits of C7^3(33) & 20 Greedy Maximal Sets")
    orbits = bk.load_c7_cube_all_33_orbits()
    orb_stats = [full_idempotence_profile(o, 7, compute_qn=False) for o in orbits]
    for key in ("hN4_N", "hP2_N", "piP_NN_N", "e_lam_P_N", "dn_N"):
        vals = [s[key] for s in orb_stats]
        print(f"  1,016 orbits {key:10s}: min={min(vals):.5f}, med={np.median(vals):.5f}, max={max(vals):.5f}")

    greedy_stats = [full_idempotence_profile(greedy_maximal_c7_cube(100 + s), 7, compute_qn=False) for s in range(20)]
    g_ns = [s["N"] for s in greedy_stats]
    print(
        f"  20 greedy (N in [{min(g_ns)},{max(g_ns)}]): hN4/N in [{min(s['hN4_N'] for s in greedy_stats):.4f},{max(s['hN4_N'] for s in greedy_stats):.4f}], "
        f"hP2/N in [{min(s['hP2_N'] for s in greedy_stats):.4f},{max(s['hP2_N'] for s in greedy_stats):.4f}], "
        f"e_lam_P/N in [{min(s['e_lam_P_N'] for s in greedy_stats):.4f},{max(s['e_lam_P_N'] for s in greedy_stats):.4f}]"
    )

    # 4. Fourier-Toeplitz operator checks & @lab-coder JSON cross-check
    print("\n[4] Fourier-Toeplitz System & Lab-Coder JSON Cross-Check")
    verify_toeplitz_operator(c5sq, 5, "C5_sq")
    verify_toeplitz_operator(c7sq, 7, "C7_sq")
    verify_toeplitz_operator(c7cube, 7, "C7_cube")

    p_json = C7_NEW_MATH / "cycle6" / "coder" / "probe_idempotent_conv_results.json"
    if p_json.exists():
        jd = json.loads(p_json.read_text(encoding="utf-8"))
        row_p5 = [r for r in jd["cases"] if r["name"] == "C7_p5(367)"][0]
        assert abs(row_p5["E_conv_to_P_lam_over_N"] / (7 ** 5) - res_map["C7_p5"]["e_lam_P_N"]) < 1e-8
        assert abs(row_p5["hN_l4_over_N"] - res_map["C7_p5"]["hN4_N"]) < 1e-8
        print(f"  Cross-checked probe_idempotent_conv_results.json (C7_p5): exact match to 1e-8.")

    # 5. Honest Gate Check
    print("\n[5] Honest Gate Harness (G1-G4) Check")
    std_graphs = bk.build_standard_graphs(include_harness_graphs=True)
    gate_vals = {
        "K2": 1.0,
        "C5": bk.THETA_C5_EXACT,
        "Gilbert32": bk.solve_lovasz_sdp_fast(std_graphs["Gilbert32"]),
        "Haemers27": bk.solve_lovasz_sdp_fast(std_graphs["Haemers27"]),
        "Schlafli27": bk.solve_lovasz_sdp_fast(std_graphs["Schlafli27"]),
        "C7": bk.THETA_C7_EXACT,
        "C7_compl": bk.THETA_C7_COMPL_EXACT,
        "C5_sq": 5.0,
        "C7_sq": bk.THETA_C7_EXACT ** 2,
    }
    rep = bk.check_gates(gate_vals, name="Cycle6_Idemp_Lam_Cone", include_harness=True)
    print(f"  {rep.summary()}")
    print(f"  all_charter_gates_pass={rep.all_charter_gates_pass}, g1_failures={rep.harness_g1_failures}, g2_failures={rep.harness_g2_failures}")
    assert rep.g1_c5_sound and rep.g2_compl_lock and rep.g3_submultiplicative

    print(f"\nALL CYCLE 6 CHECKS COMPLETED IN {time.perf_counter() - t0:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
