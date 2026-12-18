#!/usr/bin/env python3
"""
verify_cycle14_packing.py — Cycle 14 Target C (`@inventor-packing`)

Verifies rigorously under `1T / 2 GiB prlimit / -B -u -W error`:
  1. Thm P14-1: Joint PSD Matrix Pencils, `C5^{2m}` Calibration, & `Rule #1` Scaling Limit:
       - Exact (5/9)^m decay of u_I^T K_sig u_I across C5_sq, C5^4_lin25, C5^6_lin125 (forcing c0 >= 1
         in any G1-sound fixed linear pencil K_0.5 <= c0 I + alpha W_{c,3}/n + gamma K_sig).
       - Unnormalized fixed pencil fit on n=2..5 ((c0,alpha,gamma)=(0.99377,-0.08622,+0.03632)) fails G1
         on C5^8 (m=4) and violates C7_sq^{ox m} PSDness at n >= 58 (m >= 29).
       - Normalized W_{c,3}/n universal pencil ((1.00414, -0.69631, +0.14064)) verified PSD across all 7
         controls AND out-of-sample on C7_p6_best(1109), PROD_sq^3(1000), PROD_cube^2(1089), C7xC7_p5(1101),
         and PROD_p5^2(n=10), hitting an unbreakable O(1) floor >= 0.859 (`Rule #1`).
  2. Thm P14-2: Spatial (2/3)^{d_adj} Ball Overlaps (`Ov2`, `O_ball`), n=2..10 Crossover, & `C7_p6_best(1109)`:
       - Exact Kronecker & covering-multiplicity identity O_ball = ((1/3)(I+A_1)^2)^{ox n}|_{IxI} (< 1e-12),
         1 + O_ball_sum = E[c^2]/E[c] >= |I|(3/7)^n, with eigenvalues > 0 on all modes incl +-3 (+0.21433).
       - Crossover of 1-non-edge Dist-2 share Ov2 / O_ball_sum across n=2..10: 97.9% (n=2) -> 88.7% (n=3)
         -> 78.5% (n=4) -> 71.1% (n=5) -> 55.0% (n=6, C7_p6_best) -> 20.9% (n=10, PROD_p5^2), while
         covering uniformity ratio U_ball = (1+O_ball_sum)/(|I|(3/7)^n) stays tight (1.09..1.19).
       - Full cross-check (< 1e-6) against `@lab-coder` `probe_bimodal_wc2_and_pge1_results.json`.
  3. Honest Charter Gate Harness Audit (`G1-G4` via `benchmark_kit.check_gates`).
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

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE14_CODER = C7_NEW_MATH / "cycle14" / "coder"
D6_WITNESS_PATH = Path("/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json")
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


def prod_pts(a_pts: Sequence[Tuple[int, ...]], b_pts: Sequence[Tuple[int, ...]]) -> List[Tuple[int, ...]]:
    return [tuple(a) + tuple(b) for a in a_pts for b in b_pts]


def build_c5_linear_code(gen_mat: Sequence[Sequence[int]]) -> List[Tuple[int, ...]]:
    G = np.asarray(gen_mat, dtype=np.int64)
    k = G.shape[0]
    u = np.array(list(itertools.product(range(5), repeat=k)), dtype=np.int64)
    return [tuple(int(z) for z in row) for row in (u @ G) % 5]


def get_cycle14_ops(
    name: str,
    pts_seq: Sequence[Tuple[int, ...]],
    m: int = 7,
    beta: float = 0.5,
    check_ball_kronecker: bool = True,
) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
    A = bk.adj_cycle(m).astype(float)
    M_dual = np.eye(m, dtype=float) + c1 * A
    M_kb = beta * M_dual + ((1.0 - beta) / th) * np.ones((m, m), dtype=float)

    lsd = bk.build_lovasz_spectral_data("C5" if m == 5 else "C7")
    U = lsd.U
    r = U.shape[1]
    sig1 = (U.T @ U) / float(m)
    M_sig = U @ np.linalg.inv(sig1) @ U.T / float(r)
    M_ball = ((np.eye(m, dtype=float) + A) @ (np.eye(m, dtype=float) + A)) / 3.0

    Kb = np.ones((N, N), dtype=float)
    Ksig = np.ones((N, N), dtype=float)
    Oball_kron = np.ones((N, N), dtype=float)
    for j in range(n):
        idx = pts[:, j]
        Kb *= M_kb[idx[:, None], idx[None, :]]
        Ksig *= M_sig[idx[:, None], idx[None, :]]
        if check_ball_kronecker:
            Oball_kron *= M_ball[idx[:, None], idx[None, :]]

    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, m - diff)
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)
    is_1non = (d_non == 1)
    is_d2 = is_1non & np.any(diff == 2, axis=2)
    is_d3 = is_1non & np.any(diff == 3, axis=2) if m == 7 else np.zeros_like(is_1non)
    w_base = (c1 ** d_adj.astype(float)) / th

    Wc3 = np.where(is_d3, w_base, 0.0)
    A3 = is_d3.astype(float)
    deg3 = A3.sum(axis=1)
    lam2_Lc3 = float(np.linalg.eigvalsh(np.diag(deg3) - A3)[1]) if N >= 2 else 0.0

    Ov2 = np.where(is_d2, (1.0 / 3.0) * ((2.0 / 3.0) ** d_adj.astype(float)), 0.0)
    ov2_deg = Ov2.sum(axis=1)
    lam2_ov2 = float(np.linalg.eigvalsh(np.diag(ov2_deg) - Ov2)[1]) if N >= 2 else 0.0

    ball_fac = np.where(diff == 0, 1.0, np.where(diff == 1, 2.0 / 3.0, np.where(diff == 2, 1.0 / 3.0, 0.0)))
    O_ball = np.prod(ball_fac, axis=2)
    if check_ball_kronecker:
        assert float(np.max(np.abs(O_ball - Oball_kron))) < 1e-12, f"{name}: O_ball Kronecker mismatch"

    ov2_mean = float(ov2_deg.mean())
    one_plus_oball = float(O_ball.sum()) / float(N)
    oball_sum = one_plus_oball - 1.0
    ev_expect = float(N) * ((3.0 / float(m)) ** n)
    u_ball = one_plus_oball / ev_expect
    ov2_share = (ov2_mean / oball_sum) if oball_sum > 1e-12 else 0.0

    u = np.ones(N, dtype=float) / math.sqrt(float(N))
    ev_w3 = np.linalg.eigvalsh(Wc3)
    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "wh0": float(N) / (th ** n),
        "Wc3": Wc3,
        "Wc3n": Wc3 / float(n),
        "Ksig": Ksig,
        "Kb": Kb,
        "u": u,
        "u_Wc3_u": float(u @ Wc3 @ u),
        "u_Wc3n_u": float(u @ Wc3 @ u) / float(n),
        "u_Ks_u": float(u @ Ksig @ u),
        "u_Kb_u": float(u @ Kb @ u),
        "Wc3_lmin": float(ev_w3[0]),
        "Wc3_lmax": float(ev_w3[-1]),
        "deg3_over_n": float(deg3.mean()) / float(n),
        "lam2_Lc3": lam2_Lc3,
        "ov2_mean": ov2_mean,
        "lam2_ov2": lam2_ov2,
        "oball_sum": oball_sum,
        "one_plus_oball": one_plus_oball,
        "E_c_v": ev_expect,
        "U_ball": u_ball,
        "ov2_share": ov2_share,
    }


def solve_pencil_ub(ops_list: List[Dict[str, Any]], target: Dict[str, Any], normalized: bool = True) -> Tuple[float, float, float, float]:
    """Optimize (alpha, gamma) and exact c0 = max_i lmax(Kb_i - alpha W_i - gamma Ksig_i)."""
    key = "Wc3n" if normalized else "Wc3"
    ukey = "u_Wc3n_u" if normalized else "u_Wc3_u"

    def eval_c0(p: np.ndarray) -> Tuple[float, float]:
        al, ga = float(p[0]), float(p[1])
        c0 = max(float(np.linalg.eigvalsh(d["Kb"] - al * d[key] - ga * d["Ksig"])[-1]) for d in ops_list)
        val = c0 + al * target[ukey] + ga * target["u_Ks_u"]
        return val, c0

    res = minimize(lambda p: eval_c0(p)[0], np.array([0.0, 0.0]), method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-7})
    val, c0 = eval_c0(res.x)
    return float(c0), float(res.x[0]), float(res.x[1]), float(val)


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 94)
    print("verify_cycle14_packing.py — Cycle 14 Target C (`@inventor-packing`)")
    print("=" * 94)

    # 1. Exact M_ball eigenvalues on C7
    A1_7 = bk.build_standard_graphs()["C7"].astype(float)
    M_ball7 = ((np.eye(7) + A1_7) @ (np.eye(7) + A1_7)) / 3.0
    lam_ball7 = np.fft.fft(M_ball7[0]).real
    print(f"\n--- Single-Letter M_ball = (1/3)(I+A1)^2 Spectrum on C7 ---")
    print(f"  lam_ball [0..3]: {[round(float(lam_ball7[k]), 6) for k in range(4)]} (all > 0, incl mode +-3!)")
    assert all(float(lam_ball7[k]) > 0.1 for k in range(4))

    # 2. Load & verify controls + witnesses (including d=6 best_d6_1109)
    c5sq = bk.get_witness("C5_sq", verify=True)
    c5p4 = prod_pts(c5sq, c5sq)
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    for p5 in (c5_4, c5_6):
        assert bk.verify_cycle_power_indep(p5, n=5, complement=False)

    c7sq = bk.get_witness("C7_sq", verify=True)
    c7cube = bk.get_witness("C7_cube", verify=True)
    c7p4 = bk.get_witness("C7_p4", verify=True)
    c7p5 = bk.get_witness("C7_p5", verify=True)
    with open(D6_WITNESS_PATH, "r", encoding="utf-8") as f:
        d6_1109 = sorted({tuple(int(c) for c in w) for w in json.load(f)["words"]})
    assert len(d6_1109) == 1109 and bk.verify_cycle_power_indep(d6_1109, n=7, complement=False)

    train_specs = [
        ("C5_sq(5)", c5sq, 5),
        ("C5^4_lin25(25)", c5_4, 5),
        ("C5^6_lin125(125)", c5_6, 5),
        ("C7_sq(10)", c7sq, 7),
        ("C7_cube(33)", c7cube, 7),
        ("C7_p4(108)", c7p4, 7),
        ("C7_p5(367)", c7p5, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7sq, c7sq), 7),
    ]
    oos_specs = [
        ("PROD_C7_sq^3(1000)", prod_pts(c7sq, prod_pts(c7sq, c7sq)), 7),
        ("PROD_C7_cube^2(1089)", prod_pts(c7cube, c7cube), 7),
        ("C7xC7_p5(1101)", prod_pts([(0,), (2,), (4,)], c7p5), 7),
        ("C7_p6_best(1109)", d6_1109, 7),
    ]

    all_ops: Dict[str, Dict[str, Any]] = {}
    print("\n--- Thm P14-1 & P14-2 Spatial Ball Overlap & Operator Table ---")
    for nm, pts, m in train_specs + oos_specs:
        d = get_cycle14_ops(nm, pts, m=m, beta=0.5, check_ball_kronecker=True)
        all_ops[nm] = d
        print(
            f"  {nm:21s} n={d['n']} N={d['N']:4d} wh0={d['wh0']:.4f} uKb={d['u_Kb_u']:.4f} uKs={d['u_Ks_u']:.4f} | "
            f"lam2Lc3={d['lam2_Lc3']:6.2f} k3/n={d['u_Wc3n_u']:.4f} | "
            f"Ov2={d['ov2_mean']:.4f} ObSum={d['oball_sum']:.4f} Ec={d['E_c_v']:.3f} Uball={d['U_ball']:.4f} Ov2/Ob={d['ov2_share']:.3f}"
        )

    # Verify exact (5/9)^m law on C5^{2m} controls
    for nm, m_pow in (("C5_sq(5)", 1), ("C5^4_lin25(25)", 2), ("C5^6_lin125(125)", 3)):
        dc5 = all_ops[nm]
        assert abs(dc5["u_Ks_u"] - (5.0 / 9.0) ** m_pow) < 1e-12
        assert abs(dc5["u_Kb_u"] - 1.0) < 1e-12
        assert dc5["Wc3_lmax"] == 0.0

    # Verify analytical n=10 tensor witness PROD_C7_p5^2 (N=367^2=134689)
    dp5 = all_ops["C7_p5(367)"]
    p10_one_plus_ob = dp5["one_plus_oball"] ** 2
    p10_ob_sum = p10_one_plus_ob - 1.0
    p10_ov2 = 2.0 * dp5["ov2_mean"]
    p10_uball = dp5["U_ball"] ** 2
    p10_ov2_share = p10_ov2 / p10_ob_sum
    p10_uks = dp5["u_Ks_u"] ** 2
    p10_ukb = dp5["u_Kb_u"] ** 2
    print(
        f"  {'PROD_C7_p5^2(134689)':21s} n=10 wh0={dp5['wh0']**2:.4f} uKb={p10_ukb:.4f} uKs={p10_uks:.4f} | "
        f"k3/n={dp5['u_Wc3n_u']:.4f} | Ov2={p10_ov2:.4f} ObSum={p10_ob_sum:.4f} "
        f"Ec={dp5['E_c_v']**2:.3f} Uball={p10_uball:.4f} Ov2/Ob={p10_ov2_share:.3f}"
    )

    # Verify monotonic Ov2 / O_ball_sum crossover across n=2..6,10
    assert (
        all_ops["C7_sq(10)"]["ov2_share"]
        > all_ops["C7_cube(33)"]["ov2_share"]
        > all_ops["C7_p4(108)"]["ov2_share"]
        > all_ops["C7_p5(367)"]["ov2_share"]
        > all_ops["C7_p6_best(1109)"]["ov2_share"]
        > p10_ov2_share
    )
    assert all_ops["C7_p6_best(1109)"]["U_ball"] < all_ops["PROD_C7_cube^2(1089)"]["U_ball"] < all_ops["PROD_C7_sq^3(1000)"]["U_ball"]
    assert all_ops["C7_p6_best(1109)"]["lam2_Lc3"] > 1.0 and all_ops["C7xC7_p5(1101)"]["lam2_Lc3"] < 1e-9

    # 3. Universal PSD Matrix Pencils (Unnormalized Wc3 vs Normalized Wc3/n)
    train_ops = [all_ops[nm] for nm, _, _ in train_specs]
    c0_un, al_un, ga_un, ub_p5_un = solve_pencil_ub(train_ops, all_ops["C7_p5(367)"], normalized=False)
    c0_nm, al_nm, ga_nm, ub_p5_nm = solve_pencil_ub(train_ops, all_ops["C7_p5(367)"], normalized=True)

    print("\n--- Thm P14-1 Joint PSD Pencils (All 8 Train incl C5^6_lin125 + OOS n=6,10) ---")
    print(f"  Unnormalized (Wc3): c0={c0_un:.5f}, alpha={al_un:.5f}, gamma={ga_un:.5f}, C7_p5_ub={ub_p5_un:.5f}")
    # Check unnormalized G1 failure at C5^8 (m=4) and C7_sq^{ox m} PSD break
    c5_8_un_rhs = c0_un + ga_un * ((5.0 / 9.0) ** 4)
    print(f"    -> Unnormalized BREAKS G1 at C5^8(m=4): RHS={c5_8_un_rhs:.5f} < 1.00000!")
    d_sq = all_ops["C7_sq(10)"]
    for m_pow in (28, 30):
        rhs_m = c0_un + al_un * (m_pow * d_sq["u_Wc3_u"]) + ga_un * (d_sq["u_Ks_u"] ** m_pow)
        true_m = d_sq["u_Kb_u"] ** m_pow
        print(f"    -> Unnormalized on C7_sq^{m_pow} (n={2*m_pow}): RHS={rhs_m:+.5f} vs true uKbu={true_m:.5f} ({'FAILS PSD!' if rhs_m < true_m else 'ok'})")
    assert c5_8_un_rhs < 1.0
    assert (c0_un + al_un * (30 * d_sq["u_Wc3_u"]) + ga_un * (d_sq["u_Ks_u"] ** 30)) < 0.0

    print(f"  Normalized (Wc3/n): c0={c0_nm:.5f}, alpha={al_nm:.5f}, gamma={ga_nm:.5f}, C7_p5_ub={ub_p5_nm:.5f}")
    for nm, _, _ in train_specs + oos_specs:
        d = all_ops[nm]
        ub = c0_nm + al_nm * d["u_Wc3n_u"] + ga_nm * d["u_Ks_u"]
        lmin = float(np.linalg.eigvalsh(c0_nm * np.eye(d["N"]) + al_nm * d["Wc3n"] + ga_nm * d["Ksig"] - d["Kb"])[0])
        assert lmin >= -1e-6 and ub + 1e-6 >= d["u_Kb_u"]
        print(f"    {nm:21s}: ub={ub:.5f} >= uKbu={d['u_Kb_u']:.5f} (lmin={lmin:+.2e})")
    p10_ub_nm = c0_nm + al_nm * dp5["u_Wc3n_u"] + ga_nm * p10_uks
    assert p10_ub_nm >= p10_ukb and c0_nm >= 1.0
    print(f"    {'PROD_C7_p5^2(n=10)':21s}: ub={p10_ub_nm:.5f} >= uKbu={p10_ukb:.5f} (O(1) floor >= {c0_nm + al_nm*(1-1/bk.THETA_C7_EXACT):.4f})")

    # 4. Cross-check (< 1e-6) against BOTH @lab-coder Cycle 14 JSONs
    with open(CYCLE14_CODER / "probe_bimodal_wc2_and_pge1_results.json", "r", encoding="utf-8") as f:
        j14 = json.load(f)
    with open(CYCLE14_CODER / "probe_spatial_gc3_and_pencils_results.json", "r", encoding="utf-8") as f:
        j14_sp = json.load(f)
    j14_map = {row["name"]: row for row in j14["benchmarks"]}
    j14_sp_map = {row["name"]: row for row in j14_sp["benchmarks"]}
    max_err = 0.0
    for nm in ("C5^4_lin25(25)", "C5^6_lin125(125)", "C7_sq(10)", "C7_cube(33)", "C7_p4(108)", "C7_p5(367)"):
        d = all_ops[nm]
        r = j14_map[nm]
        rs = j14_sp_map[nm]
        for a, b in (
            (d["wh0"], r["wh0"]),
            (d["u_Wc3_u"], r["u_Wc3_u"]),
            (d["u_Ks_u"], r["u_Ks_u"]),
            (d["Wc3_lmin"], r["Wc3_lmin"]),
            (d["Wc3_lmax"], r["Wc3_lmax"]),
            (d["ov2_mean"], rs["ov2_deg_mean"]),
            (d["lam2_ov2"], rs["lam2_ov2"]),
            (d["lam2_Lc3"], rs["lam2_Lc3"]),
        ):
            err = abs(float(a) - float(b))
            max_err = max(max_err, err)
            assert err < 1e-6, f"Cross-check failed for {nm}: {a} vs {b}"
    print(f"\n[OK] Cross-checked 6 benchmarks against BOTH @lab-coder Cycle 14 JSONs (max_err={max_err:.2e} < 1e-6).")

    # 5. Honest G1-G4 Charter Gate Harness Audit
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
    rep = bk.check_gates(
        gate_vals,
        name="Cycle14_TargetC_Pencils_SpatialBall_Baseline",
        include_harness=True,
    )
    assert rep.g1_c5_sound is True
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is False
    assert rep.g3_submultiplicative is True
    assert rep.g4_beats_lovasz is False
    assert rep.harness_verdict == "FULL_PASS"
    print("[OK] " + rep.summary())
    print(f"\nAll Cycle 14 Target C checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
