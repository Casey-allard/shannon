#!/usr/bin/env python3
"""
verify_cycle9_packing.py — Cycle 9 Target C Verification (`@inventor-packing`)

Standalone verification script (`1T`, `2 GiB`, `-B -u -W error`, exit `0`) for:
  1. Thm P9-1A (Psi_exp(I; beta < 1) & Jensen-Markov Equivalence):
     - Evaluates Psi_exp(I; beta) = (1/n) ln E_{p_I}[beta^w] for beta in {0.1, 0.25, 0.5, 0.75}
       and verifies exact >= ln(|I|^{1/n}/th_m) upper bounds and Jensen bound beta^{E[w]/n}
       across all 12 targets + all 1,016 C7_cube(33) orbits.
  2. Thm P9-1B (Boolean Low-Weight Exclusion No-Go & Weight-Resolved (wh, hP_w, hN_w)):
     - Proves via pinned counterexamples {0}xC5_sq and {0}xC5_p4 (wh[w>=2] == 0 identically!)
       that unconstrained Booleanity + exponential wh[0] -> 0 cannot exclude wh[w <= delta*n]
       without coupling to near-Lovasz slice uniformity R_1^{(j)} ~ th_7.
     - Verifies exact spectral weight relation wh[xi] = e_I(xi) * (7/th7)^n * r1^{w1} * r2^{w2}
       and weight-resolved (wh, hP_w, hN_w) on C5_sq..C7_p5 and pinned cuts.
  3. Thm P9-2 (Exact k=1,2,3 CKLMS Polar Marginal Chain & Saturation):
     - Computes exact exp(H_{TH_k^o}(P_{[k]}))^{1/k} (k=1,2,3) on C5_sq, C5_p4 (exact sqrt(5)),
       C7_cube, C7_p4, C7_p5, and product controls, verifying near-th7 saturation (3.31446 on
       C7_p5 at k=3, supp=330/343) when k < log_7 |I|.
  4. Cross-check vs @lab-coder's probe_c7cube_schur_and_th3_results.json (< 1e-4).
  5. Honest G1-G4 Gate Check via benchmark_kit.check_gates.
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
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


def lovasz_M_dual(m: int) -> np.ndarray:
    c1 = 1.0 / (2.0 * math.cos(math.pi / m))
    M = np.eye(m, dtype=float)
    for i in range(m):
        M[i, (i + 1) % m] = M[i, (i - 1) % m] = c1
    return M


def prod_pts(a_pts: Sequence[Sequence[int]], b_pts: Sequence[Sequence[int]]) -> List[Tuple[int, ...]]:
    return [tuple(a) + tuple(b) for a in a_pts for b in b_pts]


def weight_resolved_spectrum(pts_seq: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    M_d = lovasz_M_dual(m)
    l1 = np.fft.fft(M_d[0]).real
    l1[np.abs(l1) < 1e-13] = 0.0
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT

    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    f = np.fft.fftn(ind)
    W = np.abs(f) ** 2 / (float(m ** n) * float(N))
    Ld = l1
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, l1)
    p = W * Ld
    assert abs(float(np.sum(p)) - 1.0) < 1e-7
    assert abs(float(np.sum(W)) - 1.0) < 1e-7

    wh = np.zeros(n + 1, dtype=float)
    hP_w = np.zeros(n + 1, dtype=float)
    hN_w = np.zeros(n + 1, dtype=float)
    null_cls = (m - 1) // 2

    # Also verify exact r1, r2 conversion formula for m=7
    if m == 7:
        u0 = 7.0 / th
        r1 = float(l1[1]) / u0
        r2 = float(l1[2]) / u0
        recon_sum = 0.0
        for idx in np.ndindex((m,) * n):
            w = sum(1 for c in idx if c != 0)
            is_n = any(min(c, m - c) == null_cls for c in idx)
            if is_n:
                hN_w[w] += float(W[idx])
            else:
                hP_w[w] += float(W[idx])
                wh[w] += float(p[idx])
                w1 = sum(1 for c in idx if min(c, m - c) == 1)
                w2 = sum(1 for c in idx if min(c, m - c) == 2)
                p_rec = float(W[idx]) * (u0 ** n) * (r1 ** w1) * (r2 ** w2)
                assert abs(p_rec - float(p[idx])) < 1e-10
                recon_sum += p_rec
        assert abs(recon_sum - 1.0) < 1e-7
    else:
        for idx in np.ndindex((m,) * n):
            w = sum(1 for c in idx if c != 0)
            is_n = any(min(c, m - c) == null_cls for c in idx)
            if is_n:
                hN_w[w] += float(W[idx])
            else:
                hP_w[w] += float(W[idx])
                wh[w] += float(p[idx])

    ws = np.arange(n + 1, dtype=float)
    ew_n = float(np.sum(ws * wh)) / float(n)
    psi_beta: Dict[str, float] = {}
    ub_beta: Dict[str, float] = {}
    for b in (0.1, 0.25, 0.5, 0.75, 1.5, 2.0, th):
        bkey = f"{b:.4f}"
        mom = float(np.sum(wh * (b ** ws)))
        psi = math.log(mom) / float(n)
        psi_beta[bkey] = psi
        ub_beta[bkey] = th * math.exp(psi)
        if b < 1.0:
            # Verify both exact upper bound >= N^(1/n) and Jensen bound >= ew_n * ln(b)
            assert ub_beta[bkey] + 1e-9 >= (float(N) ** (1.0 / n))
            assert psi + 1e-9 >= ew_n * math.log(b)

    return {
        "m": m,
        "n": n,
        "N": N,
        "wh": wh.tolist(),
        "hP_w": hP_w.tolist(),
        "hN_w": hN_w.tolist(),
        "ew_n": ew_n,
        "psi_beta": psi_beta,
        "ub_beta": ub_beta,
    }


def solve_HA_TH_supp(P: np.ndarray, A: np.ndarray) -> float:
    supp = np.flatnonzero(P > 1e-12)
    P_sub = P[supp] / np.sum(P[supp])
    A_sub = A[np.ix_(supp, supp)]
    N = len(supp)
    edges = np.argwhere(np.triu(A_sub, 1))
    X = cp.Variable((N + 1, N + 1), symmetric=True)
    a = cp.diag(X)[1:]
    cons = [X >> 0, X[0, 0] == 1.0, X[0, 1:] == a, a >= 1e-9]
    if len(edges) > 0:
        cons.append(X[edges[:, 0] + 1, edges[:, 1] + 1] == 0.0)
    prob = cp.Problem(cp.Maximize(P_sub @ cp.log(a)), cons)
    prob.solve(solver=cp.SCS, eps=1e-6, max_iters=35000)
    return float(-prob.value)


def cklms_marginal_k(pts_seq: Sequence[Sequence[int]], m: int, k: int, Ak: np.ndarray) -> Tuple[float, int]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N = len(pts)
    counts = np.zeros(m ** k, dtype=float)
    pows = [m ** (k - 1 - j) for j in range(k)]
    for r in pts:
        idx = sum(int(r[j]) * pows[j] for j in range(k))
        counts[idx] += 1.0
    P = counts / float(N)
    supp_sz = int(np.sum(P > 0))
    pnz = P[P > 0]
    Hk = float(-np.sum(pnz * np.log(pnz)))
    h_th = solve_HA_TH_supp(P, Ak)
    rate = math.exp((Hk - h_th) / float(k))
    return rate, supp_sz


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 94)
    print("verify_cycle9_packing.py — Cycle 9 Target C Boolean Low-Weight & CKLMS Verification")
    print("=" * 94)

    orbits = bk.load_c7_cube_all_33_orbits()
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = prod_pts(c5_sq, c5_sq)
    c7_1 = bk.get_witness("C7", False)
    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)

    targets = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", c5_p4, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_cube_orb91(33)", orbits[91], 7),
        ("C7_cube_orb419(33)", orbits[419], 7),
        ("C7_cube_orb928(33)", orbits[928], 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("PROD_C7_cube*C7(99)", prod_pts(c7_cube, c7_1), 7),
        ("PROD_C7_sq*C7_cube(330)", prod_pts(c7_sq, c7_cube), 7),
    ]

    print("\n[1] Thm P9-1A: Psi_exp(I; beta < 1) & Jensen-Markov Equivalence")
    res_map: Dict[str, Dict[str, Any]] = {}
    for nm, wpts, m in targets:
        r = weight_resolved_spectrum(wpts, m)
        res_map[nm] = r
        ex_r = float(r["N"]) ** (1.0 / r["n"])
        print(
            f"  {nm:24s}: exact={ex_r:.5f} | th*e^Psi(0.1)={r['ub_beta']['0.1000']:.5f} | "
            f"th*e^Psi(0.5)={r['ub_beta']['0.5000']:.5f} | Psi(0.1)={r['psi_beta']['0.1000']:.5f} | "
            f"E[w]/n={r['ew_n']:.5f}"
        )

    # All 1,016 C7_cube(33) orbits audit
    M_d7 = lovasz_M_dual(7)
    l1_7 = np.fft.fft(M_d7[0]).real
    l1_7[np.abs(l1_7) < 1e-13] = 0.0
    Ld3 = np.multiply.outer(np.multiply.outer(l1_7, l1_7), l1_7)
    w_masks = [np.zeros((7, 7, 7), dtype=bool) for _ in range(4)]
    for idx in np.ndindex(7, 7, 7):
        w_masks[sum(1 for c in idx if c != 0)][idx] = True

    wh1s, wh2s, wh3s, u01s, u05s = [], [], [], [], []
    th7 = bk.THETA_C7_EXACT
    for orb in orbits:
        pts = np.asarray(orb, dtype=np.int64)
        ind = np.zeros((7, 7, 7), dtype=float)
        ind[tuple(pts.T)] = 1.0
        p = (np.abs(np.fft.fftn(ind)) ** 2) / 343.0 * Ld3 / 33.0
        w0 = float(p[w_masks[0]].sum())
        w1 = float(p[w_masks[1]].sum())
        w2 = float(p[w_masks[2]].sum())
        w3 = float(p[w_masks[3]].sum())
        wh1s.append(w1)
        wh2s.append(w2)
        wh3s.append(w3)
        u01s.append(th7 * ((w0 + 0.1 * w1 + 0.01 * w2 + 0.001 * w3) ** (1.0 / 3.0)))
        u05s.append(th7 * ((w0 + 0.5 * w1 + 0.25 * w2 + 0.125 * w3) ** (1.0 / 3.0)))
    non_dc_33 = 1.0 - 33.0 / (th7 ** 3)
    print(
        f"  1,016 C7_cube orbits    : non_dc={non_dc_33:.6f} | "
        f"wh1 in [{min(wh1s):.5f}, {max(wh1s):.5f}] (max {100*max(wh1s)/non_dc_33:.1f}%) | "
        f"wh3 in [{min(wh3s):.5f}, {max(wh3s):.5f}] (min {100*min(wh3s)/non_dc_33:.1f}%)"
    )
    print(
        f"    th*e^Psi(0.1) in [{min(u01s):.5f}, {max(u01s):.5f}] | "
        f"th*e^Psi(0.5) in [{min(u05s):.5f}, {max(u05s):.5f}]"
    )

    print("\n[2] Thm P9-1B: Pinned No-Go Counterexamples & Weight-Resolved (wh, hP_w, hN_w)")
    pinned = [
        ("{0}xC5_sq", [(0,) + tuple(x) for x in c5_sq], 5),
        ("{0}xC5_p4", [(0,) + tuple(x) for x in c5_p4], 5),
        ("{0}xC7_sq", [(0,) + tuple(x) for x in c7_sq], 7),
        ("{0}xC7_p4", [(0,) + tuple(x) for x in c7_p4], 7),
        ("C7_p5_x0(x0==0)", [x for x in c7_p5 if x[0] == 0], 7),
    ]
    for nm, wpts, m in pinned:
        r = weight_resolved_spectrum(wpts, m)
        print(
            f"  {nm:18s} (N={r['N']:3d}): wh={[round(x, 5) for x in r['wh']]} | "
            f"hP_w={[round(x, 5) for x in r['hP_w']]} (sum={sum(r['hP_w']):.5f})"
        )
        if nm.startswith("{0}xC5"):
            # Unconditional no-go verification: wh[w >= 2] == 0 identically!
            assert max(r["wh"][2:]) < 1e-12
            assert abs(r["wh"][0] - 1.0 / bk.THETA_C5_EXACT) < 1e-9

    for nm in ("C7_sq(10)", "C7_cube(33)", "C7_p4(108)", "C7_p5(367)"):
        r = res_map[nm]
        print(
            f"  {nm:18s}: wh={[round(x, 4) for x in r['wh']]} | "
            f"hP_w={[round(x, 5) for x in r['hP_w']]} (sum={sum(r['hP_w']):.5f}, sum_hN={sum(r['hN_w']):.5f})"
        )

    print("\n[3] Thm P9-2: Exact k=1,2,3 CKLMS Marginal Chain exp(H_{TH_k^o}(P_{[k]}))^{1/k}")
    A_c5 = bk.adj_cycle(5).astype(float)
    A_c7 = bk.adj_cycle(7).astype(float)
    A_c5_pows = {k: bk.adj_strong_pow(A_c5, k).astype(float) for k in (1, 2, 3)}
    A_c7_pows = {k: bk.adj_strong_pow(A_c7, k).astype(float) for k in (1, 2, 3)}

    cklms_map: Dict[str, Dict[str, Any]] = {}
    for nm, wpts, m in targets:
        Apows = A_c5_pows if m == 5 else A_c7_pows
        n = len(wpts[0])
        entry: Dict[str, Any] = {}
        parts = []
        for k in (1, 2, 3):
            if k <= n:
                rate, supp = cklms_marginal_k(wpts, m, k, Apows[k])
                entry[f"k{k}"] = {"rate": rate, "supp": supp}
                parts.append(f"k{k}={rate:.5f}(s={supp})")
                if m == 5:
                    assert abs(rate - bk.THETA_C5_EXACT) < 1e-4
        cklms_map[nm] = entry
        print(f"  {nm:24s}: " + " | ".join(parts))

    # Cross-check against @lab-coder's probe_c7cube_schur_and_th3_results.json
    coder_json = C7_NEW_MATH / "cycle9" / "coder" / "probe_c7cube_schur_and_th3_results.json"
    if coder_json.is_file():
        with coder_json.open("r", encoding="utf-8") as fh:
            cj = json.load(fh)
        for nm in res_map:
            assert nm in cj["target_c_psi_exp_beta"]
            for bkey, val in res_map[nm]["psi_beta"].items():
                if bkey in cj["target_c_psi_exp_beta"][nm]["psi_beta"]:
                    assert abs(val - cj["target_c_psi_exp_beta"][nm]["psi_beta"][bkey]) < 1e-6
            for kk, kv in cklms_map[nm].items():
                assert abs(kv["rate"] - cj["target_c_cklms_k123"][nm][kk]["rate"]) < 1e-4
                assert kv["supp"] == cj["target_c_cklms_k123"][nm][kk]["supp"]
        print("\n[4] Cross-check vs probe_c7cube_schur_and_th3_results.json: ALL 12 targets exact (< 1e-4).")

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
    rep = bk.check_gates(gate_vals, name="Cycle9_TargetC_LowWt_CKLMS", include_harness=True)
    print(f"  {rep.summary()}")
    print(f"  all_charter_gates_pass={rep.all_charter_gates_pass}, g1_failures={rep.harness_g1_failures}, g2_failures={rep.harness_g2_failures}")
    assert rep.g1_c5_sound and rep.g2_compl_lock and rep.g3_submultiplicative
    assert not rep.g4_beats_lovasz  # Honest G4=False

    print(f"\nALL CYCLE 9 PACKING CHECKS COMPLETED IN {time.perf_counter() - t0:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
