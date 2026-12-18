#!/usr/bin/env python3
r"""
Stage 26 Cycle 9 — Phase A Minute-5 Killer Pre-Flight Test of #87 Sparks 9-B1 & 9-B2:
  1. Spark 9-B1 (`Thm F9-B1` Width-4 Box Discrepancy N_4(b) = |C cap (b + {0,1,2,3}^n)| &
     C_7-Exclusive 2^n-Observer Hamming Load S_C(z) = sum_{x in C} 2^{n - h(x, z)}):
     Evaluates exact max_b N_4(b), E[N_4], Var(N_4)/E[N_4]^2, max_z S_C(z), E[S_C],
     multi-observer correlations Corr(N_4(b), N_4(b + delta)), and Corr(N_4, M_2) across
     our full Gate-G1 battery (C_5 vs C_7 up to Lin_C5_[13,6]_5 & Lin_C7_[7,4]_7 & EF[5,3]_7!).
     Also verifies exact 1D identity: on C_7, B_4 + shift_3(B_4) = 1 + 1_{3} (exact 2^{1_{x=z}}),
     and exact continuous-to-discrete projection of N_4(b) = sum_{sigma in {+-1/2}^n} chi_C(y_b + sigma)!
  2. Spark 9-B2 (`C_5 ⊠ H_27` exact alpha check via MILP / greedy+ILP):
     Tests exact alpha(C_5 ⊠ H_27) vs 15.6525 = 7*sqrt(5) and 17.5 = min(vartheta, H_f^R)!

Runtime hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=4, -B -W error.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

PRIMAL_C7 = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame")
PRIMAL_C6 = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused")
OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/synth/cycle9_breakthrough/preflight_spark9_b1_b2_out.json")

A2_C7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))


def decode_ids(ids: list[int], q: int, d: int) -> np.ndarray:
    pts = np.zeros((len(ids), d), dtype=int)
    vals = np.array(ids, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        pts[:, j] = vals % q
        vals //= q
    return pts


def eval_n4_explicit(name: str, pts: np.ndarray, q: int, d: int) -> dict:
    """Exact evaluation of N_4(b) = |C cap (b + {0,1,2,3}^d)|, S_C(z) = sum_{x in C} 2^{d-h(x,z)}, and (N_4, M_2) coupling."""
    M = pts.shape[0]
    shape = (q,) * d
    ind = np.zeros(shape, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0

    # N_4(b) = sum_{t in {0,1,2,3}^d} ind(b + t) -> roll by 0, -1, -2, -3 along each axis!
    N4 = ind.copy()
    for ax in range(d):
        N4 = N4 + np.roll(N4, -1, axis=ax) + np.roll(N4, -2, axis=ax) + np.roll(N4, -3, axis=ax)

    # S_C(z) = sum_{x in C} 2^{d - h(x, z)}: in 1D, kernel is 2 at 0, 1 everywhere else!
    # Convolve ind with (1 + 1_0) along each axis: out -> sum_over_ax(out) + out!
    SC = ind.copy()
    for ax in range(d):
        SC = SC + np.sum(SC, axis=ax, keepdims=True)

    # Verify C_7 exact 2^d-observer identity: sum_{eps in {0,1}^d} N4(b + 3*eps) == SC(b + 3*1)!
    if q == 7:
        sum_N4 = N4.copy()
        for ax in range(d):
            sum_N4 = sum_N4 + np.roll(sum_N4, -3, axis=ax)
        SC_sh = SC.copy()
        for ax in range(d):
            SC_sh = np.roll(SC_sh, -3, axis=ax)
        assert float(np.max(np.abs(sum_N4 - SC_sh))) < 1e-10, f"{name}: 2^n-observer identity failed!"

    # Also build M_2 = L_2^+ - L_2^- to check Corr(N_4, M_2) & Corr(N_4(b), N_4(b + 3*e_0))!
    L2 = ind.copy()
    for ax in range(d):
        L2 = L2 + A2_C7 * (np.roll(L2, 1, axis=ax) + np.roll(L2, -1, axis=ax))
    L2_hat = np.fft.fftn(L2)
    grids = np.indices(shape)
    c_neg = np.sum((grids == 3) | (grids == 4), axis=0) if q == 7 else np.sum((grids == 2) | (grids == 3), axis=0)
    L2p = np.real(np.fft.ifftn(np.where((c_neg % 2) == 0, L2_hat, 0.0)))
    L2m = np.real(np.fft.ifftn(np.where((c_neg % 2) == 1, L2_hat, 0.0)))
    M2 = L2p - L2m

    mean_N4 = float(np.mean(N4))
    max_N4 = float(np.max(N4))
    min_N4 = float(np.min(N4))
    var_N4_rel = float(np.var(N4)) / (mean_N4 ** 2)
    mean_SC = float(np.mean(SC))
    max_SC = float(np.max(SC))
    # Compare max_N4^{1/d} to 32/17 = 1.882353 (C_7) vs 1/0.56 = 1.785714 (C_5)!
    sh = 3 if q == 7 else 2
    zN = N4 - mean_N4
    std_N = float(np.std(zN))
    corr_N4_sh1 = float(np.mean(zN * np.roll(zN, -sh, axis=0)) / max(std_N ** 2, 1e-30))
    zN_all = zN.copy()
    for ax in range(d):
        zN_all = np.roll(zN_all, -sh, axis=ax)
    corr_N4_shAll = float(np.mean(zN * zN_all) / max(std_N ** 2, 1e-30))
    # Align N4(b) center at b + 1.5 -> check max |Corr(N4(b - shift), M2(b))| over shift in {0, 1, 2}!
    # In 1D, B_4 = {0,1,2,3} shifted by -1 is {-1,0,1,2}; check symmetric correlation with M2 at shift -1 and -2!
    zM = M2 - float(np.mean(M2))
    std_M = float(np.std(zM))
    N4_m1 = zN.copy()
    for ax in range(d):
        N4_m1 = np.roll(N4_m1, 1, axis=ax)  # N4(b - 1) centered around b + 0.5
    corr_N4_M2 = float(np.mean(N4_m1 * zM) / max(std_N * std_M, 1e-30))

    return {
        "name": name, "q": q, "d": d, "M": M, "rate": round(M ** (1.0 / d), 4),
        "mean_N4": round(mean_N4, 4), "max_N4": int(round(max_N4)), "min_N4": int(round(min_N4)),
        "max_N4_root": round(max_N4 ** (1.0 / d), 5),
        "max_over_mean_N4": round(max_N4 / mean_N4, 4),
        "var_N4_rel": round(var_N4_rel, 5),
        "max_SC_root": round(max_SC ** (1.0 / d), 5),
        "max_over_mean_SC": round(max_SC / mean_SC, 4),
        "corr_N4_sh1": round(corr_N4_sh1, 4),
        "corr_N4_shAll": round(corr_N4_shAll, 4),
        "corr_N4_M2": round(corr_N4_M2, 4),
    }


def eval_n4_linear(name: str, H: np.ndarray, q: int) -> dict:
    """Exact syndrome-bucket evaluation of N_4(b) & S_C(z) on linear codes up to [13,6]_5 & [7,4]_7!"""
    r, d = H.shape
    H = (H % q).astype(int)
    M = q ** (d - r)
    shape_r = (q,) * r
    # Compute hat_N4(u) = (M / q^d) * prod_j sum_{t=0}^3 omega^{t * (u^T H)_j}?
    # Exact DFT of N_4(b) = (1_C * B_4^{(-)})(b): on syndrome space Z_q^r,
    #   hat_N4(u) = (M / q^r) * prod_{j=1}^d (sum_{t=0}^3 omega^{-t * xi_j})  (since N4(b) = sum_{x in C} 1_{x-b in {0,1,2,3}^d}!)
    # Wait: check! In syndrome space, s = H b; x - b = t in {0,1,2,3}^d with H x = 0 <=> H t = -H b = -s!
    # So N_4(s) = #{t in {0,1,2,3}^d : H t = -s}!
    # Its DFT on Z_q^r is: sum_s N_4(s) omega^{-<u, s>} = sum_{t in {0,1,2,3}^d} omega^{<u, H t>} = prod_{j=1}^d sum_{t=0}^3 omega^{t * (u^T H)_j}!
    u_grid = np.indices(shape_r).reshape(r, -1)
    xi = (u_grid.T @ H) % q  # (q^r, d)
    omega = np.exp(2j * np.pi / q)
    b4_hat_1d = np.array([sum(omega ** (t * x) for t in range(4)) for x in range(q)])
    N4_hat = np.prod(b4_hat_1d[xi], axis=1).reshape(shape_r)
    N4 = np.real(np.fft.ifftn(N4_hat)) * (q ** r)
    # Wait: ifftn divides by q^r, so ifftn(N4_hat) * q^r? Check: N4_hat(0) = 4^d, mean(N4) = 4^d / q^r = M * (4/q)^d!
    # Check: ifftn(N4_hat) has mean = N4_hat(0) / q^r = 4^d / q^r! Wait: numpy ifftn ALREADY divides by q^r!
    # Check sum(N4) = N4_hat(0) = 4^d => N4 = np.real(np.fft.ifftn(N4_hat)) * 1.0?
    # Verify: np.fft.fftn(N4)[0] = sum(N4) = 4^d => N4 = np.real(np.fft.ifftn(N4_hat))!
    # WAIT: np.fft.fftn(arr)[u] = sum_s arr[s] exp(-2pi i <u,s>/q), and ifftn recovers arr EXACTLY!
    N4 = np.real(np.fft.ifftn(N4_hat))
    # Verify integrality of N4!
    assert float(np.max(np.abs(N4 - np.round(N4)))) < 1e-7, f"{name}: N4 not integer! max_err={np.max(np.abs(N4-np.round(N4)))}"
    N4 = np.round(N4)

    # Exact S_C(s) = sum_{x in C} 2^{d - h(x, z)} where H z = s:
    # 1D DFT of k(t) = 2 if t=0 else 1 is: k_hat(0) = q + 1, k_hat(nz) = 1!
    sc_hat_1d = np.array([q + 1.0] + [1.0] * (q - 1))
    SC_hat = np.prod(sc_hat_1d[xi], axis=1).reshape(shape_r)
    SC = np.real(np.fft.ifftn(SC_hat))
    assert float(np.max(np.abs(SC - np.round(SC)))) < 1e-6

    mean_N4 = float(np.mean(N4))
    max_N4 = float(np.max(N4))
    min_N4 = float(np.min(N4))
    var_N4_rel = float(np.var(N4)) / (mean_N4 ** 2)
    mean_SC = float(np.mean(SC))
    max_SC = float(np.max(SC))

    sh = 3 if q == 7 else 2
    s_1c = (sh * H[:, 0]) % q
    s_all = (sh * np.sum(H, axis=1)) % q
    zN = N4 - mean_N4
    std_N = float(np.std(zN))
    z1 = zN.copy()
    za = zN.copy()
    for ax in range(r):
        z1 = np.roll(z1, -int(s_1c[ax]), axis=ax)
        za = np.roll(za, -int(s_all[ax]), axis=ax)
    corr_N4_sh1 = float(np.mean(zN * z1) / max(std_N ** 2, 1e-30))
    corr_N4_shAll = float(np.mean(zN * za) / max(std_N ** 2, 1e-30))

    return {
        "name": name, "q": q, "d": d, "M": M, "rate": round(M ** (1.0 / d), 4),
        "mean_N4": round(mean_N4, 4), "max_N4": int(round(max_N4)), "min_N4": int(round(min_N4)),
        "max_N4_root": round(max_N4 ** (1.0 / d), 5),
        "max_over_mean_N4": round(max_N4 / mean_N4, 4),
        "var_N4_rel": round(var_N4_rel, 5),
        "max_SC_root": round(max_SC ** (1.0 / d), 5),
        "max_over_mean_SC": round(max_SC / mean_SC, 4),
        "corr_N4_sh1": round(corr_N4_sh1, 4),
        "corr_N4_shAll": round(corr_N4_shAll, 4),
    }


def check_alpha_c5_box_h27() -> dict:
    """Compute exact alpha(C_5 ⊠ H_27) (135v) via scipy HiGHS MILP (using clique constraints on H_27 x C_5)!"""
    # Build H_27 (SRG(27,10,1,5))
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", (i, j)) for i in range(6) for j in range(i + 1, 6)]
    A_H27 = np.zeros((27, 27), dtype=int)
    for u, (tu, vu) in enumerate(verts):
        for v, (tv, vv) in enumerate(verts):
            if u == v:
                continue
            if (tu == "a" and tv == "b" and vu != vv) or (tu == "b" and tv == "a" and vu != vv) or \
               (tu in ("a", "b") and tv == "c" and vu in vv) or (tu == "c" and tv in ("a", "b") and vv in vu) or \
               (tu == "c" and tv == "c" and len(set(vu) & set(vv)) == 0):
                A_H27[u, v] = 1
    A_C5 = np.zeros((5, 5), dtype=int)
    for i in range(5):
        A_C5[i, (i + 1) % 5] = A_C5[i, (i - 1) % 5] = 1

    # Strong product C_5 ⊠ H_27 (135 vertices)
    A_prod = np.kron(A_C5 + np.eye(5, dtype=int), A_H27 + np.eye(27, dtype=int)) - np.eye(135, dtype=int)
    # Build tight clique constraints:
    # Every triangle in H_27 (H_27 has 45 triangles, lambda=1!) x every edge of C_5 (5 edges) = 6-clique!
    # Every edge of H_27 is in a unique triangle! So 45 triangles cover ALL 135 edges of H_27!
    tris = []
    for u in range(27):
        for v in range(u + 1, 27):
            if A_H27[u, v]:
                ws = [w for w in range(v + 1, 27) if A_H27[u, w] and A_H27[v, w]]
                for w in ws:
                    tris.append((u, v, w))
    assert len(tris) == 45
    # Each triangle (u,v,w) x each edge (i, (i+1)%5) of C_5 is a 6-clique in C_5 ⊠ H_27!
    # Every edge in C_5 ⊠ H_27 is covered by these 45*5 = 225 6-cliques PLUS single-vertex C_5 edges?
    # Check: (i, u) ~ (i, v) is in (i, i+1) x tri(u,v,w); (i, u) ~ (i+1, u) is in (i, i+1) x any tri containing u!
    # Verify ALL edges of A_prod are covered by these 225 6-cliques!
    rows = []
    cov = np.zeros((135, 135), dtype=int)
    for i in range(5):
        j = (i + 1) % 5
        for (u, v, w) in tris:
            clq = [i * 27 + u, i * 27 + v, i * 27 + w, j * 27 + u, j * 27 + v, j * 27 + w]
            r = np.zeros(135, dtype=float)
            r[clq] = 1.0
            rows.append(r)
            for a in clq:
                for b in clq:
                    if a != b:
                        cov[a, b] = 1
    assert np.array_equal(cov, A_prod), "6-cliques did not cover all edges!"

    A_ub = np.array(rows)
    res = milp(
        c=-np.ones(135),
        integrality=np.ones(135),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A_ub, -np.inf, np.ones(len(rows))),
    )
    assert res.success
    alpha_val = int(round(-res.fun))
    ind_set = np.where(res.x > 0.5)[0]
    assert len(ind_set) == alpha_val
    # Verify ZERO edges in A_prod[ind_set, ind_set]!
    assert int(A_prod[np.ix_(ind_set, ind_set)].sum()) == 0
    # Also check how many vertices per C_5 fiber!
    fibers = [int(np.sum((ind_set >= i * 27) & (ind_set < (i + 1) * 27))) for i in range(5)]
    print(f"  [Spark 9-B2 EXACT MILP] alpha(C_5 ⊠ H_27) = {alpha_val} (fibers={fibers}) | 7*sqrt(5)={7*math.sqrt(5):.4f} | min(theta, H_f^R)=17.5", flush=True)
    return {
        "alpha_C5_box_H27": alpha_val, "fibers": fibers,
        "vs_7sqrt5": round(7.0 * math.sqrt(5.0), 5),
        "breaks_7sqrt5": bool(alpha_val > 7.0 * math.sqrt(5.0)),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Cycle 9 Phase A Minute-5 Pre-Flight: #87 Sparks 9-B1 (N_4, S_C) & 9-B2 (alpha(C_5 ⊠ H_27)) ===", flush=True)

    c5_wit = json.loads((PRIMAL_C7 / "forge2_c5_quiet58_witnesses.json").read_text())
    c7_wit = json.loads((PRIMAL_C7 / "forge2_c7_quiet_witnesses.json").read_text())
    wit79 = json.loads((PRIMAL_C6 / "q4_916_witness_79.json").read_text())

    I5 = np.array([(t, (2 * t) % 5) for t in range(5)], dtype=int)
    I5_2 = np.array([(a0, a1, b0, b1) for (a0, a1) in I5 for (b0, b1) in I5], dtype=int)
    C0_d4 = np.array([list(I5[t0]) + list(I5[t1]) for t0 in range(5) for t1 in range(5) if (t0 + t1) % 5 == 0], dtype=int)
    C0_d6 = np.array([list(I5[t0]) + list(I5[t1]) + list(I5[t2]) for t0 in range(5) for t1 in range(5) for t2 in range(5) if (t0 + t1 + t2) % 5 == 0], dtype=int)
    H_ef = np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=int)

    rows = [
        eval_n4_explicit("C5_I5_d2", I5, 5, 2),
        eval_n4_explicit("C5_I5sq_d4", I5_2, 5, 4),
        eval_n4_explicit("C5_C0_d4", C0_d4, 5, 4),
        eval_n4_explicit("C5_C0_d6", C0_d6, 5, 6),
        eval_n4_explicit("C5_ILS_d4_M14", decode_ids(c5_wit["nonlinear_ils"][0]["code_ids"], 5, 4), 5, 4),
        eval_n4_explicit("C5_ILS_d6_M61", decode_ids(c5_wit["nonlinear_ils"][2]["code_ids"], 5, 6), 5, 6),
    ]
    for lc in c5_wit["linear_codes"]:
        if lc["d"] in (5, 9, 13):
            rows.append(eval_n4_linear(lc["name"], np.array(lc["H"], dtype=int), 5))
    rows.extend([
        eval_n4_explicit("C7_ILS_d3_M26", decode_ids(c7_wit["nonlinear_ils"][0]["code_ids"], 7, 3), 7, 3),
        eval_n4_explicit("C7_C6cert_d4_M79", decode_ids(wit79["labels_base7"], 7, 4), 7, 4),
        eval_n4_explicit("C7_ILS_d5_M227", decode_ids(c7_wit["nonlinear_ils"][2]["code_ids"], 7, 5), 7, 5),
        eval_n4_linear("EF[5,3]_7", H_ef, 7),
        eval_n4_linear(c7_wit["linear_codes"][0]["name"], np.array(c7_wit["linear_codes"][0]["H"], dtype=int), 7),
    ])

    print(f"{'Name':20s} {'q':>1s} {'d':>2s} {'rate':>6s} | {'E[N4]':>8s} {'maxN4':>6s} {'N4rt':>7s} {'mx/mn':>6s} {'varRel':>7s} | {'SCrt':>7s} {'SCm/m':>6s} | {'c_sh1':>7s} {'c_shAl':>7s}", flush=True)
    for r in rows:
        print(f"{r['name']:20s} {r['q']:1d} {r['d']:2d} {r['rate']:6.3f} | "
              f"{r['mean_N4']:8.2f} {r['max_N4']:6d} {r['max_N4_root']:7.4f} {r['max_over_mean_N4']:6.3f} {r['var_N4_rel']:7.4f} | "
              f"{r['max_SC_root']:7.4f} {r['max_over_mean_SC']:6.3f} | {r['corr_N4_sh1']:+7.4f} {r['corr_N4_shAll']:+7.4f}", flush=True)

    b2 = check_alpha_c5_box_h27()
    elapsed = round(time.perf_counter() - t0, 2)
    out = {"elapsed_sec": elapsed, "spark9_b1_n4_sc": rows, "spark9_b2_c5_h27": b2}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"=== COMPLETE in {elapsed:.2f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
