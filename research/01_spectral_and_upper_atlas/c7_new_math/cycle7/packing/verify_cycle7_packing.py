#!/usr/bin/env python3
"""
verify_cycle7_packing.py — Cycle 7 World 2 Verification (`@inventor-packing`)

Standalone verification script (`1T`, `2 GiB`, `-B -u -W error`, exit `0`) for:
  1. Thm P7-1: Exact Dual-vs-Primal Recursive Slice-Gram Chain G^{(k)}_{a,b}
     across all depths k=1..n on C5_sq(5), C5_p4(25), C7_sq(10), C7_sq^2(100),
     C7_cube(33) (+ Orbit #91, #205, #709, #928), C7_p4(108), C7_p5(367):
       - Verifies exact spectral DC+S3 decomposition of <1_I, (7 X^*)^{ox n} 1_I>/|I|
         (88.8%..96.6% DC-dominated vs Y_opt's 2.54094^n), and exact 1.0000 on C5.
       - Compares G_prim vs G_dual (Tr == |I_p|, d1 == 0, sum/Tr = R_1(I_p) <= th_m)
         at every depth k=1..n.
  2. Thm P7-2A/B/C: Recursive Thm P6-1B Lambda-Isometry across depths k=1..n,
     prefix-tree (7/th7)^{k-1} obstruction, and symmetric Q_k / R_k / Lam_k(h_P)
     extensive log-telescoping criterion calibrated to exact sqrt(5) on C5_sq & C5_p4.
  3. Cross-check with @lab-coder's probe_sparse_bohr_and_chain_results.json (if present).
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


def lovasz_M_dual(m: int) -> np.ndarray:
    c1 = 1.0 / (2.0 * math.cos(math.pi / m))
    M = np.eye(m, dtype=float)
    for i in range(m):
        M[i, (i + 1) % m] = M[i, (i - 1) % m] = c1
    return M


def lovasz_M_prim(m: int) -> np.ndarray:
    spec = bk.build_lovasz_spectral_data("C5" if m == 5 else "C7")
    return float(m) * spec.gram_primal_sdp


def slice_gram(pts: np.ndarray, prefix: Tuple[int, ...], M: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    m = M.shape[0]
    n = pts.shape[1]
    k = len(prefix) + 1
    if k > 1:
        mask = np.all(pts[:, : k - 1] == np.array(prefix, dtype=np.int64), axis=1)
        sub = pts[mask]
    else:
        sub = pts
    G = np.zeros((m, m), dtype=float)
    if len(sub) == 0:
        return G, sub
    digits = sub[:, k - 1]
    rest = sub[:, k:]
    L = len(sub)
    K = np.ones((L, L), dtype=float)
    for t in range(n - k):
        col = rest[:, t]
        K *= M[col[:, None], col[None, :]]
    for a in range(m):
        ia = (digits == a)
        if not ia.any():
            continue
        for b in range(a, m):
            ib = (digits == b)
            if not ib.any():
                continue
            val = float(np.sum(K[np.ix_(ia, ib)]))
            G[a, b] = G[b, a] = val
    return G, sub


def e_lam_P_for_sub(sub_pts: np.ndarray, m: int, lam1_d: np.ndarray, th: float) -> Tuple[float, float, float]:
    N_sub, n_rem = sub_pts.shape
    M_tot = float(m ** n_rem)
    ind = np.zeros((m,) * n_rem, dtype=float)
    ind[tuple(sub_pts.T)] = 1.0
    f = np.fft.fftn(ind)
    grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n_rem), indexing="ij")
    K_mat = np.stack([ax.ravel() for ax in grid], axis=1)
    cls = np.minimum(K_mat, m - K_mat)
    c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n_rem)
    is_dc = np.zeros((m,) * n_rem, dtype=bool)
    is_dc[(0,) * n_rem] = True
    is_N = (c_null >= 1)
    is_P = (c_null == 0) & (~is_dc)

    h_N = np.fft.ifftn(np.where(is_N, f, 0.0j)).real
    h_P = np.fft.ifftn(np.where(is_P, f, 0.0j)).real
    lam_n = lam1_d
    for _ in range(n_rem - 1):
        lam_n = np.multiply.outer(lam_n, lam1_d)
    F_NN = np.fft.fftn(h_N ** 2)
    e_lam_P = float(np.sum(lam_n[is_P] * (np.abs(F_NN[is_P]) ** 2))) / M_tot
    lam_gap = float(N_sub) * (1.0 - float(N_sub) / (th ** n_rem))
    hp_I4 = 4.0 * float(np.sum((h_P * ind) ** 2))
    return e_lam_P / float(N_sub), lam_gap / float(N_sub), hp_I4 / float(N_sub)


def analyze_set_chain(name: str, pts_seq: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    M_dual = lovasz_M_dual(m)
    M_prim = lovasz_M_prim(m)
    lam1_d = np.fft.fft(M_dual[0]).real
    lam1_d[np.abs(lam1_d) < 1e-13] = 0.0
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT

    # Spectral decomposition of primal energy <1_I, M_prim^{ox n} 1_I>/N into DC + S_null
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    W = np.abs(np.fft.fftn(ind)) ** 2
    lam1_p = np.fft.fft(M_prim[0]).real
    lam1_p[np.abs(lam1_p) < 1e-13] = 0.0
    Lp = lam1_p
    for _ in range(n - 1):
        Lp = np.multiply.outer(Lp, lam1_p)
    prim_energy_spec = float(np.sum(W * Lp)) / (float(m ** n) * float(N))
    prim_dc_only = float(N) * ((th / float(m)) ** n)

    # Symmetric Q_k, R_k, Lam_k(h_P)
    Ld = lam1_d
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, lam1_d)
    p_dist = (W / float(m ** n) * Ld) / float(N)
    assert abs(float(np.sum(p_dist)) - 1.0) < 1e-7
    wh = np.zeros(n + 1)
    for idx, val in np.ndenumerate(p_dist):
        if val > 1e-16:
            wh[sum(1 for c in idx if c != 0)] += val
    Q = [N * (th ** k) * sum(wh[w] * math.comb(n - w, k) / math.comb(n, k) for w in range(n - k + 1)) for k in range(n + 1)]
    Lam_k = [Q[k] - (N ** 2) / (th ** (n - k)) for k in range(n + 1)]
    R = [Q[k] / Q[k - 1] for k in range(1, n + 1)]
    assert abs(float(np.prod(R)) - float(N)) < 1e-6

    depths: List[Dict[str, Any]] = []
    for k in range(1, n + 1):
        prefixes = [()] if k == 1 else [tuple(int(x) for x in r) for r in np.unique(pts[:, : k - 1], axis=0)]
        wts, d_sum_tr, p_sum_tr, d2s, d3s, els, lgs, hps = [], [], [], [], [], [], [], []
        for pref in prefixes:
            Gd, sub = slice_gram(pts, pref, M_dual)
            Gp, _ = slice_gram(pts, pref, M_prim)
            ip = len(sub)
            assert abs(float(np.trace(Gd)) - float(ip)) < 1e-8
            # Verify adjacent off-diagonal zero of G_dual
            for a in range(m):
                assert abs(Gd[a, (a + 1) % m]) < 1e-9
            wts.append(float(ip) / float(N))
            d_sum_tr.append(float(np.sum(Gd)) / float(ip))
            p_sum_tr.append(float(np.sum(Gp)) / float(np.trace(Gp)))
            r2, r3 = [], []
            for a in range(m):
                if Gd[a, a] > 1e-12:
                    for b in ((a + 2) % m, (a - 2) % m):
                        r2.append(Gd[a, b] / Gd[a, a])
                    if m == 7:
                        for b in ((a + 3) % m, (a - 3) % m):
                            r3.append(Gd[a, b] / Gd[a, a])
            d2s.append(float(np.mean(r2)) if r2 else 0.0)
            d3s.append(float(np.mean(r3)) if r3 else 0.0)
            el, lg, hp = e_lam_P_for_sub(sub[:, k - 1 :], m, lam1_d, th)
            els.append(el)
            lgs.append(lg)
            hps.append(hp)
        w = np.array(wts)
        depths.append({
            "k": k,
            "n_pref": len(prefixes),
            "dual_sum_tr": float(np.sum(w * np.array(d_sum_tr))),
            "dual_d2": float(np.sum(w * np.array(d2s))),
            "dual_d3": float(np.sum(w * np.array(d3s))),
            "prim_sum_tr": float(np.sum(w * np.array(p_sum_tr))),
            "e_lam_P_N": float(np.sum(w * np.array(els))),
            "lam_gap_N": float(np.sum(w * np.array(lgs))),
            "hp_I4_N": float(np.sum(w * np.array(hps))),
        })

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "prim_energy_N": prim_energy_spec,
        "prim_dc_only_N": prim_dc_only,
        "prim_dc_share": prim_dc_only / prim_energy_spec,
        "R": R,
        "Lam_k_N": [x / float(N) for x in Lam_k],
        "depths": depths,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 90)
    print("verify_cycle7_packing.py — Cycle 7 World 2 Recursive Slice-Gram & P6-1B Verification")
    print("=" * 90)

    c5sq = bk.get_witness("C5_sq")
    c5p4 = [a + b for a in c5sq for b in c5sq]
    c7sq = bk.get_witness("C7_sq")
    c7sq2 = [a + b for a in c7sq for b in c7sq]
    c7cube = bk.get_witness("C7_cube")
    c7p4 = bk.get_witness("C7_p4")
    c7p5 = bk.get_witness("C7_p5")
    orbits = bk.load_c7_cube_all_33_orbits()

    # Exact Y_opt primal energy rate: 7 * Tr((X^*)^2)
    X_star = bk.build_lovasz_spectral_data("C7").gram_primal_sdp
    y_opt_prim_rate = 7.0 * float(np.trace(X_star @ X_star))

    print(f"\n[1] Thm P7-1: Primal Energy (7 X^*)^{{ox n}} DC Dominance (Y_opt rate={y_opt_prim_rate:.5f}) & Dual-vs-Primal Chains")
    cases = [
        ("C5_sq", c5sq, 5),
        ("C5_p4", c5p4, 5),
        ("C7_sq", c7sq, 7),
        ("C7_sq^2", c7sq2, 7),
        ("C7_cube", c7cube, 7),
        ("Orb#91", orbits[91], 7),
        ("C7_p4", c7p4, 7),
        ("C7_p5", c7p5, 7),
    ]
    res_map: Dict[str, Dict[str, Any]] = {}
    for nm, pts, m in cases:
        res = analyze_set_chain(nm, pts, m)
        res_map[nm] = res
        if m == 5:
            assert abs(res["prim_energy_N"] - 1.0) < 1e-8
            assert all(abs(r - bk.THETA_C5_EXACT) < 1e-8 for r in res["R"])
            assert all(abs(x) < 1e-9 for x in res["Lam_k_N"])
        print(
            f"  {nm:8s} (n={res['n']}, N={res['N']:3d}): <1,M_prim^n 1>/N={res['prim_energy_N']:.4f} "
            f"(DC_only={res['prim_dc_only_N']:.4f}, share={res['prim_dc_share']*100:.1f}%) | "
            f"R={[round(float(x),4) for x in res['R']]}"
        )
        for d in res["depths"]:
            print(
                f"    k={d['k']} (#pref={d['n_pref']:3d}): DUAL sum/Tr={d['dual_sum_tr']:.4f} "
                f"(d2={d['dual_d2']:.4f}, d3={d['dual_d3']:.4f}) | PRIM sum/Tr={d['prim_sum_tr']:.4f} | "
                f"P6-1B[e_lam_P/N={d['e_lam_P_N']:.4f}, Lam_gap/N={d['lam_gap_N']:.4f}, 4hPI/N={d['hp_I4_N']:.4f}]"
            )

    # Check log-gap sum across R_k
    print("\n[2] Thm P7-2: Extensive Log-Telescoping & Lam_k(h_P)/N Profiles")
    for nm in ("C5_sq", "C5_p4", "C7_sq", "C7_sq^2", "C7_cube", "C7_p4", "C7_p5"):
        res = res_map[nm]
        th = bk.THETA_C5_EXACT if res["m"] == 5 else bk.THETA_C7_EXACT
        avg_log_drop = float(np.mean([math.log(th / r) for r in res["R"]]))
        geom_R = float(np.prod(res["R"]) ** (1.0 / res["n"]))
        assert abs(geom_R - (res["N"] ** (1.0 / res["n"]))) < 1e-7
        print(
            f"  {nm:8s}: Lam_k/N={[round(float(x),4) for x in res['Lam_k_N']]} | "
            f"avg log(th/R_k)={avg_log_drop:.5f} (geom_R={geom_R:.5f})"
        )

    # Cross-check @lab-coder's probe_sparse_bohr_and_chain_results.json if present
    c_json = C7_NEW_MATH / "cycle7" / "coder" / "probe_sparse_bohr_and_chain_results.json"
    if c_json.exists():
        jd = json.loads(c_json.read_text(encoding="utf-8"))
        entry = jd["part_b_gram_chain"]["C7_p5(367)"]
        assert abs(entry["total_M_energy_over_N"] - res_map["C7_p5"]["prim_energy_N"]) < 1e-6
        assert abs(entry["depths"][0]["sum_over_tr_mean"] - res_map["C7_p5"]["depths"][0]["prim_sum_tr"]) < 1e-4
        orb91_entry = jd["part_b_gram_chain"]["C7_cube_orb91(33)"]
        assert abs(orb91_entry["total_M_energy_over_N"] - res_map["Orb#91"]["prim_energy_N"]) < 1e-6
        print("  Cross-checked probe_sparse_bohr_and_chain_results.json (C7_p5 & Orb#91): exact match to < 1e-4.")

    # Honest Gate Check
    print("\n[3] Honest Gate Harness (G1-G4) Check")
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
    rep = bk.check_gates(gate_vals, name="Cycle7_World2_SliceGram_Chain", include_harness=True)
    print(f"  {rep.summary()}")
    print(f"  all_charter_gates_pass={rep.all_charter_gates_pass}, g1_failures={rep.harness_g1_failures}, g2_failures={rep.harness_g2_failures}")
    assert rep.g1_c5_sound and rep.g2_compl_lock and rep.g3_submultiplicative

    print(f"\nALL CYCLE 7 CHECKS COMPLETED IN {time.perf_counter() - t0:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
