#!/usr/bin/env python3
"""
Gen 5 Phase B — Probes G5-S1 & G5-S2 for `@theorist-spectrum`:
  - G5-S1: Exact 2-param Q_U(beta, eta) (Thm S12), 3-param cubic Q_U^{(3)}(beta, eta, zeta),
           Fused S13 (Q_U + Schrijver water-filling), vs full Radial LP across:
             * 50 truly pure-kernel d(W)>=5 (10,3) subspaces (split |Z|=0 vs |Z|>0!),
             * 15 truly pure-kernel d(W)>=5 (11,3) subspaces,
             * 20 random (11,4), 12 random (12,4), 12 random (13,5) subspaces,
             * PLUS non-VT nonlinear S4 (k=3) & S5 (k=4) (testing if Q_U beats anisotropic SuperLov 119.6692!).
  - G5-S2: Exact fractional coordinate cover tau_cov(G_U) (Thm S11(a)),
           tau_1 = min_j lambda(+-3 e_j + W; c_1) (Thm S11(b)), and exact binding weight-1
           pole gap lambda(xi^{(1)}; Q_U) - lambda_min(Q_U) across pk(9,3), pk(10,3), rand(11,4), rand(13,5)!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/oracle")
import probe_spectrum_g3_s1 as s1
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/oracle")
import probe_spectrum_g4 as sg4
import probe_phase_d_gen4 as pd4
import probe_fourier_g4 as fg4


THETA7 = lh.THETA_C7_EXACT
C1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def compute_taylor_ffts(P: np.ndarray, max_deg: int = 3) -> Tuple[List[np.ndarray], int, np.ndarray, np.ndarray]:
    """
    Compute exact FFTs ev_0, ev_1, ..., ev_{max_deg} of factorial-weight kernels:
      K_m(u) = w(w-1)...(w-m+1) * c_1^w  on E(G_U) (with K_0(0) = 1, K_m(0) = 0 for m>=1).
    Uses float32 storage for k >= 8 to stay comfortably under 2GB prlimit!
    """
    r, k = P.shape
    G = sg4.get_tern_nz(k)
    Y = (-G.astype(np.int16) @ P.T.astype(np.int16)) % 7
    Y = np.where(Y > 3, Y - 7, Y)
    mask = np.all(np.abs(Y) <= 1, axis=1)
    G_ok, Y_ok = G[mask], Y[mask]
    wts = (np.sum(G_ok != 0, axis=1) + np.sum(Y_ok != 0, axis=1)).astype(np.float64)
    coords = tuple((G_ok[:, j] % 7) for j in range(k))
    shape = (7,) * k
    deg = len(wts)
    dt = np.float32 if k >= 8 else np.float64

    evs = []
    base = C1_7 ** wts
    for m in range(max_deg + 1):
        arr = np.zeros(shape, dtype=np.float64)
        if m == 0:
            arr[(0,) * k] = 1.0
            vals = base
        else:
            ff = np.ones_like(wts)
            for j in range(m):
                ff *= (wts - j)
            vals = ff * base
        if deg > 0:
            arr[coords] = vals
        evs.append(np.fft.fftn(arr).real.ravel().astype(dt))
        del arr
    return evs, deg, G_ok, Y_ok


def solve_poly_taylor_lp(evs: List[np.ndarray], deg_poly: int, N: int, th_n: float) -> Tuple[float, np.ndarray, np.ndarray]:
    """
    Exact certified cutting-plane LP for degree-D Taylor kernel:
      ev(a) = ev_0 + sum_{m=1}^D a_m ev_m >= 0  on all N cosets, maximizing ev_0[0] + sum_{m=1}^D a_m ev_m[0]!
    Note: for D=2, (a_1, a_2) = (-beta, eta) in Theorem S12!
    Returns (ratio_ub, a_opt, ev_opt_at_a).
    """
    # Stack basis columns [ev_1, ..., ev_D]
    D = deg_poly
    c0 = float(evs[0][0])
    c_vec = np.array([float(evs[m][0]) for m in range(1, D + 1)], dtype=np.float64)

    # Seed active rows: 300 strided + all rows where ev_0 is smallest (all zero cosets + near-zero!)
    ev0 = evs[0]
    n_low = min(400, N - 1)
    low_idx = np.argpartition(ev0, n_low)[:n_low].tolist()
    active = list(set(low_idx + list(range(0, N, max(1, N // 300)))))
    active_set = set(active)

    a_cur = np.zeros(D, dtype=np.float64)
    for rnd in range(25):
        A_act = np.column_stack([-evs[m][active].astype(np.float64) for m in range(1, D + 1)])
        b_act = ev0[active].astype(np.float64)
        # Mild box bounds prevent round-0 unboundedness
        res = linprog(-c_vec, A_ub=A_act, b_ub=b_act, bounds=(-5.0, 5.0), method="highs")
        if not res.success:
            a_cur = np.zeros(D)
            break
        a_cur = res.x
        # Full audit over all N cosets
        vals = ev0.astype(np.float64)
        for m in range(1, D + 1):
            vals += a_cur[m - 1] * evs[m]
        min_v = float(np.min(vals))
        if min_v >= -1e-7:
            break
        worst = np.argpartition(vals, min(150, N - 1))[:150]
        added = 0
        for idx in worst:
            ii = int(idx)
            if vals[ii] < -1e-7 and ii not in active_set:
                active_set.add(ii); active.append(ii); added += 1
        if added == 0:
            break

    vals = ev0.astype(np.float64)
    for m in range(1, D + 1):
        vals += a_cur[m - 1] * evs[m]
    min_v = float(np.min(vals))
    # Certified PSD scaling: if min_v < 0, mix with ev0 (which is >= 0) or shift!
    # Since ev0 >= 0 everywhere (c_1 is PSD!), wait: if min_v < 0, check (vals + (-min_v))? No,
    # M_cert = (1 - lam) M(a) + lam * I? Wait: adding (-min_v) to diagonal scales diagonal by (1 - min_v)!
    # So dividing M(a) + (-min_v) I by (1 - min_v) keeps diag=1, zero on non-edges, and PSD everywhere!
    # Its lambda_0 becomes (vals[0] - min_v) / (1 - min_v)!
    if min_v < 0.0:
        l0_cert = (float(vals[0]) - min_v) / (1.0 - min_v)
    else:
        l0_cert = float(vals[0])
    ub = float(N) / l0_cert
    return ub / th_n, a_cur, vals


def pole_indices_flat(P: np.ndarray) -> List[int]:
    """Return flat indices (in 0..7^k - 1) of all 2n weight-1 poles +-3 e_j mod W."""
    r, k = P.shape
    pow7 = np.array([7 ** (k - 1 - j) for j in range(k)], dtype=np.int64)
    idxs = []
    for i in range(r):
        for sgn in (3, 4):
            v = (-sgn * P[i]) % 7
            idxs.append(int(v @ pow7))
    for j in range(k):
        for sgn in (3, 4):
            v = np.zeros(k, dtype=np.int64); v[j] = sgn
            idxs.append(int(v @ pow7))
    return sorted(set(idxs))


def compute_tau_cov(G_ok: np.ndarray, Y_ok: np.ndarray, n: int) -> float:
    """Exact fractional coordinate cover number tau_cov(G_U) (Theorem S11(a)):
       min sum y_g  s.t.  y_g >= 0,  sum_{g: j in supp(g)} y_g >= 1 for all j in [n].
    """
    if len(G_ok) == 0:
        return float("inf")
    # Support indicator matrix S_mat (n x m_edges): rows 0..r-1 are Y_ok!=0, rows r..n-1 are G_ok!=0
    full_supp = np.hstack([Y_ok != 0, G_ok != 0]).astype(np.float64)  # (m_edges, n)
    # Deduplicate identical support patterns for tiny LP!
    uniq_supp = np.unique(full_supp, axis=0)  # (u, n)
    if np.any(np.sum(uniq_supp, axis=0) == 0):
        return float("inf")
    res = linprog(np.ones(len(uniq_supp)), A_ub=-uniq_supp.T, b_ub=-np.ones(n), bounds=(0.0, None), method="highs")
    assert res.success
    return float(res.fun)


def eval_subspace_s1_s2(P: np.ndarray, do_radial: bool = False, assert_pk: bool = False) -> Dict[str, Any]:
    r, k = P.shape
    n = r + k
    N = 7 ** k
    th_n = THETA7 ** n

    evs, deg, G_ok, Y_ok = compute_taylor_ffts(P, max_deg=3)
    ev0 = evs[0].astype(np.float64)
    l0_c1 = float(ev0[0])
    if assert_pk:
        tol_pk = 1e-5 if k >= 8 else 1e-8
        assert abs(l0_c1 - float(N) / th_n) < tol_pk, f"Not pure kernel: l0={l0_c1} vs {N/th_n}"
    nz = int(np.sum(ev0[1:] < 1e-8))

    # 1. Pure Q_U(beta, eta) (deg 2) and cubic Q_U^{(3)} (deg 3)
    q2_rat, a2, ev_q2 = solve_poly_taylor_lp(evs, 2, N, th_n)
    q3_rat, a3, ev_q3 = solve_poly_taylor_lp(evs, 3, N, th_n)

    # 2. Fused S13: exact Schrijver water-filling on Q_U(s * a2) for s in {1.0, 1.3, 1.7, 2.2} + baseline c_1!
    wf_c1_rat, _, _ = pd4.exact_schrijver_waterfill(l0_c1, ev0[1:], N, th_n)
    s13_best = min(q2_rat, wf_c1_rat)
    # Also test along open lifting direction (-d0_mid * eta, eta) when a2 == 0 (e.g. |Z| > 0 where Q_U didn't lift!)
    dirs_to_try = [(a2[0], a2[1])]
    if abs(a2[0]) < 1e-6 and abs(a2[1]) < 1e-6:
        # Try explicit Theorem S12 open window beta/eta = 0.40 * (n - 1) at small eta!
        for eta_v in [0.002, 0.008, 0.02]:
            dirs_to_try.append((-0.40 * (n - 1) * eta_v, eta_v))
    else:
        for sc in [1.25, 1.6, 2.2]:
            dirs_to_try.append((sc * a2[0], sc * a2[1]))

    for (b_c, e_c) in dirs_to_try:
        ev_try = ev0 + b_c * evs[1].astype(np.float64) + e_c * evs[2].astype(np.float64)
        rat_wf, _, _ = pd4.exact_schrijver_waterfill(float(ev_try[0]), ev_try[1:], N, th_n)
        if rat_wf < s13_best:
            s13_best = rat_wf

    # 3. G5-S2 metrics: tau_cov, tau_1, weight-1 pole gap on Q_U
    tau_cov = compute_tau_cov(G_ok, Y_ok, n)
    p_idxs = pole_indices_flat(P)
    tau_1 = float(np.min(ev0[p_idxs]))
    q2_pole_min = float(np.min(ev_q2[p_idxs]))
    q2_global_min = float(np.min(ev_q2[1:]))
    q2_pole_gap = q2_pole_min - q2_global_min

    rad_rat = None
    if do_radial:
        rad_rat = fg4.solve_radial_lp_cutting_plane(P)["radial_ratio"]

    return {
        "deg": deg, "n_zero": nz,
        "q2_rat": q2_rat, "q3_rat": q3_rat, "s13_rat": s13_best, "wf_c1_rat": wf_c1_rat,
        "radial_rat": rad_rat,
        "tau_cov": tau_cov, "tau_1": tau_1,
        "q2_pole_min": q2_pole_min, "q2_pole_gap": q2_pole_gap,
        "q2_beta": float(-a2[0]), "q2_eta": float(a2[1]),
    }


def run_nonvt_qu() -> List[Dict[str, Any]]:
    print("\n=== Probe G5-S1 (Non-VT Nonlinear): Q_U(beta, eta) & Q_U^(3) on S4 (k=3) & S5 (k=4) ===")
    wits = lh.load_witnesses(verify=False)
    out = []
    for name, k in [("S4", 3), ("S5", 4)]:
        t0 = time.perf_counter()
        U = np.unique(wits[name][:, :k], axis=0)
        nU = len(U)
        diff = np.minimum(np.abs(U[:, None, :] - U[None, :, :]), 7 - np.abs(U[:, None, :] - U[None, :, :]))
        is_close = np.all(diff <= 1, axis=2)
        w = np.sum(diff == 1, axis=2).astype(np.float64)
        base = np.where(is_close, C1_7 ** w, 0.0)
        M0 = base
        M1 = np.where(is_close, w * base, 0.0)
        M2 = np.where(is_close, w * (w - 1.0) * base, 0.0)
        M3 = np.where(is_close, w * (w - 1.0) * (w - 2.0) * base, 0.0)
        ones = np.ones(nU)

        def eval_M(M):
            ev, vec = np.linalg.eigh(M)
            if ev[0] <= 1e-9:
                return float(ev[0]), float("inf")
            return float(ev[0]), float(np.sum(((vec.T @ ones) ** 2) / ev))

        _, ub_c1 = eval_M(M0)
        # 2D coordinate search for (beta, eta) in Q_U = M0 - beta*M1 + eta*M2
        best_q2, bp2 = ub_c1, (0.0, 0.0)
        for beta in np.linspace(-0.08, 0.08, 17):
            for eta in np.linspace(-0.02, 0.04, 13):
                e0, u = eval_M(M0 - beta * M1 + eta * M2)
                if e0 > 1e-9 and u < best_q2:
                    best_q2, bp2 = u, (float(beta), float(eta))
        # Fine local polish around bp2
        b_cur, e_cur = bp2
        for step in [0.004, 0.001, 0.0003]:
            for _ in range(8):
                imp = False
                for db, de in [(step, 0), (-step, 0), (0, step), (0, -step), (step, step), (-step, -step), (step, -step), (-step, step)]:
                    e0, u = eval_M(M0 - (b_cur + db) * M1 + (e_cur + de) * M2)
                    if e0 > 1e-9 and u < best_q2 - 1e-6:
                        best_q2, b_cur, e_cur, imp = u, b_cur + db, e_cur + de, True
                if not imp: break

        # Also check 3D polish adding zeta * M3!
        best_q3, z_cur = best_q2, 0.0
        for step in [0.002, 0.0005, 0.0001]:
            for _ in range(6):
                imp = False
                for dz in (step, -step):
                    e0, u = eval_M(M0 - b_cur * M1 + e_cur * M2 + (z_cur + dz) * M3)
                    if e0 > 1e-9 and u < best_q3 - 1e-6:
                        best_q3, z_cur, imp = u, z_cur + dz, True
                if not imp: break

        rec = {
            "name": name, "k": k, "U_size": nU, "th7_pow_k": THETA7 ** k,
            "schur_c1": ub_c1, "Q2_ub": best_q2, "Q2_params": [round(b_cur, 6), round(e_cur, 6)],
            "Q3_ub": best_q3, "Q3_zeta": round(z_cur, 6), "elapsed_s": time.perf_counter() - t0,
        }
        out.append(rec)
        print(
            f"  [{name} k={k}, |U|={nU:3d}] Schur(c1)={ub_c1:.4f} | Q2={best_q2:.4f} (beta={b_cur:.5f}, eta={e_cur:.5f}) | "
            f"Q3={best_q3:.4f} (zeta={z_cur:.5f}) ({rec['elapsed_s']:.2f}s)"
        )
    return out


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(5252)

    print("=== Probe G5-S1 & G5-S2: Q_U(beta,eta), Q_U^(3), Fused S13, Radial LP, tau_cov & Pole Gap ===")
    families = [
        ("pk(9,3)", 9, 3, 15, True, False, True),
        ("pk(10,3) d>=5", 10, 3, 50, True, True, False),
        ("pk(11,3) d>=5", 11, 3, 12, True, True, False),
        ("rand(11,4)", 11, 4, 20, False, False, False),
        ("rand(12,4)", 12, 4, 10, False, False, False),
        ("rand(13,5)", 13, 5, 10, False, False, False),
    ]
    summary = []
    for label, n, r, n_want, pk_only, enf_d5, do_rad_all in families:
        tc = time.perf_counter()
        k = n - r
        if pk_only:
            Ps = sg4.sample_3color_pk(r, k, n_want, rng, max_trials=12000, enforce_d5=enf_d5)
        else:
            Ps = []
            while len(Ps) < n_want:
                P = rng.integers(0, 7, size=(r, k), dtype=np.int64)
                if s1.is_nondegenerate_P(P):
                    Ps.append(P)
        recs = []
        for idx, P in enumerate(Ps):
            do_r = do_rad_all or (idx < 3 and k <= 7)
            recs.append(eval_subspace_s1_s2(P, do_radial=do_r, assert_pk=pk_only))

        # Split stats for pk(10,3) into Z=0 vs Z>0
        z0 = [x for x in recs if x["n_zero"] == 0]
        zp = [x for x in recs if x["n_zero"] > 0]
        rad_vals = [x["radial_rat"] for x in recs if x["radial_rat"] is not None]

        entry = {
            "label": label, "n": n, "r": r, "k": k, "kappa": round(r / n, 4), "n_eval": len(recs),
            "n_Z0": len(z0), "n_Zpos": len(zp),
            "Zpos_broken_by_Q2": sum(1 for x in zp if x["q2_rat"] < 1.0 - 1e-6),
            "Zpos_broken_by_Q3": sum(1 for x in zp if x["q3_rat"] < 1.0 - 1e-6),
            "Zpos_broken_by_S13": sum(1 for x in zp if x["s13_rat"] < 1.0 - 1e-6),
            "q2_med_min_max": [float(np.median([x["q2_rat"] for x in recs])), float(min(x["q2_rat"] for x in recs)), float(max(x["q2_rat"] for x in recs))],
            "q3_med_min_max": [float(np.median([x["q3_rat"] for x in recs])), float(min(x["q3_rat"] for x in recs)), float(max(x["q3_rat"] for x in recs))],
            "s13_med_min_max": [float(np.median([x["s13_rat"] for x in recs])), float(min(x["s13_rat"] for x in recs)), float(max(x["s13_rat"] for x in recs))],
            "rad_med": float(np.median(rad_vals)) if rad_vals else None,
            "tau_cov_min_med_max": [float(min(x["tau_cov"] for x in recs)), float(np.median([x["tau_cov"] for x in recs])), float(max(x["tau_cov"] for x in recs))],
            "tau_1_min_med_max": [float(min(x["tau_1"] for x in recs)), float(np.median([x["tau_1"] for x in recs])), float(max(x["tau_1"] for x in recs))],
            "q2_pole_gap_min_med": [float(min(x["q2_pole_gap"] for x in recs)), float(np.median([x["q2_pole_gap"] for x in recs]))],
            "elapsed_s": time.perf_counter() - tc,
        }
        summary.append(entry)
        rad_s = f"{entry['rad_med']:.5f}" if entry["rad_med"] is not None else "  N/A  "
        print(
            f"  {label:14s} (n={len(recs):2d}, Z=0:{len(z0):2d}, Z>0:{len(zp):2d} [Q2/Q3/S13 break: {entry['Zpos_broken_by_Q2']}/{entry['Zpos_broken_by_Q3']}/{entry['Zpos_broken_by_S13']}]) | "
            f"med Q2={entry['q2_med_min_max'][0]:.5f}, Q3={entry['q3_med_min_max'][0]:.5f}, S13={entry['s13_med_min_max'][0]:.5f}, Rad={rad_s} | "
            f"tau_cov=[{entry['tau_cov_min_med_max'][0]:.2f},{entry['tau_cov_min_med_max'][1]:.2f},{entry['tau_cov_min_med_max'][2]:.2f}], "
            f"tau_1_med={entry['tau_1_min_med_max'][1]:.4f}, pole_gap_med={entry['q2_pole_gap_min_med'][1]:.4f} ({entry['elapsed_s']:.2f}s)"
        )

    nonvt = run_nonvt_qu()
    out = {"elapsed_s": time.perf_counter() - t0, "families": summary, "nonvt_qu": nonvt}
    out_path = Path(__file__).with_name("probe_spectrum_g5_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all G5-S1/S2 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
