#!/usr/bin/env python3
"""Main reproducible experiment for r2_p3_w14:
Coupling the d=4 3-point Terwilliger SDP with full-rank Bohr-bias constraints
(r in {1, 2, 4}, gamma in {0.30, 0.50, 0.65}) to test whether combining Bohr bias
+ 3-point PSD breaks the flat-spectrum region around M = 95..108.

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import clarabel
import numpy as np
import scipy.sparse as sp

import terwilliger_solver as ts

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
OUT_JSON = HERE / "output.json"
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_LB_LEAN = 3.258840066218353


def solve_2pt_orbit_lp(model: ts.TerwilligerModel, orbit_bohr_corb=None, flat_avg_gamma=None) -> dict:
    """Solve the exact H_0-orbit-averaged 2-point LP (z >= 0, zhat_avg >= 0, optional Bohr/flat)."""
    nv = model.n_vorb
    vorb_sz = np.array(model.v_orbit_sizes, dtype=np.float64)
    c_vec = -vorb_sz.copy()
    A_eq = sp.csc_matrix(([1.0], ([0], [0])), shape=(1, nv))
    b_eq = np.array([1.0])
    in_m = [
        sp.csc_matrix((-np.ones(nv - 1), (np.arange(nv - 1), np.arange(1, nv))), shape=(nv - 1, nv)),
        sp.csc_matrix(-model.avg_F_weighted[1:]),
    ]
    in_b = [np.zeros(nv - 1), np.zeros(model.avg_F_weighted.shape[0] - 1)]
    if orbit_bohr_corb:
        rows = [coeff * vorb_sz - model.avg_F_weighted[ci] for ci, coeff in orbit_bohr_corb.items()]
        in_m.append(sp.csc_matrix(np.vstack(rows)))
        in_b.append(np.zeros(len(rows)))
    if flat_avg_gamma is not None:
        fg2 = flat_avg_gamma ** 2
        in_m.append(sp.csc_matrix(model.avg_F_weighted[1:] - fg2 * vorb_sz[None, :]))
        in_b.append(np.zeros(model.avg_F_weighted.shape[0] - 1))
    A_in = sp.vstack(in_m, format="csc")
    b_in = np.concatenate(in_b)
    A = sp.vstack([A_eq, A_in], format="csc")
    b = np.concatenate([b_eq, b_in])
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.direct_solve_method = "faer"
    st.tol_gap_abs = 1e-9
    st.tol_gap_rel = 1e-9
    st.tol_feas = 1e-9
    sol = clarabel.DefaultSolver(
        sp.csc_matrix((nv, nv)),
        c_vec,
        A,
        b,
        [clarabel.ZeroConeT(1), clarabel.NonnegativeConeT(A_in.shape[0])],
        st,
    ).solve()
    status = str(sol.status).split(".")[-1]
    return {
        "status": status,
        "M": -float(sol.obj_val) if sol.obj_val is not None and math.isfinite(sol.obj_val) else None,
    }


def analyze_m108_witness() -> dict:
    """Compute exact Fourier orbit stats of staged d=4 M=108 code."""
    wpath = REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"
    with open(wpath, "r", encoding="utf-8") as f:
        data = json.load(f)
    pts = np.array(data["vertices"], dtype=int)
    M, d = pts.shape
    x = np.zeros((7,) * d, dtype=np.float64)
    for pt in pts:
        x[tuple(pt % 7)] = 1.0
    absx = np.abs(np.fft.fftn(x)) / M

    # Greedy rank-4 over F_7 from heaviest non-DC modes
    def rank_f7(rows):
        if not rows:
            return 0
        mat = [[int(v) % 7 for v in r] for r in rows]
        R, C = len(mat), len(mat[0])
        rk = 0
        for c in range(C):
            piv = next((i for i in range(rk, R) if mat[i][c] % 7 != 0), None)
            if piv is None:
                continue
            mat[rk], mat[piv] = mat[piv], mat[rk]
            inv = pow(mat[rk][c] % 7, 5, 7)
            mat[rk] = [(v * inv) % 7 for v in mat[rk]]
            for i in range(R):
                if i != rk and mat[i][c] % 7 != 0:
                    fac = mat[i][c] % 7
                    mat[i] = [(mat[i][j] - fac * mat[rk][j]) % 7 for j in range(C)]
            rk += 1
        return rk

    order = np.argsort(-absx.ravel())
    rank4 = []
    seen = set()
    for idx in order[1:]:
        c = tuple(int(v) for v in np.unravel_index(idx, (7,) * d))
        rep = min(c, tuple((-v) % 7 for v in c))
        if rep in seen:
            continue
        seen.add(rep)
        if rank_f7(rank4 + [c]) > len(rank4):
            rank4.append(c)
        if len(rank4) == 4:
            break

    def orbit_stats(rep):
        orb = set()
        for s in itertools.product((1, -1), repeat=4):
            sc = tuple((a * b) % 7 for a, b in zip(s, rep))
            for p in itertools.permutations(sc):
                orb.add(p)
        vals = np.array([absx[p] for p in orb], dtype=np.float64)
        return {
            "orbit": list(rep),
            "size": len(orb),
            "num_pairs": len(orb) // 2,
            "b": sum(1 for v in rep if v == 3),
            "max_amp": float(np.max(vals)),
            "rms_amp": float(np.sqrt(np.mean(vals ** 2))),
            "min_amp": float(np.min(vals)),
        }

    # b-shell Parseval distribution
    tot_ndc = float(np.sum(absx ** 2) - 1.0)
    b_shares = {}
    for c in itertools.product(range(7), repeat=4):
        if not any(c):
            continue
        b = sum(1 for v in c if min(v, 7 - v) == 3)
        b_shares[b] = b_shares.get(b, 0.0) + float(absx[c] ** 2)
    b_shares_pct = {str(k): round(100.0 * v / tot_ndc, 4) for k, v in sorted(b_shares.items())}

    return {
        "M": int(M),
        "rate": float(M ** 0.25),
        "b_shell_pct": b_shares_pct,
        "heaviest_rank4_modes": [
            {"chi": list(c), "abs_xhat_over_M": float(absx[c]), "sorted_abs": sorted(min(v, 7 - v) for v in c)}
            for c in rank4
        ],
        "key_orbits": [
            orbit_stats(r)
            for r in [(0, 0, 0, 3), (0, 0, 0, 1), (0, 1, 1, 3), (1, 1, 1, 3), (0, 0, 1, 3), (2, 2, 2, 2)]
        ],
    }


def save_json(payload: dict) -> None:
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    results: dict = {
        "agent": "r2_p3_w14",
        "pod": "pod3_globald",
        "status": "numerical",
        "description": "Coupling 3-point Terwilliger SDP with Bohr-bias constraints on C_7^{boxtimes d} (d=2,3,4) and C_5^2 control.",
        "reference_bounds": {
            "vartheta_C7": VARTHETA_C7,
            "vartheta_C7_sq": VARTHETA_C7 ** 2,
            "vartheta_C7_cube": VARTHETA_C7 ** 3,
            "vartheta_C7_pow4": VARTHETA_C7 ** 4,
            "theta_lower_lean": THETA_LB_LEAN,
            "d4_known_lower_M": 108,
            "d4_flat_witness_R2_M103_max_amp": 0.268954,
        },
        "m108_witness": analyze_m108_witness(),
        "c5_control": {},
        "d2_results": [],
        "d3_results": [],
        "d4_results": [],
    }
    save_json(results)

    # 1. C_5^2 calibration control
    mdl_c5_2 = ts.build_terwilliger_model(5, 2)
    r_c5_base = ts._direct_clarabel_solve(mdl_c5_2, use_rlt_lower=False)
    c5_b1 = mdl_c5_2.chi_orbits.index((0, 2))
    c5_bohr = []
    for g in (0.30, 0.50, 0.65):
        rr = ts._direct_clarabel_solve(mdl_c5_2, use_rlt_lower=False, orbit_bohr_corb={c5_b1: g ** 2})
        c5_bohr.append({"gamma": g, "M": rr.get("M"), "M_per_dim": rr.get("M_per_dim"), "status": rr["status"]})
    results["c5_control"] = {
        "pure_3pt": r_c5_base,
        "b1_axis_r2": c5_bohr,
        "note": "Real tight C_5^2 code {(k,2k mod 5)} has M=5 with 100% non-DC mass on orbit (1,2), zero on axis (0,2).",
    }
    save_json(results)
    print(f"[C5^2] pure={r_c5_base['M']:.8f} b1={r_c5_base['b1_share_pct']:.2f}%", flush=True)

    # 2. d=2 C_7^2
    mdl2 = ts.build_terwilliger_model(7, 2)
    r2_base = ts._direct_clarabel_solve(mdl2, use_rlt_lower=False)
    m2_base = r2_base["M"]
    results["d2_base"] = r2_base
    c2_30 = mdl2.chi_orbits.index((0, 3))
    c2_10 = mdl2.chi_orbits.index((0, 1))
    for label, corb, r_pairs, orb_pairs in [
        ("b1_axis_r1", c2_30, 1, 2),
        ("b1_axis_r2", c2_30, 2, 2),
        ("b0_axis_r2", c2_10, 2, 2),
    ]:
        for g in (0.30, 0.50, 0.65):
            ob = {corb: (r_pairs / orb_pairs) * (g ** 2)}
            m2pt = solve_2pt_orbit_lp(mdl2, orbit_bohr_corb=ob)["M"]
            rr = ts._direct_clarabel_solve(mdl2, use_rlt_lower=False, orbit_bohr_corb=ob)
            results["d2_results"].append({
                "label": label,
                "r": r_pairs,
                "gamma": g,
                "eff_alpha": (r_pairs / orb_pairs) * (g ** 2),
                "M_2pt_orb": m2pt,
                "M_3pt_bohr": rr.get("M"),
                "M_per_dim": rr.get("M_per_dim"),
                "synergy": (min(m2_base, m2pt) - rr["M"]) if (rr.get("M") is not None and m2pt is not None) else None,
                "solver_receipt": rr.get("solver_receipt"),
            })
    save_json(results)
    print(f"[C7^2] pure={m2_base:.6f} ({m2_base**0.5:.6f}/d)", flush=True)

    # 3. d=3 C_7^3
    mdl3 = ts.build_terwilliger_model(7, 3)
    r3_base = ts._direct_clarabel_solve(mdl3, use_rlt_lower=False)
    m3_base = r3_base["M"]
    results["d3_base"] = r3_base
    c3_300 = mdl3.chi_orbits.index((0, 0, 3))
    c3_100 = mdl3.chi_orbits.index((0, 0, 1))
    c3_310 = mdl3.chi_orbits.index((0, 1, 3))
    c3_311 = mdl3.chi_orbits.index((1, 1, 3))
    for label, corb, r_pairs, orb_pairs in [
        ("b1_axis_r1", c3_300, 1, 3),
        ("b1_axis_r2", c3_300, 2, 3),
        ("b1_axis_r3", c3_300, 3, 3),
        ("b0_axis_r3", c3_100, 3, 3),
        ("orb_013_r3", c3_310, 3, 12),
        ("orb_113_r3", c3_311, 3, 12),
    ]:
        for g in (0.30, 0.50, 0.65):
            ob = {corb: (r_pairs / orb_pairs) * (g ** 2)}
            m2pt = solve_2pt_orbit_lp(mdl3, orbit_bohr_corb=ob)["M"]
            rr = ts._direct_clarabel_solve(mdl3, use_rlt_lower=False, orbit_bohr_corb=ob)
            results["d3_results"].append({
                "label": label,
                "r": r_pairs,
                "gamma": g,
                "eff_alpha": (r_pairs / orb_pairs) * (g ** 2),
                "M_2pt_orb": m2pt,
                "M_3pt_bohr": rr.get("M"),
                "M_per_dim": rr.get("M_per_dim"),
                "synergy": (min(m3_base, m2pt) - rr["M"]) if (rr.get("M") is not None and m2pt is not None) else None,
                "solver_receipt": rr.get("solver_receipt"),
            })
    save_json(results)
    print(f"[C7^3] pure={m3_base:.6f} ({m3_base**(1/3):.6f}/d)", flush=True)

    # 4. d=4 C_7^4 (Schur-Weyl 19 blocks, max 58x58, exact CLARABEL/faer)
    print("[C7^4] building model...", flush=True)
    mdl4 = ts.build_terwilliger_model(7, 4, verbose=False)
    results["d4_meta"] = {
        "n_vorb": mdl4.n_vorb,
        "n_triples": mdl4.n_triples,
        "n_vars": mdl4.n_vars,
        "n_blocks": len(mdl4.blocks),
        "block_mults": sorted([b["mult"] for b in mdl4.blocks], reverse=True),
        "total_nnz": sum(b["A_sp"].nnz for b in mdl4.blocks),
    }
    print(f"[C7^4] solving pure baseline...", flush=True)
    r4_base = ts._direct_clarabel_solve(
        mdl4, use_rlt_lower=False, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=60
    )
    m4_base = r4_base.get("M")
    results["d4_base"] = r4_base
    save_json(results)
    print(
        f"[C7^4] pure={m4_base:.6f} ({m4_base**0.25:.6f}/d) ratio_to_theta4={m4_base/(VARTHETA_C7**4):.6f} "
        f"b1={r4_base.get('b1_share_pct', 0):.2f}% t={r4_base['solve_time_s']:.1f}s",
        flush=True,
    )

    c4_3000 = mdl4.chi_orbits.index((0, 0, 0, 3))
    c4_1000 = mdl4.chi_orbits.index((0, 0, 0, 1))
    c4_0113 = mdl4.chi_orbits.index((0, 1, 1, 3))
    c4_1113 = mdl4.chi_orbits.index((1, 1, 1, 3))
    d4_configs = [
        ("b1_axis_r1", {c4_3000: (1 / 4) * (0.65 ** 2)}, None, 1, 0.65),
        ("b1_axis_r2", {c4_3000: (2 / 4) * (0.50 ** 2)}, None, 2, 0.50),
        ("b1_axis_r2", {c4_3000: (2 / 4) * (0.65 ** 2)}, None, 2, 0.65),
        ("b1_axis_r4", {c4_3000: (4 / 4) * (0.30 ** 2)}, None, 4, 0.30),
        ("b1_axis_r4", {c4_3000: (4 / 4) * (0.50 ** 2)}, None, 4, 0.50),
        ("b1_axis_r4", {c4_3000: (4 / 4) * (0.65 ** 2)}, None, 4, 0.65),
        ("M108_r4",    {c4_1113: (1 / 32) * (0.65 ** 2), c4_0113: (3 / 48) * (0.65 ** 2)}, None, 4, 0.65),
        ("b0_axis_r4", {c4_1000: (4 / 4) * (0.50 ** 2)}, None, 4, 0.50),
        ("flat_avg",   None, 0.30, 0, 0.30),
    ]
    for label, ob, flat_g, r_val, g_val in d4_configs:
        t0 = time.monotonic()
        m2pt = solve_2pt_orbit_lp(mdl4, orbit_bohr_corb=ob, flat_avg_gamma=flat_g)["M"]
        rr = ts._direct_clarabel_solve(
            mdl4,
            use_rlt_lower=False,
            orbit_bohr_corb=ob,
            flat_avg_gamma=flat_g,
            tol_gap_abs=1e-8,
            tol_gap_rel=1e-8,
            tol_feas=1e-8,
            max_iter=60,
        )
        m3 = rr.get("M")
        syn = (min(m4_base, m2pt) - m3) if (m4_base is not None and m2pt is not None and m3 is not None) else None
        entry = {
            "label": label,
            "r": r_val,
            "gamma": g_val,
            "orbit_bohr": {str(k): v for k, v in ob.items()} if ob else None,
            "flat_avg_gamma": flat_g,
            "M_2pt_orb": m2pt,
            "M_3pt_bohr": m3,
            "M_per_dim": rr.get("M_per_dim"),
            "breaks_108": (m3 < 108.0) if m3 is not None else None,
            "breaks_95": (m3 < 95.0) if m3 is not None else None,
            "synergy": syn,
            "b1_share_pct": rr.get("b1_share_pct"),
            "status": rr["status"],
            "solve_time_s": rr["solve_time_s"],
            "num_iters": rr["num_iters"],
            "solver_receipt": rr.get("solver_receipt"),
        }
        results["d4_results"].append(entry)
        save_json(results)
        print(
            f"[C7^4] {label:12s} r={r_val} g={g_val:.2f}: 2pt={m2pt:.4f} 3pt+bohr={m3} "
            f"syn={syn} b1={rr.get('b1_share_pct')} t={time.monotonic()-t0:.1f}s [{rr['status']}]",
            flush=True,
        )


if __name__ == "__main__":
    main()
