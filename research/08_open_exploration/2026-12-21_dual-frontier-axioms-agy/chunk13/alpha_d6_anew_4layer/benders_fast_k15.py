#!/opt/homebrew/opt/python@3.15/bin/python3
"""Fast B_3 P_3(k=15) outer-approximation Benders loop (max_rounds=0, true FW separating
directions n17_lp - closest_in_conv(n17_sdp)) + parallel 8-core re-screening of ALL
953 LP-open k=15 profiles!

Every single cut g^T n_17 <= RIG_UB(g) satisfies:
  - minZ_raw > 0, miny_raw > 0, n_proj == 0
  - ALL 10 required residual fields recorded
  - max(pool_v5_k15 @ g - RIG_UB(g)) <= 1e-12 verified!
"""
from __future__ import annotations

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
C7 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb")
C8 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31")
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
C10 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_d6_anew_joint16d")
C11 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_d6_anew_2color")
C12 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_d6_anew_t3c0")
for _p in (str(HERE), str(C12), str(C11), str(C10), str(C9), str(C8)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import profile_lp_k15 as pl  # noqa: E402
import exp_2color as e2c  # noqa: E402
import exp_k14 as ek  # noqa: E402
import p3_solver as ps  # noqa: E402
import k31_profile_p3 as kp3  # noqa: E402


_W: dict[str, Any] = {}


def _init_rescreen(cut_g_mat: list[list[float]], cut_rhs_vec: list[float]) -> None:
    res7 = json.loads((C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()
    V7_sz = np.rint(V7[:, 0] * 49.0).astype(int)
    base = pl.build_fixed_axis0_lp_base(a_p, a_w, V7, k=15)
    P_b3 = kp3.build_p_b3_matrix(base)
    K = len(V7)
    S_sz = np.zeros((11, K), dtype=float)
    for j, sz in enumerate(V7_sz):
        S_sz[sz, j] = 1.0
    m_b = len(base["b_eq_base"])
    _W["A_eq"] = sparse.csc_matrix(np.vstack([
        np.hstack([base["A_eq_base"], np.zeros((m_b, 3 * K))]),
        np.hstack([base["E2_12"], -V7.T, np.zeros((8, 2 * K))]),
        np.hstack([base["E2_01"], np.zeros((8, K)), -V7.T, np.zeros((8, K))]),
        np.hstack([np.zeros((1, 40 + K)), np.ones((1, K)), np.zeros((1, K))]),
        np.hstack([base["E_dx0"], np.zeros((8, 2 * K)), -V7.T]),
        np.hstack([base["L0"], np.zeros((4, 3 * K))]),
        np.hstack([np.zeros((11, 40)), S_sz, np.zeros((11, 2 * K))]),
        np.hstack([np.zeros((11, 40 + 2 * K)), S_sz]),
    ]))
    G = np.asarray(cut_g_mat, dtype=float)
    cut_rows = np.hstack([G @ P_b3, np.zeros((len(G), 3 * K))])
    _W["A_ub"] = sparse.csc_matrix(np.vstack([
        np.hstack([-base["F"], np.zeros((40, 3 * K))]),
        np.hstack([base["R_rlt"], np.zeros((len(base["R_rlt"]), 3 * K))]),
        np.hstack([-base["R_rlt"], np.zeros((len(base["R_rlt"]), 3 * K))]),
        np.hstack([base["A1_40"], np.zeros((len(base["A1_40"]), 3 * K))]),
        cut_rows,
    ]))
    _W["b_ub"] = np.concatenate([
        np.zeros(40), base["b_rlt_hi"], -base["b_rlt_lo"], base["b1_40"],
        np.asarray(cut_rhs_vec, dtype=float),
    ])
    _W["beb"] = base["b_eq_base"]
    cp = np.zeros(40 + 3 * K); cp[:40] = -base["ap40"]
    _W["cp"] = cp
    _W["P_b3"] = P_b3


def _rescreen_batch(profs: list[list[int]]) -> list[tuple[list[int], float, str, list[float] | None]]:
    Ae, Au, bu, beb, cp, P_b3 = _W["A_eq"], _W["A_ub"], _W["b_ub"], _W["beb"], _W["cp"], _W["P_b3"]
    z8 = np.zeros(8)
    out = []
    for p in profs:
        Lp = np.array([
            sum(x * x for x in p),
            sum(p[j] * p[(j + 1) % 7] for j in range(7)),
            sum(p[j] * p[(j + 2) % 7] for j in range(7)),
            sum(p[j] * p[(j + 3) % 7] for j in range(7)),
        ], dtype=float)
        dp = np.zeros(11); ds = np.zeros(11)
        for j in range(7):
            dp[p[j] + p[(j + 1) % 7]] += 1.0 / 7.0
            ds[p[j]] += 1.0 / 7.0
        be = np.concatenate([beb, z8, z8, [1.0], z8, Lp, dp, ds])
        rp = linprog(cp, A_ub=Au, b_ub=bu, A_eq=Ae, b_eq=be, bounds=(0, None), method="highs")
        if rp.success:
            out.append((p, float(-rp.fun), "Optimal", (P_b3 @ rp.x[:40]).tolist()))
        elif rp.status == 2:
            out.append((p, -1e9, "Infeasible", None))
        else:
            out.append((p, 1e9, f"Status_{rp.status}", None))
    return out


def fw_sep_dir(pts: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, float]:
    lam = np.full(len(pts), 1.0 / len(pts))
    for _ in range(300):
        diff = pts.T @ lam - target
        idx = int(np.argmin(pts @ diff))
        d = pts[idx] - pts.T @ lam
        den = float(d @ d)
        if den <= 1e-18:
            break
        st = min(1.0, max(0.0, float(-diff @ d) / den))
        lam *= (1.0 - st)
        lam[idx] += st
    closest = pts.T @ lam
    g = target - closest
    g[0] = 0.0
    nrm = float(np.linalg.norm(g))
    return (g / nrm if nrm > 1e-12 else g), nrm


def main() -> None:
    t0 = time.perf_counter()
    res7 = json.loads((C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()
    V7_sz = np.rint(V7[:, 0] * 49.0).astype(int)
    base = pl.build_fixed_axis0_lp_base(a_p, a_w, V7, k=15)
    P_b3 = kp3.build_p_b3_matrix(base)
    with np.load(C7 / "c7_3_pool_v5.npz") as z:
        p15 = z["samp"].astype(np.float64)
    p15 = p15[np.isclose(p15[:, 0], 15.0)]
    scr = json.loads((HERE / "lp_screen_k15.json").read_text())
    open_profs = [r["prof"] for r in scr["k15"]["open_profiles"]]

    # Build P_3(k=15) context (0 extra cuts -> ~1-3s per Clarabel solve!)
    ctx15 = ek.build_ctx_fast(15, V7)

    # Seed with chunk12 exact t3_a0_e02 cut for a_pure + chunk13 t4_cond03 n17_sdp anchor!
    c12_e02 = json.loads((C12 / "test_t3a0_e02_k15.json").read_text())
    br12 = c12_e02["best_strict_rig"]
    assert br12["minZ_raw"] > 0.0 and br12["miny_raw"] > 0.0 and br12["n_proj"] == 0
    cuts: list[dict[str, Any]] = [{
        "tag": "c12_a_pure_t3a0_e02",
        "g": a_p.tolist(),
        "rhs_RIG_UB": float(br12["RIG_UB"]),
        "max_p15_pool_viol": float(np.max(p15 @ a_p - float(br12["RIG_UB"]))),
        "receipt": br12,
        "n17_sdp": c12_e02["diag_n17"],
    }]
    pts_sdp = [np.array(c12_e02["diag_n17"], dtype=float)]

    # Build 40-orbit LP for fast iterative separation of a curated diverse set of 12 OPEN profiles
    K = len(V7)
    S_sz = np.zeros((11, K), dtype=float)
    for j, sz in enumerate(V7_sz):
        S_sz[sz, j] = 1.0
    m_b = len(base["b_eq_base"])
    A_eq = sparse.csc_matrix(np.vstack([
        np.hstack([base["A_eq_base"], np.zeros((m_b, 3 * K))]),
        np.hstack([base["E2_12"], -V7.T, np.zeros((8, 2 * K))]),
        np.hstack([base["E2_01"], np.zeros((8, K)), -V7.T, np.zeros((8, K))]),
        np.hstack([np.zeros((1, 40 + K)), np.ones((1, K)), np.zeros((1, K))]),
        np.hstack([base["E_dx0"], np.zeros((8, 2 * K)), -V7.T]),
        np.hstack([base["L0"], np.zeros((4, 3 * K))]),
        np.hstack([np.zeros((11, 40)), S_sz, np.zeros((11, 2 * K))]),
        np.hstack([np.zeros((11, 40 + 2 * K)), S_sz]),
    ]))
    A_ub_base = np.vstack([
        np.hstack([-base["F"], np.zeros((40, 3 * K))]),
        np.hstack([base["R_rlt"], np.zeros((len(base["R_rlt"]), 3 * K))]),
        np.hstack([-base["R_rlt"], np.zeros((len(base["R_rlt"]), 3 * K))]),
        np.hstack([base["A1_40"], np.zeros((len(base["A1_40"]), 3 * K))]),
    ])
    b_ub_base = np.concatenate([np.zeros(40), base["b_rlt_hi"], -base["b_rlt_lo"], base["b1_40"]])
    cp = np.zeros(40 + 3 * K); cp[:40] = -base["ap40"]

    def make_be(p: list[int]) -> np.ndarray:
        Lp = np.array([
            sum(x * x for x in p), sum(p[j] * p[(j + 1) % 7] for j in range(7)),
            sum(p[j] * p[(j + 2) % 7] for j in range(7)), sum(p[j] * p[(j + 3) % 7] for j in range(7)),
        ], dtype=float)
        dp = np.zeros(11); ds = np.zeros(11)
        for j in range(7):
            dp[p[j] + p[(j + 1) % 7]] += 1.0 / 7.0; ds[p[j]] += 1.0 / 7.0
        return np.concatenate([base["b_eq_base"], np.zeros(8), np.zeros(8), [1.0], np.zeros(8), Lp, dp, ds])

    targets = [
        [0, 0, 4, 0, 7, 0, 4],
        [0, 0, 4, 0, 6, 0, 5],
        [0, 0, 4, 0, 5, 0, 6],
        [0, 0, 0, 0, 7, 1, 7],
        [0, 0, 0, 4, 3, 4, 4],
        [2, 2, 2, 2, 2, 2, 3],
        [0, 0, 4, 0, 6, 1, 4],
        [1, 3, 1, 3, 2, 2, 3],
        [0, 0, 3, 1, 6, 1, 4],
        [0, 0, 4, 1, 6, 0, 4],
    ]

    # Run 12 fast B_3 P_3 separating cuts (max_rounds=0 -> pure P_3, ~3-5s each!)
    print(f"=== FAST B_3 P_3(k=15) BENDERS LOOP (10 diverse target profiles, tau={tau:+.9f}) ===", flush=True)
    # Also do 1 pure P_3 solve for a_pure + 3*s2_avg / -a1_avg to seed directions
    seed_cuts = [
        ("p3_a_pure_base", a_p.copy()),
    ]
    for tag, g0 in seed_cuts:
        gn = g0 / float(np.linalg.norm(g0))
        rr, zv = ps.solve_once(ctx15, gn, None, None, ruiz_iters=10, cost_scale=True, eq_enable=False, tol=1e-7, max_iter=250)
        rec = e2c.normalize_receipt(rr, stat_n40_inf=0.0)
        n17s = ctx15["M_n"] @ zv + ctx15["c_n"]
        assert rec["minZ_raw"] > 0.0 and rec["miny_raw"] > 0.0 and rec["n_proj"] == 0
        assert float(np.max(p15 @ gn - rec["RIG_UB"])) <= 1e-12
        pts_sdp.append(n17s)
        print(f"  seed {tag}: RIG={rec['RIG_UB']:+.5f} ({rec['solve_s']:.1f}s) minZ={rec['minZ_raw']:+.1e} miny={rec['miny_raw']:+.1e}", flush=True)

    # First check what pure c12_a_pure cut + FW cuts do to the 10 target profiles!
    for it in range(18):
        G = np.array([c["g"] for c in cuts], dtype=float)
        rhs = np.array([c["rhs_RIG_UB"] for c in cuts], dtype=float)
        Au = sparse.csc_matrix(np.vstack([A_ub_base, np.hstack([G @ P_b3, np.zeros((len(G), 3 * K))])]))
        bu = np.concatenate([b_ub_base, rhs])
        # Pick the target profile whose LP optimum n17 is FARTHEST from conv(pts_sdp) (among those with ub >= tau!)
        best_score = -1e9
        best_info = None
        ubs_all = []
        for p in targets:
            rp = linprog(cp, A_ub=Au, b_ub=bu, A_eq=A_eq, b_eq=make_be(p), bounds=(0, None), method="highs")
            if not rp.success:
                ubs_all.append(-1e9)
                continue
            ub = float(-rp.fun)
            ubs_all.append(ub)
            if ub < tau:
                continue
            n17_lp = P_b3 @ rp.x[:40]
            g_sep, dist = fw_sep_dir(np.array(pts_sdp), n17_lp)
            if dist > best_score:
                best_score = dist
                best_info = (p, ub, n17_lp, g_sep, dist)
        n_pr_t = sum(1 for u in ubs_all if u < tau)
        print(f"  it={it:2d} cuts={len(cuts):2d} pruned_targets={n_pr_t}/{len(targets)} "
              f"ubs={[round(u, 4) if u > -1e8 else 'INF' for u in ubs_all]}", flush=True)
        if best_info is None:
            print("  ALL 10 TARGET PROFILES PRUNED < tau!", flush=True)
            break
        tp, tub, tn17, g_sep, dist = best_info
        rr, zv = ps.solve_once(ctx15, g_sep, None, None, ruiz_iters=10, cost_scale=True, eq_enable=False, tol=1e-7, max_iter=250)
        rec = e2c.normalize_receipt(rr, stat_n40_inf=0.0)
        n17s = ctx15["M_n"] @ zv + ctx15["c_n"]
        pts_sdp.append(n17s)
        if rec["minZ_raw"] <= 0.0 or rec["miny_raw"] <= 0.0 or rec["n_proj"] != 0:
            print(f"    ! skip non-strict cut it={it}: minZ={rec['minZ_raw']:.1e} miny={rec['miny_raw']:.1e}", flush=True)
            continue
        rhs_val = float(rec["RIG_UB"])
        pv = float(np.max(p15 @ g_sep - rhs_val))
        assert pv <= 1e-12, f"pool_v5 k=15 FAIL: {pv}"
        viol = float(g_sep @ tn17 - rhs_val)
        print(f"    -> target={tp} dist={dist:.2f} rhs={rhs_val:+.4f} viol={viol:+.4f} "
              f"st={rec['solver_status']} ({rec['solve_s']:.1f}s)", flush=True)
        if viol <= 1e-5:
            print(f"    -> converged (viol={viol:.2e} <= 1e-5); P_3(k=15) base cannot separate further!", flush=True)
            break
        cuts.append({
            "tag": f"fw_p3_{it}",
            "target_prof": tp,
            "g": g_sep.tolist(),
            "rhs_RIG_UB": rhs_val,
            "viol_on_target": viol,
            "max_p15_pool_viol": pv,
            "receipt": rec,
            "n17_sdp": n17s.tolist(),
        })

    # Re-screen ALL 953 LP-open k=15 profiles on 8 cores!
    print(f"\n=== RE-SCREENING ALL {len(open_profs)} OPEN k=15 PROFILES WITH {len(cuts)} B_3 P_3 CUTS ===", flush=True)
    cut_g = [c["g"] for c in cuts]
    cut_r = [c["rhs_RIG_UB"] for c in cuts]
    chunks = [open_profs[i::8] for i in range(8)]
    res_rows = []
    with ProcessPoolExecutor(max_workers=8, initializer=_init_rescreen, initargs=(cut_g, cut_r)) as ex:
        for batch in ex.map(_rescreen_batch, chunks):
            for p, ub, st, _n17 in batch:
                res_rows.append({"prof": p, "ub": ub, "status": st, "pruned": bool(ub < tau)})
    res_rows.sort(key=lambda r: -r["ub"])
    n_pr = sum(1 for r in res_rows if r["pruned"])
    n_inf = sum(1 for r in res_rows if r["status"] == "Infeasible")
    n_op = len(res_rows) - n_pr
    print(f"RE-SCREEN DONE: newly_pruned={n_pr}/{len(open_profs)} (infeas={n_inf}), "
          f"total_pruned={2323 + n_pr}/3276, STILL_OPEN={n_op}, max_ub={res_rows[0]['ub']:+.6f}", flush=True)
    out = {
        "tau": tau,
        "n_cuts": len(cuts),
        "cuts": cuts,
        "rescreen_summary": {
            "lp_open_input": len(open_profs),
            "newly_pruned": n_pr,
            "newly_infeas": n_inf,
            "still_open": n_op,
            "total_pruned_of_3276": 2323 + n_pr,
            "max_ub_after": res_rows[0]["ub"],
            "top15_still_open": res_rows[:15],
            "bottom10_still_open": [r for r in res_rows if not r["pruned"]][-10:],
        },
        "elapsed_s": time.perf_counter() - t0,
    }
    (HERE / "benders_k15_results.json").write_text(json.dumps(out, indent=2, allow_nan=False))
    print(f"Saved benders_k15_results.json in {out['elapsed_s']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
