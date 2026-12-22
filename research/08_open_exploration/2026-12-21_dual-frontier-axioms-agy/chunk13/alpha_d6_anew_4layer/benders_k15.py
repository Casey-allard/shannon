#!/opt/homebrew/opt/python@3.15/bin/python3
"""B_3 P_3(k=15) Outer-Approximation Benders Engine for ALL 3,276 D_7-canonical k=15 profiles!

Mathematical theorem (100% sound):
  For ANY independent set I in IS(C_7^3) with |I| = 15 and ANY vector g in R^17:
    g^T (P_b3 @ n_40(I)) = g^T n_17(I) <= RIG_UB_{P_3(k=15)}(g),
  where RIG_UB is computed strictly with minZ_raw > 0, miny_raw > 0, n_proj == 0,
  and all 10 required residual fields verified!

Strategy:
  1. Start from the 953 LP-open k=15 profiles in `lp_screen_k15.json` (the other 2,323 are
     already rigorously proved < tau by the fixed E2_01_sym 40-orbit LP!).
  2. Maintain a sound polyhedral outer approximation of proj_{17}(P_3(k=15) + 3pt) via exact
     B_3 P_3 SDP cuts g_j^T n_17 <= RIG_UB(g_j) (plus the already-verified chunk12
     t3_a0_e02 cut a_pure^T n_17 <= +0.091373!).
  3. Actually even BETTER: in each iteration, run cutting planes on the HIGHEST-UB open
     profile (and diverse profiles like [2,2,2,2,2,2,3], [0,0,0,4,3,4,4], [0,0,4,0,6,1,4])
     using exact B_3 P_3 + 3pt (+ tc_a0..a3?) with separating direction
       g = n17_lp - n17_p3  (or pure exact a_pure + alpha * (n17_lp - n17_p3))!
  4. Wait: we can ALSO check in 1 second whether `n17_lp` is feasible in `P_3(k=15)`!
  5. After collecting cuts, re-screen ALL 953 open profiles in parallel on 8 cores!
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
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
import run_k15_t3c0 as rk15  # noqa: E402


def solve_p3_dir(
    ctx: dict[str, Any], g: np.ndarray, pool_A: np.ndarray, pool_b: np.ndarray,
    tol: float = 1e-7, max_iter: int = 250, max_rounds: int = 4, eps_add: float = 5e-4,
) -> tuple[dict[str, Any], np.ndarray]:
    """Solve B_3 P_3(k=15) + 3pt for linear objective g^T n_17 with strict RIG_UB."""
    active = np.zeros(len(pool_b), dtype=bool)
    best_rec = None
    best_n17 = None
    last_n17 = None
    for rd in range(max_rounds + 1):
        ex_A = pool_A[active] if np.any(active) else None
        ex_b = pool_b[active] if np.any(active) else None
        rec_raw, z_val = ps.solve_once(
            ctx, g, ex_A, ex_b,
            ruiz_iters=10, cost_scale=True, eq_enable=False, tol=tol, max_iter=max_iter,
        )
        rec = e2c.normalize_receipt(rec_raw, stat_n40_inf=0.0)
        n17 = ctx["M_n"] @ z_val + ctx["c_n"]
        last_n17 = n17
        if rec["minZ_raw"] > 0.0 and rec["miny_raw"] > 0.0 and rec["n_proj"] == 0:
            if best_rec is None or rec["RIG_UB"] < best_rec["RIG_UB"]:
                best_rec = dict(rec)
                best_rec["round"] = rd
                best_n17 = n17.copy()
        viols = pool_A @ z_val - pool_b
        rem = np.where(~active, viols, -1e9)
        if rd == max_rounds or float(rem.max()) <= eps_add:
            break
        cand = np.flatnonzero(~active & (viols > eps_add))
        if len(cand) > 300:
            cand = cand[np.argsort(-viols[cand])[:300]]
        active[cand] = True
    assert best_rec is not None, f"Failed to get strict RIG receipt for direction!"
    return best_rec, (best_n17 if best_n17 is not None else last_n17)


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

    # Load ALL pool_v5 k=15 vectors for instantaneous sanity checks!
    with np.load(C7 / "c7_3_pool_v5.npz") as z:
        p15 = z["samp"].astype(np.float64)
    p15 = p15[np.isclose(p15[:, 0], 15.0)]

    # Load LP-open k=15 profiles
    scr = json.loads((HERE / "lp_screen_k15.json").read_text())
    open_profs = scr["k15"]["open_profiles"]
    print(f"Loaded {len(open_profs)} LP-open k=15 profiles (tau={tau:+.9f})", flush=True)

    # Build P_3(k=15) context
    ctx15 = ek.build_ctx_fast(15, V7)
    pool_A_parts, pool_b_parts = [], []
    for nm in rk15.FAMS_BASE:
        A, b, _ = ctx15["fams"][nm]
        if len(b) > 0:
            pool_A_parts.append(A); pool_b_parts.append(b)
    pool_A = np.vstack(pool_A_parts); pool_b = np.concatenate(pool_b_parts)

    # Build 40-orbit LP base matrices
    K = len(V7)
    S_sz = np.zeros((11, K), dtype=float)
    for j, sz in enumerate(V7_sz):
        S_sz[sz, j] = 1.0
    m_b = len(base["b_eq_base"])
    from scipy import sparse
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
            sum(x * x for x in p),
            sum(p[j] * p[(j + 1) % 7] for j in range(7)),
            sum(p[j] * p[(j + 2) % 7] for j in range(7)),
            sum(p[j] * p[(j + 3) % 7] for j in range(7)),
        ], dtype=float)
        dp = np.zeros(11); ds = np.zeros(11)
        for j in range(7):
            dp[p[j] + p[(j + 1) % 7]] += 1.0 / 7.0
            ds[p[j]] += 1.0 / 7.0
        return np.concatenate([base["b_eq_base"], np.zeros(8), np.zeros(8), [1.0], np.zeros(8), Lp, dp, ds])

    cuts: list[dict[str, Any]] = []
    cut_rows: list[np.ndarray] = []
    cut_rhs: list[float] = []

    def add_b3_cut(g: np.ndarray, tag: str, max_rounds: int = 3) -> dict[str, Any]:
        g_norm = g / max(1e-12, float(np.linalg.norm(g)))
        # Keep coordinate 0 = 0 for non-a_pure? Doesn't matter since n_0 = 15 fixed!
        rec, n17_sdp = solve_p3_dir(ctx15, g_norm, pool_A, pool_b, max_rounds=max_rounds)
        rhs = float(rec["RIG_UB"])
        # Sanity check against ALL 411 pool_v5 k=15 vectors!
        max_p15_v = float(np.max(p15 @ g_norm - rhs))
        assert max_p15_v <= 1e-12, f"Benders cut FAIL on pool_v5 k=15! {tag}: viol={max_p15_v}"
        row = np.zeros(40 + 3 * K, dtype=float)
        row[:40] = g_norm @ P_b3
        cut_rows.append(row)
        cut_rhs.append(rhs)
        cobj = {
            "tag": tag, "g": g_norm.tolist(), "rhs_RIG_UB": rhs,
            "max_p15_pool_viol": max_p15_v,
            "receipt": rec, "n17_sdp": n17_sdp.tolist(),
        }
        cuts.append(cobj)
        return cobj

    # Seed with the chunk12 exact t3_a0_e02 cut for a_pure!
    c12_e02 = json.loads((C12 / "test_t3a0_e02_k15.json").read_text())
    br12 = c12_e02["best_strict_rig"]
    assert br12["minZ_raw"] > 0.0 and br12["miny_raw"] > 0.0 and br12["n_proj"] == 0
    row0 = np.zeros(40 + 3 * K, dtype=float)
    row0[:40] = a_p @ P_b3
    cut_rows.append(row0)
    cut_rhs.append(float(br12["RIG_UB"]))
    cuts.append({"tag": "c12_a_pure_t3a0_e02", "g": a_p.tolist(), "rhs_RIG_UB": float(br12["RIG_UB"]), "receipt": br12})

    # Seed with key structural directions (002, 003, 012, 112, 022, 033, neg8, and (s2_avg, a1_avg, a2_avg, a3_avg)!)
    # First test just c12_a_pure + 12 Benders rounds targeting the WORST open profiles!
    # Pick 6 diverse seed profiles from open_profs
    seed_profs = [
        [0, 0, 0, 4, 3, 4, 4],
        [2, 2, 2, 2, 2, 2, 3],
        [0, 0, 4, 0, 6, 1, 4],
        [1, 3, 1, 3, 2, 2, 3],
        [0, 0, 3, 1, 6, 1, 4],
        [0, 0, 1, 3, 4, 3, 4],
    ]
    # Run Benders on the worst of these 6 + axis-avg directions first to see the exact drop!
    neg8 = np.zeros(17); neg8[[4, 5, 7, 9, 10, 12, 14, 16]] = 1.0
    # Wait: maximize -neg8 (i.e. minimize neg8) doesn't cut alone; better: optimize g = n17_lp - n17_sdp!
    def solve_lp_prof(p: list[int]) -> tuple[float, np.ndarray | None]:
        Au = sparse.csc_matrix(np.vstack([A_ub_base, np.asarray(cut_rows)]))
        bu = np.concatenate([b_ub_base, np.asarray(cut_rhs)])
        rp = linprog(cp, A_ub=Au, b_ub=bu, A_eq=A_eq, b_eq=make_be(p), bounds=(0, None), method="highs")
        if not rp.success:
            return -1e9, None
        return float(-rp.fun), (P_b3 @ rp.x[:40])

    # Run 25 Benders iterations on the 6 seed profiles!
    print("\n=== BENDERS PHASE: Separating top 6 OPEN k=15 profiles against B_3 P_3(k=15) ===", flush=True)
    for it in range(30):
        vals = []
        for p in seed_profs:
            ub, n17 = solve_lp_prof(p)
            vals.append((ub, p, n17))
        vals.sort(key=lambda x: -x[0])
        top_ub, top_p, top_n17 = vals[0]
        print(f"  iter={it:2d} cuts={len(cuts):2d} max_6={top_ub:+.6f} {top_p} "
              f"all6={[round(v[0], 4) for v in vals]}", flush=True)
        if top_ub < tau:
            print(f"  ALL 6 SEED PROFILES PRUNED < tau={tau:+.6f}!", flush=True)
            break
        # Find best separating direction g between top_n17 and the P_3 body using 1 round of P_3!
        # Alternate: pure difference from last SDP point / minimum-norm projection of top_n17 onto P_3 convex hull of n17_sdp!
        if it == 0:
            g = np.zeros(17); g[1] = 1.0  # max 002
        elif it == 1:
            g = np.zeros(17); g[2] = -1.0  # min 003
        elif it == 2:
            g = np.zeros(17); g[8] = 1.0  # max 112
        elif it == 3:
            g = -neg8  # min neg8
        elif it == 4:
            # max (002 - 003)
            g = np.zeros(17); g[1] = 1.0; g[2] = -1.0
        elif it == 5:
            # max (002 + 112)
            g = np.zeros(17); g[1] = 1.0; g[8] = 1.0
        else:
            # Find the closest point in the affine/convex hull of previously seen n17_sdp points to top_n17!
            pts = np.array([c["n17_sdp"] for c in cuts if "n17_sdp" in c], dtype=float)
            # Quick QP via scipy SLSQP? Even faster: simple Frank-Wolfe for 150 steps on ||P lam - top_n17||^2!
            lam = np.full(len(pts), 1.0 / len(pts))
            for fw in range(200):
                diff = pts.T @ lam - top_n17
                idx_b = int(np.argmin(pts @ diff))
                d_vec = pts[idx_b] - pts.T @ lam
                denom = float(d_vec @ d_vec)
                if denom <= 1e-18:
                    break
                step = min(1.0, max(0.0, float(-diff @ d_vec) / denom))
                lam *= (1.0 - step)
                lam[idx_b] += step
            closest = pts.T @ lam
            g = top_n17 - closest
            g[0] = 0.0
            if float(np.linalg.norm(g)) <= 1e-6:
                print("  LP point lies inside P_3 convex hull of sampled points! Stopping Benders.", flush=True)
                break
        cobj = add_b3_cut(g, f"benders_{it}", max_rounds=3)
        viol = float((np.array(cobj["g"]) @ top_n17) - cobj["rhs_RIG_UB"])
        print(f"    -> cut {cobj['tag']} rhs={cobj['rhs_RIG_UB']:+.5f} viol_on_top={viol:+.5f} "
              f"minZ={cobj['receipt']['minZ_raw']:+.1e} miny={cobj['receipt']['miny_raw']:+.1e} ({cobj['receipt']['solve_s']:.1f}s)", flush=True)

    # Save cuts
    (HERE / "benders_k15_cuts.json").write_text(json.dumps({
        "tau": tau, "n_cuts": len(cuts), "cuts": cuts,
        "seed_final": [{"prof": p, "ub": solve_lp_prof(p)[0]} for p in seed_profs],
        "elapsed_s": time.perf_counter() - t0,
    }, indent=2, allow_nan=False))
    print(f"\nDONE Benders phase in {time.perf_counter()-t0:.1f}s -> benders_k15_cuts.json", flush=True)


if __name__ == "__main__":
    main()
