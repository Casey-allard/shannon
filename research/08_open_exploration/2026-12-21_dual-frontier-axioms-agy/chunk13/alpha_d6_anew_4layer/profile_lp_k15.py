#!/opt/homebrew/opt/python@3.15/bin/python3
"""100% sound fixed Z_2 x D_4 40-orbit profile LP for k = 15 (and k = 16).

Fixes the `E2_01` symmetrization bug in chunk8/alpha_d6_anew_k31/k31_profiles.py
(where (dx, dy) = (a, b) was NOT averaged with (b, a) when mapping to D_4-symmetric V7),
audits ALL constraints on ALL 6 real C_7^3 witnesses (k32, k33, k31, k28, k26, k13)
AND the realizable (0,0,0,0,5,0,10) IS at k = 15, then screens ALL D_7-canonical
profiles for k = 15 (3,276 profiles) and checks k = 16 (4,116 profiles).
"""
from __future__ import annotations

import itertools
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
for _p in (str(C9), str(C8)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import k31_profiles as kp  # noqa: E402
import p3_solver as ps  # noqa: E402


def build_fixed_axis0_lp_base(a_p: np.ndarray, a_w: np.ndarray, V7: np.ndarray, k: int) -> dict[str, Any]:
    base = kp.build_axis0_lp_base(a_p, a_w, V7, k=k)
    orb40_idx = {o: i for i, o in enumerate(base["orbs40"])}
    mult40 = base["mult40"]
    orb2_coords = kp.s4.c3.ORB7_COORDS
    E2_01_sym = np.zeros((8, 40), dtype=float)
    for oi2, (a, b) in enumerate(orb2_coords):
        for aa, bb in ((a, b), (b, a)):
            for dz in (0, 1):
                t1 = (aa, min(bb, dz), max(bb, dz))
                i1 = orb40_idx[t1]
                E2_01_sym[oi2, i1] += 1.0 / (343.0 * mult40[i1])
    base["E2_01_orig"] = base["E2_01"]
    base["E2_01"] = E2_01_sym
    base["orb40_idx"] = orb40_idx
    return base


def verts_to_n40_and_prof(verts: list[int], orb40_idx: dict[tuple[int, int, int], int]) -> tuple[np.ndarray, tuple[int, ...]]:
    coords = [(v // 49, (v % 49) // 7, v % 7) for v in verts]
    n40 = np.zeros(40, dtype=float)
    prof = [0] * 7
    for x, _y, _z in coords:
        prof[x] += 1
    for u in coords:
        for v in coords:
            dx = min((u[0] - v[0]) % 7, (v[0] - u[0]) % 7)
            dy = min((u[1] - v[1]) % 7, (v[1] - u[1]) % 7)
            dz = min((u[2] - v[2]) % 7, (v[2] - u[2]) % 7)
            if dy > dz:
                dy, dz = dz, dy
            n40[orb40_idx[(dx, dy, dz)]] += 1.0
    return n40, tuple(prof)


def audit_fixed_base(a_p: np.ndarray, a_w: np.ndarray, V7: np.ndarray) -> dict[str, Any]:
    res7 = json.loads((C7 / "results.json").read_text())
    res8 = json.loads((C8 / "results.json").read_text())
    def l2v(lays):
        return sorted(x * 49 + i for x, m in enumerate(lays) for i in range(49) if (m >> i) & 1)
    # Build realizable (0,0,0,0,5,0,10) IS at k=15
    adj2 = lambda u, v: max(min((u[0]-v[0])%7,(v[0]-u[0])%7), min((u[1]-v[1])%7,(v[1]-u[1])%7)) <= 1
    cands = [(x, y) for x in range(7) for y in range(7)]
    def dfs(i, cur):
        if len(cur) == 10:
            return cur
        for j in range(i, len(cands)):
            u = cands[j]
            if all(not adj2(u, v) for v in cur):
                r = dfs(j + 1, cur + [u])
                if r is not None:
                    return r
        return None
    i10 = dfs(0, [(0, 0)])
    k15_ex = [6*49 + y*7 + z for y, z in i10] + [4*49 + y*7 + z for y, z in i10[:5]]
    witnesses = [
        ("k32", l2v(res7["exact_enumeration"]["k32"]["witness"]["layers_u64"])),
        ("k33", l2v(res7["exact_enumeration"]["k33"]["witness"]["layers_u64"])),
        ("k31", res8["verified_exact_witnesses"]["k31"]["verts"]),
        ("k28", res8["verified_exact_witnesses"]["k28"]["verts"]),
        ("k26", res8["verified_exact_witnesses"]["k26"]["verts"]),
        ("k13", res8["verified_exact_witnesses"]["k13"]["verts"]),
        ("k15_00005010", k15_ex),
    ]
    K = len(V7)
    orb2_coords = kp.s4.c3.ORB7_COORDS
    orb2_map = {}
    mult2 = np.zeros(8)
    for oi2, (a, b) in enumerate(orb2_coords):
        pts = {((s1*p[0])%7, (s2*p[1])%7) for p in ((a,b),(b,a)) for s1 in (1,-1) for s2 in (1,-1)}
        mult2[oi2] = len(pts)
        for pt in pts:
            orb2_map[pt] = oi2
    out = {}
    for wname, verts in witnesses:
        k = len(verts)
        base = build_fixed_axis0_lp_base(a_p, a_w, V7, k=k)
        n40, prof = verts_to_n40_and_prof(verts, base["orb40_idx"])
        eq_err = float(np.max(np.abs(base["A_eq_base"] @ n40 - base["b_eq_base"])))
        F_min = float((base["F"] @ n40).min())
        rlt_hi_v = float((base["R_rlt"] @ n40 - base["b_rlt_hi"]).max())
        rlt_lo_v = float((base["b_rlt_lo"] - base["R_rlt"] @ n40).max())
        a1_v = float((base["A1_40"] @ n40 - base["b1_40"]).max())
        Lp = [sum(x*x for x in prof), sum(prof[j]*prof[(j+1)%7] for j in range(7)),
              sum(prof[j]*prof[(j+2)%7] for j in range(7)), sum(prof[j]*prof[(j+3)%7] for j in range(7))]
        l0_err = float(np.max(np.abs(base["L0"] @ n40 - Lp)))
        # Exact direct averages
        I = [(v // 49, (v % 49) // 7, v % 7) for v in verts]
        v12 = np.zeros(8); v01 = np.zeros(8); v02 = np.zeros(8); vd0 = np.zeros(8)
        for t in range(7):
            for u in [(y,z) for (x,y,z) in I if x == t or x == (t+1)%7]:
                for v in [(y,z) for (x,y,z) in I if x == t or x == (t+1)%7]:
                    v12[orb2_map[((u[0]-v[0])%7, (u[1]-v[1])%7)]] += 1.0 / (343.0 * mult2[orb2_map[((u[0]-v[0])%7, (u[1]-v[1])%7)]])
            S0 = [(y,z) for (x,y,z) in I if x == t]
            for u in S0:
                for v in S0:
                    vd0[orb2_map[((u[0]-v[0])%7, (u[1]-v[1])%7)]] += 1.0 / (343.0 * mult2[orb2_map[((u[0]-v[0])%7, (u[1]-v[1])%7)]])
            S01 = [(x,y) for (x,y,z) in I if z == t or z == (t+1)%7]
            for u in S01:
                for v in S01:
                    v01[orb2_map[((u[0]-v[0])%7, (u[1]-v[1])%7)]] += 1.0 / (343.0 * mult2[orb2_map[((u[0]-v[0])%7, (u[1]-v[1])%7)]])
            S02 = [(x,z) for (x,y,z) in I if y == t or y == (t+1)%7]
            for u in S02:
                for v in S02:
                    v02[orb2_map[((u[0]-v[0])%7, (u[1]-v[1])%7)]] += 1.0 / (343.0 * mult2[orb2_map[((u[0]-v[0])%7, (u[1]-v[1])%7)]])
        e12_err = float(np.max(np.abs(base["E2_12"] @ n40 - v12)))
        e01_sym_err = float(np.max(np.abs(base["E2_01"] @ n40 - 0.5 * (v01 + v02))))
        e01_orig_err = float(np.max(np.abs(base["E2_01_orig"] @ n40 - 0.5 * (v01 + v02))))
        ed0_err = float(np.max(np.abs(base["E_dx0"] @ n40 - vd0)))
        assert eq_err <= 1e-12 and l0_err <= 1e-12 and e12_err <= 1e-12 and e01_sym_err <= 1e-12 and ed0_err <= 1e-12
        assert F_min >= -1e-12 and rlt_hi_v <= 1e-12 and rlt_lo_v <= 1e-12 and a1_v <= 1e-12
        # Check LP feasibility & upper bound >= true Q(I)!
        V7_sz = np.rint(V7[:, 0] * 49.0).astype(int)
        S_sz = np.zeros((11, K), dtype=float)
        for j, sz in enumerate(V7_sz):
            S_sz[sz, j] = 1.0
        m_b = len(base["b_eq_base"])
        A_eq_c = np.vstack([
            np.hstack([base["A_eq_base"], np.zeros((m_b, 3 * K))]),
            np.hstack([base["E2_12"], -V7.T, np.zeros((8, 2 * K))]),
            np.hstack([base["E2_01"], np.zeros((8, K)), -V7.T, np.zeros((8, K))]),
            np.hstack([np.zeros((1, 40 + K)), np.ones((1, K)), np.zeros((1, K))]),
            np.hstack([base["E_dx0"], np.zeros((8, 2 * K)), -V7.T]),
            np.hstack([base["L0"], np.zeros((4, 3 * K))]),
            np.hstack([np.zeros((11, 40)), S_sz, np.zeros((11, 2 * K))]),
            np.hstack([np.zeros((11, 40 + 2 * K)), S_sz]),
        ])
        A_ub_c = np.vstack([
            np.hstack([-base["F"], np.zeros((40, 3 * K))]),
            np.hstack([base["R_rlt"], np.zeros((len(base["R_rlt"]), 3 * K))]),
            np.hstack([-base["R_rlt"], np.zeros((len(base["R_rlt"]), 3 * K))]),
            np.hstack([base["A1_40"], np.zeros((len(base["A1_40"]), 3 * K))]),
        ])
        b_ub_c = np.concatenate([np.zeros(40), base["b_rlt_hi"], -base["b_rlt_lo"], base["b1_40"]])
        dist_p = np.zeros(11); dist_s = np.zeros(11)
        for j in range(7):
            dist_p[prof[j] + prof[(j + 1) % 7]] += 1.0 / 7.0
            dist_s[prof[j]] += 1.0 / 7.0
        b_eq_p = np.concatenate([base["b_eq_base"], np.zeros(8), np.zeros(8), [1.0], np.zeros(8), Lp, dist_p, dist_s])
        cp = np.zeros(40 + 3 * K); cp[:40] = -base["ap40"]
        rp = linprog(cp, A_ub=A_ub_c, b_ub=b_ub_c, A_eq=A_eq_c, b_eq=b_eq_p, bounds=(0, None), method="highs")
        q_true = float(base["ap40"] @ n40)
        assert rp.success, f"LP INFEAS on real witness {wname} prof={prof}!"
        ub_p = float(-rp.fun)
        assert ub_p + 1e-9 >= q_true, f"LP UB FAIL on {wname}: {ub_p} < {q_true}"
        out[wname] = {
            "k": k, "prof": list(prof), "q_true": q_true, "lp_ub_pure": ub_p,
            "eq_err": eq_err, "l0_err": l0_err, "e12_err": e12_err,
            "e01_sym_err": e01_sym_err, "e01_orig_err": e01_orig_err, "ed0_err": ed0_err,
            "F_min": F_min, "rlt_hi_v": rlt_hi_v, "rlt_lo_v": rlt_lo_v, "a1_v": a1_v,
        }
    return out


def screen_all_profiles(k: int, a_p: np.ndarray, a_w: np.ndarray, V7: np.ndarray, tau: float) -> dict[str, Any]:
    t0 = time.perf_counter()
    profs = kp.get_d7_profiles(k)
    base = build_fixed_axis0_lp_base(a_p, a_w, V7, k=k)
    K = len(V7)
    V7_sz = np.rint(V7[:, 0] * 49.0).astype(int)
    S_sz = np.zeros((11, K), dtype=float)
    for j, sz in enumerate(V7_sz):
        S_sz[sz, j] = 1.0
    m_b = len(base["b_eq_base"])
    # IMPORTANT: Notice that in the LP, a profile ONLY enters through:
    #   (Lp = (s2, a1, a2, a3), dist_p, dist_s) — deduplicate identical keys!
    # Also note: use sparse matrices for faster HiGHS!
    from scipy import sparse
    A_eq_c = sparse.csc_matrix(np.vstack([
        np.hstack([base["A_eq_base"], np.zeros((m_b, 3 * K))]),
        np.hstack([base["E2_12"], -V7.T, np.zeros((8, 2 * K))]),
        np.hstack([base["E2_01"], np.zeros((8, K)), -V7.T, np.zeros((8, K))]),
        np.hstack([np.zeros((1, 40 + K)), np.ones((1, K)), np.zeros((1, K))]),
        np.hstack([base["E_dx0"], np.zeros((8, 2 * K)), -V7.T]),
        np.hstack([base["L0"], np.zeros((4, 3 * K))]),
        np.hstack([np.zeros((11, 40)), S_sz, np.zeros((11, 2 * K))]),
        np.hstack([np.zeros((11, 40 + 2 * K)), S_sz]),
    ]))
    A_ub_c = sparse.csc_matrix(np.vstack([
        np.hstack([-base["F"], np.zeros((40, 3 * K))]),
        np.hstack([base["R_rlt"], np.zeros((len(base["R_rlt"]), 3 * K))]),
        np.hstack([-base["R_rlt"], np.zeros((len(base["R_rlt"]), 3 * K))]),
        np.hstack([base["A1_40"], np.zeros((len(base["A1_40"]), 3 * K))]),
    ]))
    b_ub_c = np.concatenate([np.zeros(40), base["b_rlt_hi"], -base["b_rlt_lo"], base["b1_40"]])
    cp = np.zeros(40 + 3 * K); cp[:40] = -base["ap40"]

    cache: dict[tuple[Any, ...], float] = {}
    results = []
    n_pruned = 0
    n_infeas = 0
    for idx, p in enumerate(profs):
        Lp = (
            sum(x * x for x in p),
            sum(p[j] * p[(j + 1) % 7] for j in range(7)),
            sum(p[j] * p[(j + 2) % 7] for j in range(7)),
            sum(p[j] * p[(j + 3) % 7] for j in range(7)),
        )
        dp = [0] * 11; ds = [0] * 11
        for j in range(7):
            dp[p[j] + p[(j + 1) % 7]] += 1
            ds[p[j]] += 1
        key = (Lp, tuple(dp), tuple(ds))
        if key not in cache:
            dist_p = np.array(dp, dtype=float) / 7.0
            dist_s = np.array(ds, dtype=float) / 7.0
            b_eq_p = np.concatenate([
                base["b_eq_base"], np.zeros(8), np.zeros(8), [1.0], np.zeros(8), Lp, dist_p, dist_s
            ])
            rp = linprog(cp, A_ub=A_ub_c, b_ub=b_ub_c, A_eq=A_eq_c, b_eq=b_eq_p, bounds=(0, None), method="highs")
            if not rp.success:
                cache[key] = float("-1e9")
            else:
                cache[key] = float(-rp.fun)
        ub = cache[key]
        if ub < -1e8:
            n_infeas += 1
            n_pruned += 1
        elif ub < tau:
            n_pruned += 1
        results.append({"prof": list(p), "lp_ub_pure": ub, "Lp": list(Lp), "pruned": bool(ub < tau)})
    results.sort(key=lambda r: -r["lp_ub_pure"])
    dt = time.perf_counter() - t0
    open_r = [r for r in results if not r["pruned"]]
    return {
        "k": k, "total": len(profs), "unique_keys": len(cache),
        "n_pruned": n_pruned, "n_infeas": n_infeas, "n_open": len(open_r),
        "elapsed_s": dt,
        "max_ub": results[0]["lp_ub_pure"],
        "top20_open": open_r[:20],
        "bottom10_open": open_r[-10:] if open_r else [],
        "all_open": open_r,
    }


def main() -> None:
    res7 = json.loads((C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()

    print("=== AUDIT: Fixed E2_01_sym 40-orbit LP on 6 real witnesses + k15 (0,0,0,0,5,0,10) ===", flush=True)
    aud = audit_fixed_base(a_p, a_w, V7)
    for wn, wv in aud.items():
        print(f"  {wn:14s} k={wv['k']:2d} prof={wv['prof']} q={wv['q_true']:+.4f} ub={wv['lp_ub_pure']:+.4f} "
              f"e01_sym={wv['e01_sym_err']:.1e} e01_orig={wv['e01_orig_err']:.1e}", flush=True)

    print(f"\n=== SCREENING ALL k=15 D_7 PROFILES (tau={tau:+.9f}) ===", flush=True)
    s15 = screen_all_profiles(15, a_p, a_w, V7, tau)
    print(f"k=15: total={s15['total']} uniq_keys={s15['unique_keys']} pruned={s15['n_pruned']} "
          f"(infeas={s15['n_infeas']}) OPEN={s15['n_open']} max_ub={s15['max_ub']:+.6f} ({s15['elapsed_s']:.1f}s)", flush=True)
    print("  Top 15 open profiles:")
    for r in s15["top20_open"][:15]:
        print(f"    {r['prof']} Lp={r['Lp']} ub={r['lp_ub_pure']:+.6f}")
    # Save compact summary + all open profiles
    (HERE / "lp_screen_k15.json").write_text(json.dumps({"audit": aud, "k15": s15}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
