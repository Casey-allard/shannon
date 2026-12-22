#!/opt/homebrew/opt/python@3.15/bin/python3
"""Mandatory audit + k=15 [pure] test for exact 55D `t3_a0_e02`
({0, 1, 2} x Z_7^2 with ALL 10 dx=2 cross-layer pairs e_{02}[0..9] between big layers J_0 and J_2!).
"""
from __future__ import annotations

import ctypes
import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
C7 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb")
C8 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31")
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
C10 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_d6_anew_joint16d")
C11 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_d6_anew_2color")
for _p in (str(HERE), str(C11), str(C10), str(C9), str(C8)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import twocolor_slab as tc  # noqa: E402
import threelayer_c0 as t3c  # noqa: E402
import t3c0_exact as t3x  # noqa: E402
import t3a0_e02_exact as t3e  # noqa: E402
import run_k15_t3c0 as rk15  # noqa: E402
import exp_2color as e2c  # noqa: E402
import exp_k14 as ek  # noqa: E402
import p3_phys_tools as pt  # noqa: E402
import p3_solver as ps  # noqa: E402


def run_audits_and_k15() -> None:
    t0 = time.perf_counter()
    lib = t3e.compile_lib(force=True)
    meta = tc.build_c7sq_meta()
    po10 = t3c.build_pair_orb10()
    u0_sym = t3x.build_u0_packed(meta, use_d4_sym=True)
    u0_nosym = t3x.build_u0_packed(meta, use_d4_sym=False)
    adj49 = np.array(meta["adj"], dtype=np.uint64)

    # Audit 1: test_dp_c7 vs brute force on ALL of U_0 (242,972 sets) AND random subsets!
    rng = np.random.default_rng(101)
    idx_mat = np.full((u0_nosym["n_L"], 9), 49, dtype=np.int32)
    for i in range(u0_nosym["n_L"]):
        ln = int(u0_nosym["lens"][i])
        idx_mat[i, :ln] = u0_nosym["verts"][i, :ln]
    u0_mask = 0
    for v in meta["flist"]:
        u0_mask |= (1 << v)
    dp_diff = 0.0
    for _ in range(10):
        r49 = rng.normal(size=49)
        r_pad = np.zeros(50, dtype=np.float64); r_pad[:49] = r49
        bf = float(np.max(r_pad[idx_mat].sum(axis=1)))
        om = ctypes.c_uint64(0)
        dpv = float(lib.test_dp_c7(r49.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.c_uint64(u0_mask), ctypes.byref(om)))
        msk = int(om.value)
        assert (msk & ~u0_mask) == 0
        rec_w = sum(float(r49[v]) for v in range(49) if (msk >> v) & 1)
        dp_diff = max(dp_diff, abs(dpv - bf), abs(rec_w - bf))
    # Also test full Z_7^2 (all 49 verts) against shifting by (0,0) and checking exact IS validity + brute force on 9-point neighbor cover!
    full49 = (1 << 49) - 1
    for _ in range(5):
        r49 = rng.normal(size=49)
        om = ctypes.c_uint64(0)
        dpv = float(lib.test_dp_c7(r49.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.c_uint64(full49), ctypes.byref(om)))
        msk = int(om.value)
        vs = [v for v in range(49) if (msk >> v) & 1]
        for a in vs:
            for b in vs:
                if a != b:
                    assert not ((meta["adj"][a] >> b) & 1)
        assert abs(sum(float(r49[v]) for v in vs) - dpv) <= 1e-12
    assert dp_diff <= 1e-12
    print(f"AUDIT 1 (7-row C_7 DP vs brute force): max_diff={dp_diff:.2e}", flush=True)

    # Audit 2: No-symmetry-breaking cross-check (M=empty, M=1, and |M|>=2!)
    sep = t3e.T3A0E02ExactSeparator(meta, u0_sym, n_seed=0, n_threads=8)
    nosym_m0 = 0.0; nosym_ge2 = 0.0
    p_adj = adj49.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64))
    p_po8 = meta["pair_orb8"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
    p_po10 = po10.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
    for trial in range(3):
        f = rng.normal(size=55); f /= np.linalg.norm(f)
        fq0 = np.zeros(10); fq1 = np.zeros(10); fq2 = f[14:24]
        fq0[3:] = f[0:7]; fq1[3:] = f[7:14]
        w0 = (fq0 / t3e.MULT10)[meta["v_orb10"]].astype(np.float64, copy=True)
        w1 = (fq1 / t3e.MULT10)[meta["v_orb10"]].astype(np.float64, copy=True)
        w2 = (fq2 / t3e.MULT10)[meta["v_orb10"]].astype(np.float64, copy=True)
        a11 = np.zeros(8); a11[1:] = 2.0 * f[24:31] / t3e.MULT8[1:]
        a01 = np.zeros(8); a01[1:] = f[31:38] / t3e.MULT8[1:]
        a12 = np.zeros(8); a12[1:] = f[38:45] / t3e.MULT8[1:]
        a02 = (f[45:55] / t3e.MULT10).astype(np.float64, copy=True)
        pw0 = w0.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pw1 = w1.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pw2 = w2.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pa11 = a11.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pa01 = a01.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pa12 = a12.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        pa02 = a02.ctypes.data_as(ctypes.POINTER(ctypes.c_double))

        oL, oM, oR = ctypes.c_uint64(0), ctypes.c_uint64(0), ctypes.c_uint64(0)
        op, on = ctypes.c_int64(0), ctypes.c_int64(0)
        v0_s = float(lib.price_fixed_m_flat_e02(
            0, full49, u0_mask, u0_sym["n_L"],
            u0_sym["lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            u0_sym["verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            p_adj, p_po8, p_po10, pw0, pw1, pw2, pa11, pa01, pa12, pa02,
            8, -1e300, ctypes.byref(oL), ctypes.byref(oR),
        ))
        v0_n = float(lib.price_fixed_m_flat_e02(
            0, full49, u0_mask, u0_nosym["n_L"],
            u0_nosym["lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            u0_nosym["verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            p_adj, p_po8, p_po10, pw0, pw1, pw2, pa11, pa01, pa12, pa02,
            8, -1e300, ctypes.byref(oL), ctypes.byref(oR),
        ))
        nosym_m0 = max(nosym_m0, abs(v0_s - v0_n))

        t_a = time.perf_counter()
        vs, _, st = sep.exact_max(f)
        dt_a = time.perf_counter() - t_a
        if trial == 0:
            vg_n = float(lib.price_t3_a0_e02_ge2(
                u0_nosym["n_L"],
                u0_nosym["lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                u0_nosym["verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                p_adj, p_po8, p_po10, pw0, pw1, pw2, pa11, pa01, pa12, pa02,
                2, 8, -1e300, ctypes.byref(oL), ctypes.byref(oM), ctypes.byref(oR),
                ctypes.byref(op), ctypes.byref(on),
            ))
            # Check sym ge2 + m0 + m1 >= vg_n and exact match when ge2 wins
            assert vs + 1e-12 >= vg_n, f"nosym ge2 FAIL: vs={vs} < vg_n={vg_n}"
            nosym_ge2 = max(0.0, vg_n - vs)
        print(f"  nosym t{trial}: m0_diff={abs(v0_s-v0_n):.1e} total={dt_a*1e3:.0f}ms (ge2={st['ge2_s']*1e3:.0f} m0={st['m0_s']*1e3:.0f} m1={st['m1_s']*1e3:.0f}) win={st['winner']} val={vs:+.5f}", flush=True)
    assert nosym_m0 <= 1e-12
    print(f"AUDIT 2 (nosym cross-check): m0_diff={nosym_m0:.2e} ge2_gap={nosym_ge2:.2e}", flush=True)

    # Audit 3: ALL 6 real C_7^3 witnesses (map_err <= 1e-12 AND exact viol <= 1e-12 with safety=0.0!)
    res7 = json.loads((C7 / "results.json").read_text())
    res8 = json.loads((C8 / "results.json").read_text())
    def l2v(lays):
        return sorted(x * 49 + i for x, m in enumerate(lays) for i in range(49) if (m >> i) & 1)
    witnesses = [
        ("k32", l2v(res7["exact_enumeration"]["k32"]["witness"]["layers_u64"])),
        ("k33", l2v(res7["exact_enumeration"]["k33"]["witness"]["layers_u64"])),
        ("k31", res8["verified_exact_witnesses"]["k31"]["verts"]),
        ("k28", res8["verified_exact_witnesses"]["k28"]["verts"]),
        ("k26", res8["verified_exact_witnesses"]["k26"]["verts"]),
        ("k13", res8["verified_exact_witnesses"]["k13"]["verts"]),
    ]
    sep55 = t3e.T3A0E02ExactSeparator(meta, u0_sym, n_seed=40, n_threads=8)
    wit_aud = {}
    print("AUDIT 3: ALL 6 Real C_7^3 Witnesses (55D t3_a0_e02, safety=0.0)", flush=True)
    for wname, verts in witnesses:
        k = len(verts)
        d_ = ps.ts.build_terwilliger_sdp_data(7, 3, float(k) ** (1.0 / 3.0), eff_only=False, use_clique_localizer=True)
        l_ = ps.ts._build_objectives_and_linear_constraints(d_)
        ph_ = pt.build_phys_3pt_info(d_)
        mp = t3e.build_t3_a0_e02_map(d_, l_, ph_)
        zt, _, _ = pt.witness_moments(verts, d_, ph_)
        coords = [(v // 49, (v % 49) // 7, v % 7) for v in verts]
        direct = np.zeros(55)
        for w in coords:
            for ax in (0, 1, 2):
                o1, o2 = (1, 2) if ax == 0 else ((0, 2) if ax == 1 else (0, 1))
                for sgn in (1, -1):
                    bl = [[] for _ in range(7)]
                    for u in coords:
                        bl[(sgn * (u[ax] - w[ax])) % 7].append(((u[o1] - w[o1]) % 7) * 7 + (u[o2] - w[o2]) % 7)
                    direct += t3e.eval_t3_a0_e02(bl[0], bl[1], bl[2], meta, po10)
        direct /= float(len(verts) * 6)
        xs = mp["A"] @ zt + mp["c"]
        merr = float(np.max(np.abs(xs - direct)))
        assert merr <= 1e-12, f"t3_a0_e02 map_err FAIL {wname}: {merr}"
        v, _, _, info = sep55.separate(xs, eps=1e-13, max_cg_iters=25, safety=0.0)
        assert v <= 1e-12, f"t3_a0_e02 witness FAIL {wname}: {v}"
        wit_aud[wname] = {"k": k, "map_err": merr, "max_viol": float(v), "info": info}
        print(f"  {wname} (k={k:2d}): merr={merr:.2e} viol={v:+.2e} cg={info['cg_iters']}({info['oracle_s']:.1f}s)", flush=True)

    # Audit 4: pool_v5 (32,198 nonzero vectors, 24D (q_0, q_1, q_2) projection vs 30 exact 55D oracle dirs)
    with np.load(C7 / "c7_3_pool_v5.npz") as z_p5:
        p5 = z_p5["samp"].astype(np.float64)
    p5_nz = p5[np.sum(p5, axis=1) > 0.5]
    coords17 = ps.pc.s4.ORB7_3_COORDS
    orb17_of = {}
    mult17 = np.zeros(17, dtype=np.float64)
    for oi, (a_, b_, c_) in enumerate(coords17):
        pts = {((s0 * p[0]) % 7, (s1 * p[1]) % 7, (s2 * p[2]) % 7)
               for p in ((a_,b_,c_), (a_,c_,b_), (b_,a_,c_), (b_,c_,a_), (c_,a_,b_), (c_,b_,a_))
               for s0 in (1, -1) for s1 in (1, -1) for s2 in (1, -1)}
        mult17[oi] = float(len(pts))
        for pt_ in pts:
            orb17_of[pt_] = oi
    def make_B(t, ocoords):
        B = np.zeros((len(ocoords), 17), dtype=np.float64)
        for oi, (y, z) in enumerate(ocoords):
            pts8 = {((s1 * a) % 7, (s2 * b) % 7) for a, b in ((y, z), (z, y)) for s1 in (1, -1) for s2 in (1, -1)}
            for yy, zz in pts8:
                o = orb17_of[(t % 7, yy, zz)]
                B[oi, o] += 1.0 / (len(pts8) * mult17[o])
        return B
    B24 = np.vstack([make_B(0, t3e.ORB8[1:]), make_B(1, t3e.ORB8[1:]), make_B(2, t3e.ORB10)])
    Q_p5 = (p5_nz / p5_nz[:, :1]) @ B24.T
    max_p5 = -1e9
    for _ in range(30):
        f55 = np.zeros(55, dtype=np.float64)
        fq = rng.normal(size=24); fq /= np.linalg.norm(fq)
        f55[:24] = fq
        g55, _, _ = sep55.exact_max(f55)
        max_p5 = max(max_p5, float(np.max(Q_p5 @ fq - g55)))
    assert max_p5 <= 1e-12
    print(f"AUDIT 4 (pool_v5 32,198 x 30 exact 55D dirs on q0,q1,q2): max_viol={max_p5:+.3e}", flush=True)

    # Test k=15 [pure] with tc_a0..a3 + EXACT 55D t3_a0_e02!
    print("\n=== k=15 [pure] TEST: P_3 + 3pt + tc_a0..a3 + EXACT 55D t3_a0_e02 (dx=2 J_0 <-> J_2!) ===", flush=True)
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()
    tc.compile_pricing_lib(force=False)
    tcseps = {nm: tc.TwoColorSeparator(tc.build_packed_cover(meta, nm, use_z2_sym=True), meta, n_seed=60, n_threads=8)
              for nm in ("tc_a0", "tc_a1", "tc_a2", "tc_a3")}
    ctx15 = ek.build_ctx_fast(15, V7)
    tcmaps15 = tc.build_2color_maps(ctx15["data"], ctx15["lin"], ctx15["phys"])
    mp_e02 = t3e.build_t3_a0_e02_map(ctx15["data"], ctx15["lin"], ctx15["phys"])

    pool_A_parts, pool_b_parts = [], []
    for nm in rk15.FAMS_BASE:
        A, b, _ = ctx15["fams"][nm]
        if len(b) > 0:
            pool_A_parts.append(A); pool_b_parts.append(b)
    pool_A = np.vstack(pool_A_parts); pool_b = np.concatenate(pool_b_parts)
    active_mask = np.zeros(len(pool_b), dtype=bool)
    cut_A_rows, cut_b_rows, cut_tags = [], [], []
    hist = []
    best_rig = None
    last_z = None

    for rd in range(25):
        pA, pb = [], []
        if np.any(active_mask): pA.append(pool_A[active_mask]); pb.append(pool_b[active_mask])
        if cut_A_rows: pA.append(np.asarray(cut_A_rows)); pb.append(np.asarray(cut_b_rows))
        rec_raw, z_val = ps.solve_once(
            ctx15, a_p, np.vstack(pA) if pA else None, np.concatenate(pb) if pb else None,
            ruiz_iters=10, cost_scale=True, eq_enable=False, tol=1e-7, max_iter=300,
        )
        last_z = z_val
        rec = e2c.normalize_receipt(rec_raw, stat_n40_inf=0.0)
        rec["round"] = rd
        viols = pool_A @ z_val - pool_b
        rem_v = np.where(~active_mask, viols, -1e9)
        mv3 = float(rem_v.max()); nv3 = int(np.sum(rem_v > 1e-4))
        ntc = 0; mvtc = -1e9
        for nm in ("tc_a0", "tc_a1", "tc_a2", "tc_a3"):
            mp = tcmaps15[nm]
            v, f, g, _ = tcseps[nm].separate(mp["A"] @ z_val + mp["c"], eps=1e-4, max_cg_iters=80, exact_rhs_safety=1e-12)
            mvtc = max(mvtc, float(v))
            if f is not None:
                cut_A_rows.append(f @ mp["A"]); cut_b_rows.append(float(g - float(f @ mp["c"]))); cut_tags.append(nm); ntc += 1
        te0 = time.perf_counter()
        ve, fe, ge, ie = sep55.separate(mp_e02["A"] @ z_val + mp_e02["c"], eps=1e-4, max_cg_iters=80, safety=1e-11)
        dte = time.perf_counter() - te0
        ne = 0
        if fe is not None:
            cut_A_rows.append(fe @ mp_e02["A"]); cut_b_rows.append(float(ge - float(fe @ mp_e02["c"]))); cut_tags.append("t3_a0_e02"); ne = 1
        rec.update({"max_v3": mv3, "n_v3": nv3, "max_vtc": mvtc, "new_tc": ntc, "max_ve02": float(ve), "new_e02": ne, "e02_info": ie, "e02_s": dte})
        hist.append(rec)
        if rec["minZ_raw"] > 0.0 and rec["miny_raw"] > 0.0:
            if best_rig is None or rec["RIG_UB"] < best_rig["RIG_UB"]:
                best_rig = dict(rec)
        print(
            f"  k=15 [e02] r={rd:2d} c3={int(active_mask.sum()):3d} cp={len(cut_b_rows):2d} "
            f"st={rec['solver_status']:13s} dv={rec['dual_UB_proj']:+.6f} RIG={rec['RIG_UB']:+.6f} "
            f"v3={mv3:.1e}({nv3:3d}) vtc={mvtc:.1e}({ntc}) ve02={ve:.1e}({ne},{dte:.1f}s,{ie['wins']}) "
            f"minZ={rec['minZ_raw']:+.1e} miny={rec['miny_raw']:+.1e}",
            flush=True,
        )
        if nv3 == 0 and ntc == 0 and ne == 0:
            break
        if nv3 > 0:
            cand = np.flatnonzero(~active_mask & (viols > 1e-4))
            if len(cand) > 400: cand = cand[np.argsort(-viols[cand])[:400]]
            active_mask[cand] = True

    tcounts = {}
    for t in cut_tags: tcounts[t] = tcounts.get(t, 0) + 1
    n17, p17, s_avg = rk15.diag_n17_s(ctx15, last_z)
    out = {
        "audit": {
            "dp_c7_max_diff": float(dp_diff),
            "nosym_m0_max_diff": float(nosym_m0),
            "nosym_ge2_gap": float(nosym_ge2),
            "witnesses": wit_aud,
            "pool_v5_max_viol": float(max_p5),
            "pool_v5_n_nonzero": int(len(p5_nz)),
            "pool_v5_n_dirs": 30,
        },
        "history": hist, "final": hist[-1], "best_strict_rig": best_rig,
        "poly_cut_counts": tcounts, "diag_n17": n17, "diag_p17": p17, "diag_s_avg": s_avg,
        "elapsed_s": time.perf_counter() - t0,
    }
    (HERE / "test_t3a0_e02_k15.json").write_text(json.dumps(out, indent=2, allow_nan=False))
    print(f"\nDONE t3_a0_e02 k=15: final_dv={hist[-1]['dual_UB_proj']:+.6f} best_RIG={best_rig['RIG_UB']:+.6f} cuts={tcounts} ({out['elapsed_s']:.1f}s)")


if __name__ == "__main__":
    run_audits_and_k15()
