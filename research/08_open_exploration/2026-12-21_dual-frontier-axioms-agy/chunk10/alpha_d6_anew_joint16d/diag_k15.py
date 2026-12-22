#!/opt/homebrew/opt/python@3.15/bin/python3
"""Diagnose exact remaining violations on k = 15 optimal moment vector z*
after P_3 + 3pt + slab-P_2 + joint16D(lay_a0, slab_a0):
  1. Unchecked 3pt families: k8_111_C (2453), k8_2clq_lo (646)
  2. Exact 2x2x7 tube and 2x1x7 strip conditioned 1D C_7 inequalities (unseen!)
  3. Exact general 17D (q_J[10], 49*e_2d[7]) on lay_a2, lay_a3, slab_a1..3
  4. Inspect active orbits n_opt, p_opt, and V7 weights!
  5. Also inspect 2-layer slab_a0 (0,1) x Z_7^2 vs 2x7x7 slabs along other cuts.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
for _p in (str(HERE), str(C9)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import joint_p2 as jp
import exp_joint16d as ej
import p3_phys_tools as pt
import p3_solver as ps
import exp_k14 as ek


def build_tube_1d_cuts(data, lin, phys):
    """Exact 1D C_7 inequalities on:
      - 2x2x7 tubes: T_{a,b} = {a,a+1} x {b,b+1} x Z_7  (a,b in 0..3)
      - 2x1x7 strips: H_{a,b} = {a,a+1} x {b} x Z_7     (a in 0..3, b in 0..3)
    For each slice t in Z_7, define y_t = sum_{(x,y) in block} x_{(x,y,t)} in {0,1}.
    Because block is a clique (K_4 or K_2), y in IS(C_7) ALWAYS!
    Therefore conditioned on x_0 = 1:
      s0 = sum_t E[y_t | x_0=1] = sum_{v in T} p(v)
      s2 = sum_t E[y_t y_{t+2} | x_0=1]
      s3 = sum_t E[y_t y_{t+3} | x_0=1]
    obeys ALL 4 exact C_7 inequalities (plus exact 1D vertex-level convex hull of 29 ISs!).
    """
    q = 7
    n_vars = data["n_vars"]
    P_inv = lin["P_inv"]
    p_inv_const = lin["p_inv_const"]
    S_map = phys["S_map"]
    s_const = phys["s_const"]
    orb3_kind = phys["orb3_kind"]
    get_o2 = phys["get_o2"]
    canon_triple = phys["canon_triple"]
    orb3_id = phys["orb3_id"]

    rows, rhs, tags = [], [], []
    ct_cache = {}
    def get_o3(u, v):
        k_ = (u, v) if u <= v else (v, u)
        res = ct_cache.get(k_)
        if res is None:
            res = orb3_id[canon_triple(u, v)]
            ct_cache[k_] = res
        return res

    blocks = []
    for a in range(4):
        for b in range(a, 4):
            blocks.append((f"tube_{a}_{b}", [(a, b), (a, (b+1)%q), ((a+1)%q, b), ((a+1)%q, (b+1)%q)]))
    for a in range(4):
        for b in range(4):
            blocks.append((f"strip_{a}_{b}", [(a, b), ((a+1)%q, b)]))

    # Also build exact 1D (q_t, s2, s3) convex hull check? First the 4 exact C_7 facets + s0 <= 3!
    # Also check: for a=0, b=0, (0,0,0) IS IN block => y_0 = 1 ALWAYS => s0 <= 3 AND 1 <= s0 <= 3 AND s0 - 2*s2 + s3 >= 0, etc.!
    # Even better: check y_1 = y_6 = 0 => s2, s3 restricted, and exact 29-vertex hull!
    # First check the 5 classic exact inequalities on every tube and strip:
    for tag, xy_blk in blocks:
        r0 = np.zeros(n_vars); c0 = 0.0
        r2 = np.zeros(n_vars); c2 = 0.0
        r3 = np.zeros(n_vars); c3 = 0.0
        for t in range(q):
            for x1, y1 in xy_blk:
                u = (x1, y1, t)
                # Skip exact edge to 0
                if max(min(x1, q-x1), min(y1, q-y1), min(t, q-t)) == 1:
                    continue
                ou = get_o2(u)
                r0 += P_inv[ou]; c0 += p_inv_const[ou]
                for d_step, (rr, cc) in ((2, (r2, c2)), (3, (r3, c3))):
                    t2 = (t + d_step) % q
                    for x2, y2 in xy_blk:
                        v = (x2, y2, t2)
                        if max(min(x2, q-x2), min(y2, q-y2), min(t2, q-t2)) == 1:
                            continue
                        oi = get_o3(u, v)
                        if orb3_kind[oi] != "edge":
                            rr += S_map[oi]
                            if d_step == 2: c2 += s_const[oi]
                            else: c3 += s_const[oi]
        # 4 exact facets of IS(C_7) in (s0, s2, s3):
        # 1) s0 - 2 s2 + s3 >= 0
        # 2) 2 s0 - s2 - 4 s3 >= 0
        # 3) 2 s0 - s2 - s3 <= 3
        # 4) s0 - s2 - s3 <= 1
        # 5) s0 <= 3  (alpha(C_7) = 3!)
        # 6) s2 >= 0, s3 >= 0
        # 7) For blocks containing (0,0), y_0 = 1 => s0 >= 1!
        rows.append(-(r0 - 2*r2 + r3)); rhs.append(c0 - 2*c2 + c3); tags.append(f"{tag}_f0")
        rows.append(-(2*r0 - r2 - 4*r3)); rhs.append(2*c0 - c2 - 4*c3); tags.append(f"{tag}_f1")
        rows.append((2*r0 - r2 - r3)); rhs.append(3.0 - (2*c0 - c2 - c3)); tags.append(f"{tag}_f2")
        rows.append((r0 - r2 - r3)); rhs.append(1.0 - (c0 - c2 - c3)); tags.append(f"{tag}_f3")
        rows.append(r0); rhs.append(3.0 - c0); tags.append(f"{tag}_s0le3")
    return np.asarray(rows), np.asarray(rhs), tags


def build_p2_on_2x2x7_and_slab_audit():
    pass


def main():
    t0 = time.perf_counter()
    res7 = json.loads((ps.C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()

    # 1. Enumerate general 17D polytope for lay_a2, lay_a3, slab_a1..3
    print("=== 1. Enumerating general 17D IS(C_7^2) (q_10, 49*e_7) ===", flush=True)
    gen17 = jp.enumerate_general_joint17()
    print(f"  gen17: n_uniq_17d={gen17['n_uniq_17d']}, n_uniq_q10={gen17['n_uniq_q10']}, s={gen17['enum_s']:.2f}", flush=True)

    # 2. Build k=15 context + FULL 12 families (including k8_111_C, k8_2clq_lo)
    print("\n=== 2. Building k=15 full context + solving joint16d (lay_a0+slab_a0) ===", flush=True)
    ctx15 = ek.build_ctx_fast(15, V7)
    full_fams = pt.build_all_3pt_cut_families(ctx15["data"], ctx15["lin"], ctx15["phys"])
    jmaps15 = jp.build_joint_maps(ctx15["data"], ctx15["lin"], ctx15["phys"])
    poly = jp.enumerate_joint_has0_and_non0(verify_no_sym=False)
    seps = {
        "has0": jp.PolytopeSeparator(poly["V14_has0"]),
        "non0": jp.PolytopeSeparator(poly["V14_non0"]),
    }

    # Build 2x2x7 tube / 2x1x7 strip cuts & audit them on k=32 witness FIRST!
    print("\n=== 3. Auditing 2x2x7 tube & 2x1x7 strip 1D C_7 cuts on k=32 witness ===", flush=True)
    lays32 = res7["exact_enumeration"]["k32"]["witness"]["layers_u64"]
    verts32 = sorted(x * 49 + i for x, m in enumerate(lays32) for i in range(49) if (m >> i) & 1)
    d32 = ps.ts.build_terwilliger_sdp_data(7, 3, 32.0 ** (1.0 / 3.0), eff_only=False, use_clique_localizer=True)
    l32 = ps.ts._build_objectives_and_linear_constraints(d32)
    ph32 = pt.build_phys_3pt_info(d32)
    z32, _, _ = pt.witness_moments(verts32, d32, ph32)
    At32, bt32, tt32 = build_tube_1d_cuts(d32, l32, ph32)
    vt32 = At32 @ z32 - bt32
    print(f"  k32 witness tube/strip max_viol = {vt32.max():+.3e} (n_rows={len(bt32)})", flush=True)
    assert vt32.max() <= 1e-10, f"tube/strip FAIL k32: {vt32.max()}"

    # Audit gen17 on k=32 witness!
    sep_g17 = jp.PolytopeSeparator(gen17["V17"])
    jm32 = jp.build_joint_maps(d32, l32, ph32)
    for nm in ("lay_a2", "lay_a3", "slab_a1", "slab_a2", "slab_a3"):
        x17 = jm32[nm]["A"] @ z32 + jm32[nm]["c"]
        vg, _, _ = sep_g17.separate(x17, eps=1e-13)
        print(f"  k32 witness gen17 {nm:8s}: viol={vg:+.3e}", flush=True)
        assert vg <= 1e-10, f"gen17 FAIL k32 {nm}: {vg}"

    # Solve k=15 with lay_a0+slab_a0 + standard p2 to get exact z*!
    print("\n=== 4. Solving k=15 joint16d (lay_a0+slab_a0) and inspecting z* ===", flush=True)
    rec15, exA, exB = ej.solve_with_joint16d(
        ctx15, "pure", a_p, V7, jmaps15, seps,
        joint_names=["lay_a0", "slab_a0"],
        p2_only_names=["lay_a1", "lay_a2", "lay_a3", "slab_a1", "slab_a2", "slab_a3"],
        max_rounds=10, eps_add=1e-4, tol=1e-7,
    )
    # Grab final z_val!
    _, z15 = ps.solve_once(ctx15, a_p, exA, exB, ruiz_iters=10, cost_scale=True, eq_enable=False, tol=1e-7)
    n15 = ctx15["M_n"] @ z15 + ctx15["c_n"]
    print("\n--- k=15 n_opt (17 B_3 orbits) ---")
    for idx_o, (o, val) in enumerate(zip(res7["orbits"], n15)):
        crd = ps.pc.s4.ORB7_3_COORDS[idx_o]
        mult_o = float(o["mult"])
        print(f"  {str(crd):11s} mult={int(mult_o):2d} a_p={o['a_pure']:+.4f}  n_opt={val:8.4f}  p={val/(mult_o*15):.4f}")

    print("\n--- Violations on k=15 z* of UNADDED families ---")
    for nm in ("k8_111_C", "k8_2clq_lo", "edge_eq"):
        A, b, _ = full_fams[nm]
        v = A @ z15 - b
        print(f"  {nm:12s}: max_viol={v.max():+.5e}  n(>1e-4)={int(np.sum(v>1e-4))}")

    At15, bt15, tt15 = build_tube_1d_cuts(ctx15["data"], ctx15["lin"], ctx15["phys"])
    vt15 = At15 @ z15 - bt15
    top_t = np.argsort(-vt15)[:10]
    print(f"  {'tube_strip':12s}: max_viol={vt15.max():+.5e}  n(>1e-4)={int(np.sum(vt15>1e-4))}")
    for i in top_t:
        if vt15[i] > 1e-4:
            print(f"     {tt15[i]:18s}: {vt15[i]:+.5e}")

    print("\n--- Violations on k=15 z* of gen17 (lay_a2, lay_a3, slab_a1..3) ---")
    for nm in ("lay_a2", "lay_a3", "slab_a1", "slab_a2", "slab_a3"):
        x17 = jmaps15[nm]["A"] @ z15 + jmaps15[nm]["c"]
        vg, _, _ = sep_g17.separate(x17, eps=1e-12)
        print(f"  gen17 {nm:8s}: max_viol={vg:+.5e}", flush=True)

    # Test k=15 WITH ALL: joint16D(has0+non0) + gen17(all 5) + k8_111_C + k8_2clq_lo + tube_strip (warm-started from exA/exB!)
    ctx15["fams"]["k8_111_C"] = full_fams["k8_111_C"]
    ctx15["fams"]["k8_2clq_lo"] = full_fams["k8_2clq_lo"]
    ctx15["fams"]["tube_strip"] = (At15, bt15, tt15)
    seps_all = dict(seps)
    seps_all["gen17"] = sep_g17
    print("\n=== 5. TEST k=15 WITH ALL: joint16D(has0+non0) + gen17(all 5) + k8_111_C + k8_2clq_lo + tube_strip ===", flush=True)
    rec15_all, _, _ = ej.solve_with_joint16d(
        ctx15, "pure", a_p, V7, jmaps15, seps_all,
        joint_names=["lay_a0", "slab_a0", "lay_a1", "lay_a2", "lay_a3", "slab_a1", "slab_a2", "slab_a3"],
        p2_only_names=[],
        fams_use=ej.FAMS_BASE + ["k8_111_C", "k8_2clq_lo", "tube_strip"],
        extra_init_A=exA, extra_init_b=exB,
        max_rounds=10, eps_add=1e-4, tol=1e-7,
    )
    print(f"  => k=15 ALL RIG={rec15_all['best_strict_rig']['RIG_UB']:+.6f} "
          f"f3={rec15_all['f3_counts']} poly={rec15_all['poly_cut_counts']}", flush=True)
    (HERE / "diag_k15.json").write_text(json.dumps({
        "k15_base_joint16d": rec15,
        "k15_all": rec15_all,
        "gen17_meta": {"n_uniq_17d": gen17["n_uniq_17d"], "n_uniq_q10": gen17["n_uniq_q10"]},
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
