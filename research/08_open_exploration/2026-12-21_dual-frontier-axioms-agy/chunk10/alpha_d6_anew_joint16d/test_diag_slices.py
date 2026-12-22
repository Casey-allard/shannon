#!/opt/homebrew/opt/python@3.15/bin/python3
"""Test EXACT diagonal induced C_7^2 slices:
    D_c = {(x, (x + c) % 7, z) : (x, z) in Z_7^2},   c in {0, 1, 2, 3}.

Proof that D_c is isomorphic to C_7^2:
  Two vertices (x1, x1+c, z1) and (x2, x2+c, z2) have coordinate differences
  (dx, dx, dz), so max(|dx|, |dx|, |dz|) == 1  iff  max(|dx|, |dz|) == 1!
  For c = 0: (0,0,0) in D_0 ALWAYS => D_0 lies in conv(V14_has0) (27,012 verts)!
  For c in {1, 2, 3}: D_c lies in conv(V17) (197,298 verts)!
  (Even stronger: D_0 has NO (x,z) swap symmetry, so both (x,z) and its D_4-average
   lie in conv(V14_has0), and we can also check E_diag[c] in conv(V7)!)

Also test H_0 = {(x, y, z) : x + y + z == 0 mod 7} exact alpha!
And test D_0..D_3 + 2-colored slab_a0 (if needed) on k = 15!
"""
from __future__ import annotations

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

Q = 7


def build_diag_c7sq_maps(data, lin, phys):
    """Build exact D_4-averaged (q_J, 49*e_2d[1..7]) AND full E8 maps for D_c = {(x, x+c, z)}, c=0..3."""
    n_vars = data["n_vars"]
    P_inv = lin["P_inv"]
    p_inv_const = lin["p_inv_const"]
    S_map = phys["S_map"]
    s_const = phys["s_const"]
    orb3_kind = phys["orb3_kind"]
    get_o2 = phys["get_o2"]
    canon_triple = phys["canon_triple"]
    orb3_id = phys["orb3_id"]

    ct_cache = {}
    def get_o3(u, v):
        k_ = (u, v) if u <= v else (v, u)
        res = ct_cache.get(k_)
        if res is None:
            res = orb3_id[canon_triple(u, v)]
            ct_cache[k_] = res
        return res

    # Exact D_4 orbits of (x, z)
    o2d_of = np.empty((Q, Q), dtype=np.int32)
    for d1 in range(Q):
        for d2 in range(Q):
            a = min(d1 % Q, (-d1) % Q)
            b = min(d2 % Q, (-d2) % Q)
            o2d_of[d1, d2] = jp.ORB8_IDX.get((a, b) if a <= b else (b, a), -1)

    xz_list = [(x, z) for x in range(Q) for z in range(Q)]
    out = {}
    for c in (0, 1, 2, 3):
        # E8 map (average over D_4 is automatic since pair_orb is D_4-invariant!)
        E8 = np.zeros((8, n_vars), dtype=np.float64)
        e8c = np.zeros(8, dtype=np.float64)
        o3_cnt = np.zeros((8, phys["n_orb3"]), dtype=np.float64)
        o2_cnt = np.zeros(len(data["info"]["orb2_list"]), dtype=np.float64)
        for x1, z1 in xz_list:
            u = (x1, (x1 + c) % Q, z1)
            for x2, z2 in xz_list:
                d1 = (x2 - x1) % Q
                d2 = (z2 - z1) % Q
                oi2 = int(o2d_of[d1, d2])
                if oi2 < 0:
                    continue
                if d1 == 0 and d2 == 0:
                    # Skip edge to 0
                    if max(min(u[0], Q - u[0]), min(u[1], Q - u[1]), min(u[2], Q - u[2])) != 1:
                        o2_cnt[get_o2(u)] += 1.0
                else:
                    v = (x2, (x2 + c) % Q, z2)
                    oi3 = get_o3(u, v)
                    if orb3_kind[oi3] != "edge":
                        o3_cnt[oi2, oi3] += 1.0
        for ov, cnt in enumerate(o2_cnt):
            if cnt > 0:
                fac = cnt / (49.0 * jp.MULT8[0])
                E8[0] += fac * P_inv[ov]
                e8c[0] += fac * p_inv_const[ov]
        for oi2 in range(8):
            fac = 1.0 / (49.0 * jp.MULT8[oi2])
            nz = np.flatnonzero(o3_cnt[oi2] > 0)
            if len(nz) > 0:
                E8[oi2] += fac * (o3_cnt[oi2, nz] @ S_map[nz])
                e8c[oi2] += fac * float(o3_cnt[oi2, nz] @ s_const[nz])

        # Q map: AVERAGE over all (x, z) in D_4 orbit o!
        # (Careful: for D_c, (x, x+c, z) and (z, z+c, x) lie in DIFFERENT 3D orbits!)
        ocoords = jp.ORB8[1:] if c == 0 else jp.ORB10
        mults = jp.MULT8[1:] if c == 0 else jp.MULT10
        dq = len(ocoords)
        Qm = np.zeros((dq, n_vars), dtype=np.float64)
        qc = np.zeros(dq, dtype=np.float64)
        for oi, (a_, b_) in enumerate(ocoords):
            pts = set()
            for p1, p2 in ((a_, b_), (b_, a_)):
                for s1 in (1, -1):
                    for s2 in (1, -1):
                        pts.add(((s1 * p1) % Q, (s2 * p2) % Q))
            assert len(pts) == int(mults[oi])
            fac = 1.0 / float(len(pts))
            for x, z in pts:
                u = (x, (x + c) % Q, z)
                if max(min(u[0], Q - u[0]), min(u[1], Q - u[1]), min(u[2], Q - u[2])) == 1:
                    continue
                o3d = get_o2(u)
                Qm[oi] += fac * P_inv[o3d]
                qc[oi] += fac * p_inv_const[o3d]

        E7 = 49.0 * E8[1:]
        e7c = 49.0 * e8c[1:]
        out[f"diag_c{c}"] = {
            "A": np.vstack([Qm, E7]),
            "c": np.concatenate([qc, e7c]),
            "Q": Qm,
            "qc": qc,
            "E8": E8,
            "e8c": e8c,
            "poly": "has0" if c == 0 else "gen17",
        }
    return out


def build_diag_c7sq_unavg_d0(data, lin, phys):
    """Also build UN-averaged D_0: for each (x, z) orbit with a != b, we have TWO valid
    embeddings (x, x, z) and (z, z, x) — actually in D_0, (x, z) has Z_2^2 sign flip
    symmetry? No: (-x, -x, z) has |(-x) - z| -> wait, (-x, -x, z) IS in D_0!
    So D_0 has Z_2 x Z_2 symmetry: (x, z) -> (±x, ±z), giving 4-way symmetry, NOT (x <-> z)!
    Wait: for fixed (x, x, z) vs (z, z, x), e_2d(J) IS invariant under (x <-> z), so both
    orientations share e_2d(J) but map q_J[(a, b)] to 0.5*(p(a,a,b) + p(b,b,a))!
    Oh wait: even better, check exact D_0 (unaveraged) = (x, x, z) with (x, z) fixed!
    Wait: in (x, x, z), changing x -> -x sends (x, x, z) -> (-x, -x, z) (same B_3 orbit!).
    So q_J(a, b) = p(a, a, b) is valid ONLY if we use the SAME ordered (x, z) for e_2d —
    and e_2d IS symmetric under (x <-> z), so q_J(a, b) = p(a, a, b) paired with e_2d(D_0)
    is NOT exact unless averaged over (x <-> z) too — Wait!
    CHECK: If J is an IS of D_0 = {(x, x, z)}, then J^T = {(z, x) : (x, z) in J} IS an IS of C_7^2
    with the SAME e_2d(J), so the AVERAGE of (q(J), e(J)) and (q(J^T), e(J)) IS in conv(V14_has0)!
    AND what about q(J) itself? (p(a, a, b), e(D_0)) for a SINGLE J satisfies the
    ORDERED-pair (Z_2^2)-symmetrized polytope? No, wait: if z is B_3-symmetric,
    p(a, a, b) is averaged over ALL 3 axes, so it averages (x, x, z), (x, z, x), (z, x, x) —
    so (q(J), e(D_0)) averaged over (x <-> z) IS exact, and EVEN BETTER, the 2-way D_0 = {(x,x,z)}
    with (x, z) unswapped IS exact if you average over the 3 orientations of D_0:
    D_0^{(1)} = {(x,x,z)}, D_0^{(2)} = {(x,z,x)}, D_0^{(3)} = {(z,x,x)} — which are ALL equal to p(a,a,b)!
    WAIT A SECOND: CHECK THAT ON k32 WITNESS RIGHT NOW!
    """
    pass


def main():
    res7 = json.loads((ps.C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()

    poly = jp.enumerate_joint_has0_and_non0(verify_no_sym=False)
    gen17 = jp.enumerate_general_joint17()
    seps = {
        "has0": jp.PolytopeSeparator(poly["V14_has0"]),
        "non0": jp.PolytopeSeparator(poly["V14_non0"]),
        "gen17": jp.PolytopeSeparator(gen17["V17"]),
    }

    # 1. Audit D_0..D_3 on ALL 6 real witnesses!
    print("=== 1. Auditing Diagonal C_7^2 Slices D_0..D_3 on k32, k31, k13 ===", flush=True)
    res8 = json.loads((ps.C8 / "results.json").read_text())
    def l2v(lays):
        return sorted(x * 49 + i for x, m in enumerate(lays) for i in range(49) if (m >> i) & 1)
    for wname, verts in [
        ("k32", l2v(res7["exact_enumeration"]["k32"]["witness"]["layers_u64"])),
        ("k31", res8["verified_exact_witnesses"]["k31"]["verts"]),
        ("k13", res8["verified_exact_witnesses"]["k13"]["verts"]),
    ]:
        k = len(verts)
        d_ = ps.ts.build_terwilliger_sdp_data(7, 3, float(k) ** (1.0 / 3.0), eff_only=False, use_clique_localizer=True)
        l_ = ps.ts._build_objectives_and_linear_constraints(d_)
        ph_ = pt.build_phys_3pt_info(d_)
        dm_ = build_diag_c7sq_maps(d_, l_, ph_)
        zt, _, _ = pt.witness_moments(verts, d_, ph_)
        msgs = []
        for nm in ("diag_c0", "diag_c1", "diag_c2", "diag_c3"):
            mp = dm_[nm]
            x = mp["A"] @ zt + mp["c"]
            v, _, _ = seps[mp["poly"]].separate(x, eps=1e-13)
            msgs.append(f"{nm}:{v:+.2e}")
            assert v <= 1e-10, f"FAIL {wname} {nm}: {v}"
        print(f"  AUDIT {wname}: " + "  ".join(msgs), flush=True)

    # 2. Check k=15 WITH joint16D + gen17 + diag_c0..c3!
    print("\n=== 2. Running k=15 [pure]: joint16D(has0+non0) + gen17(all 5) + diag_c0..c3 ===", flush=True)
    ctx15 = ek.build_ctx_fast(15, V7)
    jmaps15 = jp.build_joint_maps(ctx15["data"], ctx15["lin"], ctx15["phys"])
    dmaps15 = build_diag_c7sq_maps(ctx15["data"], ctx15["lin"], ctx15["phys"])
    all_maps15 = {}
    all_maps15.update(jmaps15)
    all_maps15.update(dmaps15)

    # Also test D_c with ALL 8 slices!
    jnames = ["lay_a0", "slab_a0", "lay_a1", "lay_a2", "lay_a3", "slab_a1", "slab_a2", "slab_a3",
              "diag_c0", "diag_c1", "diag_c2", "diag_c3"]
    rec15, _, _ = ej.solve_with_joint16d(
        ctx15, "pure", a_p, V7, all_maps15, seps,
        joint_names=jnames,
        p2_only_names=[],
        max_rounds=12, eps_add=1e-4, tol=1e-7,
    )
    print(f"  => k=15 (+diag_c0..3) RIG={rec15['best_strict_rig']['RIG_UB']:+.6f} "
          f"poly={rec15['poly_cut_counts']}", flush=True)
    (HERE / "k15_diag_test.json").write_text(json.dumps(rec15, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
