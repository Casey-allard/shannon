#!/opt/homebrew/opt/python@3.15/bin/python3
"""Conditioned 2-layer slab P_2(C_7^2) convex-hull separation cuts for P_3(C_7^3).

For every independent set I of size k in C_7^3, every vertex w in I, every axis
ax in {0, 1, 2}, and every 2-layer slab S_{ax, a} = {v : v[ax] in {a, a+1}}
(a in {0, 1, 2, 3}), the projection J_{w, ax, a} of (I - w) cap S_{ax, a}
onto the remaining two axes is an independent set of C_7^2!

Therefore, averaged over w in I, B_3 symmetries, and axes ax:
    e_2d^(a) := (1 / 49) * avg_ax sum_{y,z} sum_{t1,t2 in {a,a+1}} s(0, u, v)
lies in conv(V7) = P_2(C_7^2)!
(At delta = (0,0), sum_{t1=t2} s(0, u, u) = sum_{u in S_{ax,a}} p(u).)

Even stronger: for a single layer L_{ax, a} = {v : v[ax] == a} (a in {0, 1, 2, 3}),
the projection onto the remaining two axes is ALSO in conv(V7)!
Both maps are exact linear functions E_slab[a] @ z + c_slab[a] in R^8!

Separating any point e not in conv(V7) solves a tiny 9-variable LP:
    max f^T e - g  s.t.  V7 @ f <= g,  -1 <= f <= 1,  -10 <= g <= 10,
returning a 100% sound valid linear inequality (f^T E_slab[a]) @ z <= g - f^T c_slab[a]!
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
sys.path.insert(0, str(HERE))
import p3_phys_tools as pt  # noqa: E402
import p3_solver as ps  # noqa: E402


def build_conditioned_e2d_maps(data: dict[str, Any], lin: dict[str, Any], phys: dict[str, Any]) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Build exact 8 x n_vars linear maps (E, c) for:
      - `slab_a0`..`slab_a3`: 2-layer slab S_a = {a, a+1} x Z_7^2 conditioned on x_0 = 1
      - `lay_a0`..`lay_a3`:   1-layer slice L_a = {a} x Z_7^2 conditioned on x_0 = 1
    Note: averaged over all 3 axes (symmetric under B_3!).
    Check normalization:
      For J subset Z_7^2, V7[j, oi2] = (# ordered pairs in J^2 with delta in orb2_2d[oi2]) / (49 * mult2d[oi2]).
      At oi2 = 0 (0,0), mult2d = 1, so V7[j, 0] = |J| / 49.
      For slab S_a: each ordered pair (u, v) in (I_w cap S_a)^2 has u_ax, v_ax in {a, a+1}.
      Summing over 3 axes and dividing by 3 gives the B_3-averaged exact e_2d(J)!
    """
    q = data["q"]
    N = data["N"]
    n_vars = data["n_vars"]
    V = data["info"]["V"]
    P_inv = lin["P_inv"]
    p_inv_const = lin["p_inv_const"]
    S_map = phys["S_map"]
    s_const = phys["s_const"]
    orb3_kind = phys["orb3_kind"]
    get_o2 = phys["get_o2"]
    canon_triple = phys["canon_triple"]
    orb3_id = phys["orb3_id"]

    # Exact 2D orbits matching s4.c3.ORB7_COORDS!
    orb2d_coords = ps.pc.s4.c3.ORB7_COORDS
    orb2d_idx = {c: i for i, c in enumerate(orb2d_coords)}
    mult2d = np.array([float(m) for m in ps.pc.s4.c3.ORB7_MULT], dtype=np.float64)

    def get_o2d(d1: int, d2: int) -> int:
        a = min(d1 % q, (-d1) % q)
        b = min(d2 % q, (-d2) % q)
        return orb2d_idx.get((a, b) if a <= b else (b, a), -1)

    # Use ONLY axis 0 by B_3 invariance of z!
    # Wait: verify! If z is B_3-invariant, s(0, u, v) is ALREADY symmetric across all 3 axes,
    # so axis 0 gives the EXACT average over all 3 axes!
    # Still, we can accumulate using canonical (t1, t2) in layer-pairs and (d1, d2) in Z_7^2!
    # Wait: for any fixed (t1, t2) in Z_7^2, and any (d1, d2) in Z_7^2:
    #   sum_{y, z in Z_7^2} s(0, (t1, y, z), (t2, y+d1, z+d2))
    # For t1 == t2 and (d1, d2) == (0, 0): s(0, u, u) = p(u)!
    # Precompute map (t1, t2, d1, d2) -> avg over (y, z) of orbit counts:
    # Wait: 49 * (49 * 4) = 9,604 calls for one slab — OR even faster:
    # Group by 2D orbit of (y, z)? No, (y+d1, z+d2) breaks origin, so use (y, z) in Z_7^2 (49 pairs)!
    # Note: to keep build time < 1s, cache canon_triple!
    # Better yet: notice there are only 4 distinct (t1, t2) pairs per slab: (a,a), (a+1,a+1), (a,a+1), (a+1,a).
    # And by (y, z) -> (-y, -z) / (y <-> z) D_4 symmetry, only 10 (y, z) reps — still 49 is super fast if we
    # group using numpy! Wait: 20 u's only? No, t1 in {0..6}.
    maps: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    o2d_of_yz = np.empty((q, q), dtype=np.int32)
    for d1 in range(q):
        for d2 in range(q):
            o2d_of_yz[d1, d2] = get_o2d(d1, d2)

    # Precompute (t1, t2, o2d) -> dict of orb3 counts! Wait: for a SINGLE pair (t1, t2),
    # iterate over ALL (u_yz, v_yz) in Z_7^2 x Z_7^2 (49*49 = 2,401 pairs!).
    # Wait: for t1 == a, t2 == a: that's 2,401 pairs; cache canon_triple by sorted canonical?
    # There are only 10 canonical (t1, t2) up to neg/swap: (a, a) for a in 0..3, (a, a+1) for a in 0..3!
    # Total = 8 pairs * 2,401 = 19,208 pairs -> ~0.1s!
    yz_list = [(y, z) for y in range(q) for z in range(q)]

    def pair_layer_map(t1: int, t2: int) -> tuple[np.ndarray, np.ndarray]:
        E = np.zeros((8, n_vars), dtype=np.float64)
        c = np.zeros(8, dtype=np.float64)
        # Count orb3 (or orb2 if t1==t2 and d1==d2==0) for each oi2 in 0..7
        o3_cnt = np.zeros((8, phys["n_orb3"]), dtype=np.float64)
        o2_cnt = np.zeros(len(data["info"]["orb2_list"]), dtype=np.float64)
        for y1, z1 in yz_list:
            u = (t1, y1, z1)
            for y2, z2 in yz_list:
                d1 = (y2 - y1) % q
                d2 = (z2 - z1) % q
                oi2 = int(o2d_of_yz[d1, d2])
                if oi2 < 0:
                    continue
                if t1 == t2 and d1 == 0 and d2 == 0:
                    o2_cnt[get_o2(u)] += 1.0
                else:
                    v = (t2, y2, z2)
                    oi3 = orb3_id[canon_triple(u, v)]
                    if orb3_kind[oi3] != "edge":
                        o3_cnt[oi2, oi3] += 1.0
        # Combine via matmul!
        for ov, cnt in enumerate(o2_cnt):
            if cnt > 0:
                fac = cnt / (49.0 * mult2d[0])
                E[0] += fac * P_inv[ov]
                c[0] += fac * p_inv_const[ov]
        for oi2 in range(8):
            fac = 1.0 / (49.0 * mult2d[oi2])
            nz = np.flatnonzero(o3_cnt[oi2] > 0)
            if len(nz) > 0:
                E[oi2] += fac * (o3_cnt[oi2, nz] @ S_map[nz])
                c[oi2] += fac * float(o3_cnt[oi2, nz] @ s_const[nz])
        return E, c

    # Build the 4 single-layer maps and 4 cross-layer maps (using symmetry t -> -t mod 7!)
    lay_cache = {}
    for a in (0, 1, 2, 3):
        lay_cache[a] = pair_layer_map(a, a)
    lay_cache[4] = lay_cache[3]  # -4 mod 7 == 3!

    cross_cache = {}
    for a in (0, 1, 2, 3):
        cross_cache[a] = pair_layer_map(a, (a + 1) % q)

    for a in (0, 1, 2, 3):
        maps[f"lay_a{a}"] = lay_cache[a]
        E_s = lay_cache[a][0] + lay_cache[a + 1][0] + 2.0 * cross_cache[a][0]
        c_s = lay_cache[a][1] + lay_cache[a + 1][1] + 2.0 * cross_cache[a][1]
        maps[f"slab_a{a}"] = (E_s, c_s)
    return maps


def separate_conv_v7(e: np.ndarray, V7: np.ndarray, eps: float = 1e-4) -> tuple[float, np.ndarray | None, float]:
    """Solve separating hyperplane LP:
        max f^T e - g  s.t.  V7 @ f <= g,  -1 <= f <= 1,  -10 <= g <= 10.
    Returns (violation, f, g). If violation <= eps, point is inside conv(V7) (to eps).
    """
    c_obj = np.concatenate([-e, [1.0]])  # minimize -f^T e + g
    A_ub = np.hstack([V7, -np.ones((len(V7), 1))])
    b_ub = np.zeros(len(V7))
    bounds = [(-1.0, 1.0)] * 8 + [(-10.0, 10.0)]
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if not res.success:
        return 0.0, None, 0.0
    viol = float(-res.fun)
    if viol <= eps:
        return viol, None, 0.0
    f = res.x[:8].copy()
    g = float(res.x[8])
    return viol, f, g


def audit_conditioned_e2d_on_witnesses() -> dict[str, Any]:
    res7 = json.loads((ps.C7 / "results.json").read_text())
    res8 = json.loads((ps.C8 / "results.json").read_text())
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()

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
    out = {}
    for wname, verts in witnesses:
        k = len(verts)
        data = ps.ts.build_terwilliger_sdp_data(7, 3, float(k) ** (1.0 / 3.0), eff_only=False, use_clique_localizer=True)
        lin = ps.ts._build_objectives_and_linear_constraints(data)
        phys = pt.build_phys_3pt_info(data)
        t0 = time.perf_counter()
        maps = build_conditioned_e2d_maps(data, lin, phys)
        dt = time.perf_counter() - t0
        z_t, _, _ = pt.witness_moments(verts, data, phys)
        max_v = 0.0
        worst = ""
        for nm, (E, c) in maps.items():
            e_val = E @ z_t + c
            v, _, _ = separate_conv_v7(e_val, V7, eps=1e-12)
            if v > max_v:
                max_v = v
                worst = nm
        out[wname] = {"max_outside_conv_V7": max_v, "worst_map": worst, "build_s": dt}
        print(f"AUDIT {wname} (k={k:2d}): max dist outside conv(V7) = {max_v:.3e} ({worst}, build={dt:.2f}s)", flush=True)
        assert max_v <= 1e-10, f"FAIL {wname} {worst}: {max_v}"
    return out


if __name__ == "__main__":
    audit_conditioned_e2d_on_witnesses()
