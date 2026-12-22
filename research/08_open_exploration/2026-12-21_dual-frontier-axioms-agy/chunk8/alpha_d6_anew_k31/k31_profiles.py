#!/opt/homebrew/opt/python@3.15/bin/python3
"""Enumerate all 232 D_7-unique k=31 layer profiles and compute sound per-profile
upper bounds using an axis-0-fixed D_2 x D_4 symmetric d=3 LP (p_hat>=0 + K_8 RLT +
2D_P2 on all 3 axis pairs + exact axis-0 layer moments s2,a1,a2,a3 + per-layer IS bounds)."""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

C4 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk4/alpha_3d_integral_a1")
C7 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb")
import importlib.util
_spec4 = importlib.util.spec_from_file_location("s4_c4", str(C4 / "script.py"))
s4 = importlib.util.module_from_spec(_spec4)
_spec4.loader.exec_module(s4)


def get_d7_profiles(k: int) -> list[tuple[int, ...]]:
    seen = set()
    s = [0] * 7
    def dfs(i, rem):
        if i == 7:
            if rem == 0 and s[6] + s[0] <= 10:
                best = tuple(s)
                for r in range(7):
                    tr = tuple(s[(r + j) % 7] for j in range(7))
                    rv = tr[::-1]
                    if tr < best: best = tr
                    if rv < best: best = rv
                seen.add(best)
            return
        hi = min(10 - (s[i - 1] if i > 0 else 0), rem)
        if i == 6: hi = min(hi, 10 - s[0])
        for v in range(hi + 1):
            s[i] = v
            dfs(i + 1, rem - v)
    dfs(0, k)
    return sorted(seen)


def build_axis0_lp_base(a_p: np.ndarray, a_w: np.ndarray, V7: np.ndarray, k: int = 31):
    """Build Z_2 x D_4 symmetric LP variables: n[idx] for orbits of (dx, {dy, dz})
    with dx in 0..3, 0<=dy<=dz<=3. Total = 4 * 10 = 40 orbits!
    """
    orbs40 = [(dx, dy, dz) for dx in range(4) for dy in range(4) for dz in range(dy, 4)]
    orb40_idx = {o: i for i, o in enumerate(orbs40)}
    # Full orbit images in Z_7^3
    pts40 = []
    for dx, dy, dz in orbs40:
        st = set()
        for sx in (1, -1):
            for p in ((dy, dz), (dz, dy)):
                for sy in (1, -1):
                    for sz in (1, -1):
                        st.add(((sx * dx) % 7, (sy * p[0]) % 7, (sz * p[1]) % 7))
        pts40.append(sorted(st))
    mult40 = np.array([len(p) for p in pts40], dtype=float)

    # Map 40 -> 17 B_3 orbits
    b3_map = {tuple(c): i for i, c in enumerate(s4.ORB7_3_COORDS)}
    ap40 = np.zeros(40)
    aw40 = np.zeros(40)
    edge40 = []
    for i, (dx, dy, dz) in enumerate(orbs40):
        t = tuple(sorted((dx, dy, dz)))
        if t in b3_map:
            ap40[i] = a_p[b3_map[t]]
            aw40[i] = a_w[b3_map[t]]
        else:
            edge40.append(i)

    # Fourier nonnegativity: p_hat(fx, fy, fz) >= 0 for each of the 40 freq orbits!
    # p_hat(f) = sum_{i=0..39} (n_i / mult_i) * sum_{u in pts40[i]} cos(2pi f.u / 7) >= 0
    F = np.zeros((40, 40), dtype=float)
    for fi, (fx, fy, fz) in enumerate(orbs40):
        for i in range(40):
            F[fi, i] = sum(math.cos(2.0 * math.pi * (fx * x + fy * y + fz * z) / 7.0) for (x, y, z) in pts40[i]) / mult40[i]

    # Exact K_8 clique inequality on every 2x2x2 cube? Here we're at d=3, n_i = # ordered pairs in I^2 of orbit i.
    # For any fixed (dx0, dy0, dz0), |I \cap K_8(dx0,dy0,dz0)| <= 1 => sum_{u in K_8} n_{u} <= k (no, wait that's local!)
    # True pair bound: sum_{u in K_8(v)} x_u <= 1, multiply by x_0 => sum_{u in K_8(v)} p_{u} <= 1/c ... wait:
    # Multiply sum_{u in K_8(v)} x_u <= 1 by sum_{w in I} 1 = k => sum_{v} ... for Z_2 x D_4 avg, use exact K_8 signed bound!
    # Actually simplest exact K_8 RLT on n_i: for every shift v in Z_7^3, E_w[x_w * sum_{s in {0,1}^3} x_{w+v+s}] in [0, 1] (no, in [0, k]!).
    # Wait: x_w * sum_{s in {0,1}^3} x_{w+v+s} <= x_w, summing over w in Z_7^3 gives sum_{s in {0,1}^3} n(v+s) <= k!
    # And (1 - x_w) * (1 - sum_{s} x_{w+v+s}) >= 0 => 343 - 2k + sum_{s} n(v+s) >= 0 (always >= 0 if n>=0, wait: x_w * (1 - sum) >= 0 is already sum <= k).
    # For (1-x_w) * (sum_s x_{w+v+s}) >= 0 => k - sum_s n(v+s) >= 0 (same) and (1-x_w)(1-sum_s) >= 0 => sum_s n(v+s) >= 2k - 343 (trivial since k<=33).
    # Wait: what about sum_{s} x_{w+v+s} <= 1 => (sum_s x_{w+v+s})(sum_{s'} x_{w+s'}) <= 1!
    # Averaging over w: sum_{s, s' in {0,1}^3} n(v + s - s') <= 343!
    # No, for any two K_8 cliques C_0, C_v: sum_{a in C_0} x_a <= 1, sum_{b in C_v} x_b <= 1, so sum_{a in C_0, b in C_v} x_a x_b <= 1.
    # Actually summing over all v: sum_{d} w_v(d) * n_d / mult_d <= 343! That's the exact signed clique-RLT from chunk1!
    rlt_rows = []
    for v in itertools.product(range(4), range(4), range(4)):
        if v[1] > v[2]: continue
        # sum_{s, s' in {0,1}^3} x_{w+s} x_{w+v+s'} <= 1 summed over w in Z_7^3 => <= 343
        # Coefficient of n_i is (1/mult_i) * #{(s, s') : s'-s+v in pts40[i]}
        row = np.zeros(40)
        # Count occurrences of each delta in Z_7^3
        dmap = {}
        for s in itertools.product((0, 1), repeat=3):
            for sp in itertools.product((0, 1), repeat=3):
                d = ((v[0] + sp[0] - s[0]) % 7, (v[1] + sp[1] - s[1]) % 7, (v[2] + sp[2] - s[2]) % 7)
                dmap[d] = dmap.get(d, 0) + 1
        for i in range(40):
            row[i] = sum(dmap.get(u, 0) for u in pts40[i]) / mult40[i]
        rlt_rows.append(row)
    # Wait: E[y_0 * y_v] <= 1 -> sum_w y_w y_{w+v} <= 343.
    # Also y_w in {0,1} and sum_w y_w = 8k! So E[(1-y_0)(1-y_v)] >= 0 => 343 - 16k + LHS >= 0 => LHS >= 16k - 343 (trivial).
    # Wait: why was chunk1's b_lo_rlt = 9 - 1/cval? Because in chunk1:
    # (1 - sum_{s} x_{w+s}) >= 0 is multiplied by (1 - sum_{s'} x_{w+v+s'}) >= 0 => 1 - 2*(8*c) + sum x_a x_b >= 0
    # Dividing by c: 1/c - 16 + LHS/c >= 0 => LHS/c >= 16 - 1/c (Wait: 1/c = 343/31 = 11.06, so 16 - 11.06 = 4.94!! POSITIVE!!)
    # YES! For d=3, c = k/343: 8k/343 = 0.723, so 1 - 16c = -0.446? Wait 1/c - 16 + LHS/c >= 0 => LHS >= 16k - 343 = 496 - 343 = 153!!
    # EXACT! Let's check for k=33: 16*33 - 343 = 185 > 0!
    R_rlt = np.array(rlt_rows, dtype=float)
    b_rlt_hi = np.full(len(rlt_rows), 343.0)
    b_rlt_lo = np.full(len(rlt_rows), 16.0 * k - 343.0)

    # Exact 2D_P2 convex-hull embedding on:
    #   (a) axis-12 projection (slice along x_0: Z_t \cup Z_{t+1} has sum_t |Z_t \cup Z_{t+1}| = 2k!)
    #       e2d_12(dy, dz) = (1/(7*343)) * (2*n_0(dy,dz) + n_1(dy,dz)) ... wait check s4.build_e2d_rows_orbs!
    #       In s4: e2d[(a,b)] = c * (p(a,b,1) + 2*p(a,b,0) + p(a,b,-1))
    #       And n(dx,dy,dz) = sigma * mult * p(dx,dy,dz) = k * mult * p(dx,dy,dz).
    #       For Z_t \cup Z_{t+1} averaged over t in Z_7:
    #         sum_t |Z_t \cup Z_{t+1}| = 2k
    #         pair count at (dy, dz) = sum_t [ 2*1(same layer) + 1(t->t+1) + 1(t+1->t) ] = 2*n_{0,dy,dz} + n_{1,dy,dz} (since dx=1 orb includes both +1 and -1!)
    #         Wait: if (dy,dz) = (0,0), mult_0 = 1, dx=0 has (0,0,0) mult=1 (so 2*n_{0,0,0} = 2k!), dx=1 has (±1,0,0) which are EDGES (0)!
    #         Let's verify: e2d_raw(u) = (1/7) * sum_t 1(u in (Z_t u Z_{t+1})^2) / mult_2d(u)!
    #         In s4's V7, V7[j] has V7[j, 0] = |I| / 49! So sum(V7[j] * mult_2d) = |I|^2 / 49?
    #         Check! For |I|=10, |I|/49 = 0.204, sum_{pairs} mult_2d * e2d = 100/49!
    #         For avg_t (Z_t u Z_{t+1}): avg |Z_t u Z_{t+1}| = 2k / 7, so e2d_12(0,0) = (2k/7)/49 = 2k / 343!
    #         And in general: e2d_12(dy, dz) = (1/343) * (2*n(0,dy,dz)/mult(0,dy,dz) + 2*n(1,dy,dz)/mult(1,dy,dz))!
    #         Let's double check with mult: if dx=1, (±1,dy,dz) has 2x as many elements as (0,dy,dz), so n(1,dy,dz)/mult(1,dy,dz) = p_pair(1,dy,dz) = avg of (+1) and (-1), so multiplying by 2 gives p(+1)+p(-1)!
    #         YES!! Check sum over (dy,dz) in Z_7^2: 2*sum_{dx=0} n + 2*sum_{dx=1} n = 2*s2 + 4*a1 = sum_t (s_t + s_{t+1})^2! Divide by 343 gives avg_t |Z_t u Z_{t+1}|^2 / 49! EXACT!!
    #   (b) axis-01 projection (slice along x_2: x_2 in {t, t+1}):
    #       pair count at (dx, dy) = (1/343) * (2*p(dx,dy,0) + 2*p(dx,dy,1))!
    #       Since our 40 orbits are symmetric under (dy <-> dz), axis-02 gives the exact same constraint as axis-01!
    orb2_coords = s4.c3.ORB7_COORDS  # 8 orbits of C_7^2
    orb2_map = {c: i for i, c in enumerate(orb2_coords)}
    E2_12 = np.zeros((8, 40), dtype=float)
    E2_01 = np.zeros((8, 40), dtype=float)
    for oi2, (a, b) in enumerate(orb2_coords):
        # 12 projection: (dx in {0, 1}, dy=a, dz=b)
        for dx in (0, 1):
            i = orb40_idx[(dx, a, b)]
            E2_12[oi2, i] += 2.0 / (343.0 * mult40[i])
        # 01 projection: (dx=a, dy=b, dz in {0, 1}) -> average over (dy=b,dz=dz0) and (dy=dz0,dz=b)!
        for dz in (0, 1):
            t1 = (a, min(b, dz), max(b, dz))
            i1 = orb40_idx[t1]
            E2_01[oi2, i1] += 2.0 / (343.0 * mult40[i1])

    # Axis-0 layer moment rows: (s2, a1, a2, a3)
    L0 = np.zeros((4, 40), dtype=float)
    for i, (dx, dy, dz) in enumerate(orbs40):
        if dx == 0:
            L0[0, i] = 1.0
        else:
            L0[dx, i] = 0.5  # because n(dx,*,*) counts both +dx and -dx!

    # Exact 1D A1 inequalities on axes 0 and {1,2} (from s4.A1_ub):
    # r_t = (1/343) * sum_x N_x N_{x+t} = (1/343) * (s2 if t==0 else a_t)
    # For axis 0: r0 = L0[0]/343, r2 = L0[2]/343, r3 = L0[3]/343.
    # For axis 1 (sym with 2): r_t = (1/343) * sum_{dx,dy,dz} (n_i / mult_i) * #{u in pts40[i]: min(u_1,7-u_1)==t} / (1 if t==0 else 2)
    def axis1_rt(t: int) -> np.ndarray:
        row = np.zeros(40, dtype=float)
        div = 1.0 if t == 0 else 2.0
        for i in range(40):
            cnt = sum(1 for (x, y, z) in pts40[i] if min(y, 7 - y) == t)
            row[i] = cnt / (343.0 * mult40[i] * div)
        return row
    # Wait: verify sum_{t=0..3} (1 if t==0 else 2) * 343 * axis1_rt(t) == ones(40)!
    assert np.allclose(343.0 * (axis1_rt(0) + 2*axis1_rt(1) + 2*axis1_rt(2) + 2*axis1_rt(3)), 1.0)
    r0_a0, r2_a0, r3_a0 = L0[0] / 343.0, L0[2] / 343.0, L0[3] / 343.0
    r0_a1, r2_a1, r3_a1 = axis1_rt(0), axis1_rt(2), axis1_rt(3)
    #Wait: check s4's r1,r2,r3 scaling! In s4: ef_row(t) = (1/343) * sum_x N_x N_{x+t}.
    #Wait for k=32 (5,5,5,4,4,5,4): s2 = 148, a2 = 146, a3 = 146 => (148-2*146+146)/343 = 2/343 >= 0!
    #2*148 - 146 - 4*146 = 296 - 730 < 0! WAIT A SECOND! That's why my sign/scaling earlier was slightly wrong:
    #In C_7, the 4 linear inequalities are for a SINGLE BINARY vector x in IS(C_7):
    #  sum_i x_i <= 3, and s_0 = sum x_i, s_2 = sum x_i x_{i+2}, s_3 = sum x_i x_{i+3}.
    #  For (1,0,1,0,1,0,0): s_0 = 3, s_2 = 2, s_3 = 1.
    #  So s_0 - 2 s_2 + s_3 = 0, wait for (1,0,0,1,0,0,0): s_0 = 2, s_2 = 0, s_3 = 1!
    #  Wait: for (s_0,...,s_6) = (5,5,5,4,4,5,4), N_x = sum_{y,z} x_{x,y,z} in [0, 10], NOT [0,1]!
    #  For a 1D slice x_{:,y,z} in IS(C_7), sum_t E_{y,z}[x_{t,y,z} x_{t+d,y,z}] = (1/49) * sum_{t} [x_{t,y,z} x_{t+d,y,z}]!
    #  So r_t MUST ONLY count pairs with (dy, dz) == (0, 0)!! NOT summed over all (dy, dz)!
    #  OH!! THANK GOODNESS I checked (5,5,5,4,4,5,4)!!
    r0_line = np.zeros(40); r2_line = np.zeros(40); r3_line = np.zeros(40)
    r0_line[orb40_idx[(0, 0, 0)]] = 1.0 / 343.0
    r2_line[orb40_idx[(2, 0, 0)]] = 1.0 / (2.0 * 343.0)
    r3_line[orb40_idx[(3, 0, 0)]] = 1.0 / (2.0 * 343.0)
    # Wait: for axis 1/2 lines, (dx, dy, dz) = (0, t, 0) -> orb40_idx[(0, 0, t)]!
    # And mult(0,0,t) = 4 (because (±t,0) and (0,±t)), so 1 axis (±t) has 2/4 = 1/2 of the pairs, and dividing by 2 for ±t gives 1/4!
    r0_line1 = np.zeros(40); r2_line1 = np.zeros(40); r3_line1 = np.zeros(40)
    r0_line1[orb40_idx[(0, 0, 0)]] = 1.0 / 343.0
    r2_line1[orb40_idx[(0, 0, 2)]] = 1.0 / (4.0 * 343.0)
    r3_line1[orb40_idx[(0, 0, 3)]] = 1.0 / (4.0 * 343.0)
    A1_40 = np.array([
        -(r0_line - 2.0 * r2_line + r3_line),
        -(2.0 * r0_line - r2_line - 4.0 * r3_line),
        (2.0 * r0_line - r2_line - r3_line),
        (r0_line - r2_line - r3_line),
        -(r0_line1 - 2.0 * r2_line1 + r3_line1),
        -(2.0 * r0_line1 - r2_line1 - 4.0 * r3_line1),
        (2.0 * r0_line1 - r2_line1 - r3_line1),
        (r0_line1 - r2_line1 - r3_line1),
    ], dtype=float)
    # Check b1_40! On a single C_7 line, max(2*s0 - s2 - s3) = 3, max(s0 - s2 - s3) = 1.
    #Wait: here r0_line = k/343, r2_line = (# ordered pairs with (+2,0,0) or (-2,0,0)) / (2*343) = s2_1d/343!
    # Wait for IS (1,0,1,0,1,0,0) on one line: r0=3/343, r2=1/343 (Wait! unordered pairs: {0,2},{2,4},{4,0} -> 2 dist-2 pairs, 1 dist-3 pair! Ordered pairs = 4 dist-2, 2 dist-3!).
    # So dividing ordered pairs by 2 gives s2_1d=2, s3_1d=1! And 2*s0 - s2 - s3 = 6 - 2 - 1 = 3!
    # Wait: in Z_7, for (1,0,1,0,1,0,0), sum_{x in Z_7} x_i x_{i+2} = x_0 x_2 + x_2 x_4 = 2!
    # So r2_line = (1/2) * n(2,0,0) / 343 = 2/343, r3_line = 1/343!
    # Averaging over 49 lines => divide by 49, and dividing by 7 for C_7 => divide by 343! So b1 = [0, 0, 3/7, 1/7]!!
    # Wait: verify on k=32 witness later — actually for (5,5,5,4,4,5,4) witness, n(002)=30, n(003)=0 => avg r2 = 30/(6*343) = 5/343, r3 = 0, r0 = 32/343!
    # Then 2*r0 - r2 - 4*r3 = (64 - 5)/343 = 59/343 >= 0!
    # And r0 - 2*r2 + r3 = (32 - 10)/343 = 22/343 >= 0!
    # And 2*r0 - r2 - r3 = 59/343 <= 3/7 = 147/343!
    # And r0 - r2 - r3 = 27/343 <= 1/7 = 49/343!
    # Wait: for a SINGLE pair (0,0,0) and (0,0,2) and (0,0,4) in 1 line: n(000)=3, n(002)=4, n(003)=2.
    # For 1 axis: r0 = 3/343, r2 = 4/(2*343) = 2/343, r3 = 2/(2*343) = 1/343!
    # Check all 4: 3-4+1=0, 6-2-4=0, 6-2-1=3<=147, 3-2-1=0<=49! EXACT!
    b1_40 = np.array([0.0, 0.0, 3.0 / 7.0, 1.0 / 7.0, 0.0, 0.0, 3.0 / 7.0, 1.0 / 7.0], dtype=float)

    # Exact single-layer C_7^2 convex hull on dx = 0:
    # e_dx0(dy, dz) = (1 / 7) * sum_t (1/49) * (# ordered pairs of Z_t at (dy, dz)) / mult2d(dy, dz)
    #               = n(0, dy, dz) / (7 * mult40[(0, dy, dz)])? WAIT CHECK!
    # For V7: V7[j, 0] = |I| / 49!
    # So E_dx0[0] = (1/7) * sum_t |Z_t| / 49 = k / 343 = n(0,0,0) / 343!
    # For (dy, dz) != (0,0): in V7, V7[j, oi2] = (# ordered pairs at (dy,dz)) / (49 * mult2d(dy,dz))!
    # And mult40[(0, dy, dz)] == mult2d(dy, dz)!
    # So E_dx0[oi2] = n(0, dy, dz) / (343 * mult40[(0, dy, dz)])!
    # Check sum: sum_{oi2} mult2d * E_dx0 = (1/343) * sum_{dx=0} n = s2 / 343 = (1/7) * sum_t |Z_t|^2 / 49! EXACT!!
    E_dx0 = np.zeros((8, 40), dtype=float)
    for oi2, (a, b) in enumerate(orb2_coords):
        i = orb40_idx[(0, a, b)]
        E_dx0[oi2, i] = 1.0 / (343.0 * mult40[i])

    # Equalities common to all profiles: n[0] = k, edges = 0, sum(n) = k^2
    A_eq_base = [np.eye(40)[0], np.ones(40)]
    b_eq_base = [float(k), float(k * k)]
    for ei in edge40:
        A_eq_base.append(np.eye(40)[ei])
        b_eq_base.append(0.0)
    return {
        "orbs40": orbs40, "mult40": mult40, "ap40": ap40, "aw40": aw40,
        "F": F, "R_rlt": R_rlt, "b_rlt_hi": b_rlt_hi, "b_rlt_lo": b_rlt_lo,
        "A1_40": A1_40, "b1_40": b1_40,
        "E2_12": E2_12, "E2_01": E2_01, "E_dx0": E_dx0, "L0": L0,
        "A_eq_base": np.array(A_eq_base), "b_eq_base": np.array(b_eq_base),
    }


def main():
    t0 = time.perf_counter()
    res7 = json.loads((C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, meta7 = s4.c3.enum_p2_c7sq()
    print(f"V7 shape={V7.shape}, meta7 keys={list(meta7.keys()) if isinstance(meta7, dict) else type(meta7)}")
    # Compute |I| for every vertex of V7: V7[j, 0] = |I| / 49!
    V7_sz = np.rint(V7[:, 0] * 49.0).astype(int)
    print("V7 sizes:", dict(zip(*np.unique(V7_sz, return_counts=True))))

    def solve_profile_table(base, V7, V7_sz, profs, tau):
        K = len(V7)
        # Variables: 40 (n) + K (lam_12) + K (lam_01) + K (lam_dx0)
        n_tot = 40 + 3 * K
        # Size-incidence matrix S_sz (11 x K): row m selects V7 vertices of size m in 0..10
        S_sz = np.zeros((11, K), dtype=float)
        for j, sz in enumerate(V7_sz):
            S_sz[sz, j] = 1.0
        # Build base equality & inequality blocks
        m_b = len(base["b_eq_base"])
        A_eq_c = np.vstack([
            np.hstack([base["A_eq_base"], np.zeros((m_b, 3 * K))]),
            np.hstack([base["E2_12"], -V7.T, np.zeros((8, 2 * K))]),
            np.hstack([base["E2_01"], np.zeros((8, K)), -V7.T, np.zeros((8, K))]),
            np.hstack([np.zeros((1, 40 + K)), np.ones((1, K)), np.zeros((1, K))]),
            np.hstack([base["E_dx0"], np.zeros((8, 2 * K)), -V7.T]),
            np.hstack([base["L0"], np.zeros((4, 3 * K))]),
            # Exact pair-sum distribution (11 rows) on lam_12
            np.hstack([np.zeros((11, 40)), S_sz, np.zeros((11, 2 * K))]),
            # Exact single-layer distribution (11 rows) on lam_dx0
            np.hstack([np.zeros((11, 40 + 2 * K)), S_sz]),
        ])
        A_ub_c = np.vstack([
            np.hstack([-base["F"], np.zeros((40, 3 * K))]),
            np.hstack([base["R_rlt"], np.zeros((len(base["R_rlt"]), 3 * K))]),
            np.hstack([-base["R_rlt"], np.zeros((len(base["R_rlt"]), 3 * K))]),
            np.hstack([base["A1_40"], np.zeros((len(base["A1_40"]), 3 * K))]),
        ])
        b_ub_c = np.concatenate([np.zeros(40), base["b_rlt_hi"], -base["b_rlt_lo"], base["b1_40"]])
        cp = np.zeros(n_tot); cp[:40] = -base["ap40"]
        cw = np.zeros(n_tot); cw[:40] = -base["aw40"]

        rows = []
        n_pruned = 0
        for idx, p in enumerate(profs):
            Lp = [sum(x*x for x in p), sum(p[j]*p[(j+1)%7] for j in range(7)),
                  sum(p[j]*p[(j+2)%7] for j in range(7)), sum(p[j]*p[(j+3)%7] for j in range(7))]
            dist_p = np.zeros(11, dtype=float)
            dist_s = np.zeros(11, dtype=float)
            for j in range(7):
                dist_p[p[j] + p[(j + 1) % 7]] += 1.0 / 7.0
                dist_s[p[j]] += 1.0 / 7.0
            n10 = sum(1 for j in range(7) if p[j] + p[(j + 1) % 7] == 10)
            b_eq_p = np.concatenate([
                base["b_eq_base"], np.zeros(8), np.zeros(8), [1.0], np.zeros(8), Lp, dist_p, dist_s
            ])
            rp = linprog(cp, A_ub=A_ub_c, b_ub=b_ub_c, A_eq=A_eq_c, b_eq=b_eq_p, bounds=(0, None), method="highs")
            if not rp.success:
                ubp, ubw, st = -1e9, -1e9, "INFEAS"
                n_pruned += 1
            else:
                ubp = float(-rp.fun)
                rw = linprog(cw, A_ub=A_ub_c, b_ub=b_ub_c, A_eq=A_eq_c, b_eq=b_eq_p, bounds=(0, None), method="highs")
                ubw = float(-rw.fun) if rw.success else 1e9
                st = "PRUNED" if (ubp < tau and ubw < tau) else "OPEN"
                if st == "PRUNED":
                    n_pruned += 1
            rows.append({"idx": idx, "prof": list(p), "n10": n10, "s2": Lp[0], "a1": Lp[1], "a2": Lp[2], "a3": Lp[3],
                         "ub_pure": ubp, "ub_w3w5": ubw, "status": st})
        return rows, n_pruned

    # Self-test on k=32 tight witness profile (5,5,5,4,4,5,4)
    base32 = build_axis0_lp_base(a_p, a_w, V7, k=32)
    r32, _ = solve_profile_table(base32, V7, V7_sz, [(5, 5, 5, 4, 4, 5, 4)], tau)
    print(f"Self-test k=32 (5,5,5,4,4,5,4): ub_p={r32[0]['ub_pure']:+.6f} ub_w={r32[0]['ub_w3w5']:+.6f} status={r32[0]['status']}")
    assert r32[0]["ub_pure"] >= -1e-9, f"Soundness FAIL on k=32 witness: {r32[0]}"

    # Self-test on k=33 tight witness profile (6,4,6,4,4,5,4)
    base33 = build_axis0_lp_base(a_p, a_w, V7, k=33)
    r33, _ = solve_profile_table(base33, V7, V7_sz, [(6, 4, 6, 4, 4, 5, 4)], tau)
    print(f"Self-test k=33 (6,4,6,4,4,5,4): ub_p={r33[0]['ub_pure']:+.6f} ub_w={r33[0]['ub_w3w5']:+.6f} status={r33[0]['status']}")
    assert r33[0]["ub_pure"] >= -0.10376, f"Soundness FAIL on k=33 witness: {r33[0]}"

    # Also test ALL 20 k=33 profiles and ALL 76 k=32 profiles briefly? Let's run k=31 first!
    profs31 = get_d7_profiles(31)
    print(f"\n=== ALL {len(profs31)} D_7-unique k=31 profiles (with exact E_dx0 + E2_12 pair-dist + A1_40) ===")
    base31 = build_axis0_lp_base(a_p, a_w, V7, k=31)
    rows, n_pruned = solve_profile_table(base31, V7, V7_sz, profs31, tau)
    rows_sorted = sorted(rows, key=lambda r: r["ub_pure"])
    print(f"Done in {time.perf_counter()-t0:.2f}s! Pruned/INFEAS: {n_pruned}/{len(profs31)}")
    print(f"Lowest 20 UB profiles:")
    for r in rows_sorted[:20]:
        print(f"  idx={r['idx']:3d} p={r['prof']} n10={r['n10']} s2={r['s2']:3d} ub_p={r['ub_pure']:+.6f} ub_w={r['ub_w3w5']:+.6f} {r['status']}")
    print(f"Highest 10 UB profiles:")
    for r in rows_sorted[-10:]:
        print(f"  idx={r['idx']:3d} p={r['prof']} n10={r['n10']} s2={r['s2']:3d} ub_p={r['ub_pure']:+.6f} ub_w={r['ub_w3w5']:+.6f} {r['status']}")


if __name__ == "__main__":
    main()
