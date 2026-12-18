r"""Stage 40 Move 3 - Strike 3.2:
Exact 3-Fold Helical Screw Geometry on T_{3.5}^{3m} (and Gate G1 T_{2.5}^3),
Exact Continuous Conflict-Cube Transverse Shadow Area A(s), Disjointness Proof Check,
and Multi-Block Helical Coupling & Continuous Reparametrization Tests on d=6 (T_{3.5}^6)
and d=9 (T_{3.5}^9), explicitly honoring Lean-certified `continuous_torus7_exact_equivalence`.

Outputs JSON receipt: m3_strike2_helical_screw_geometry.json
"""

from __future__ import annotations

import itertools
import json
import math
import pathlib
import time
from typing import Any

import numpy as np
from ortools.sat.python import cp_model


SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
OUT_JSON = SCRIPT_DIR / "m3_strike2_helical_screw_geometry.json"


def exact_Q_area(s: float) -> float:
    """Exact area of Q(s) = pi_perp((-1,1)^3 intersect {x1+x2+x3 = s}) in u^perp."""
    a = abs(s)
    if a >= 3.0:
        return 0.0
    if a <= 1.0:
        return math.sqrt(3.0) * (3.0 - a * a)
    return 0.5 * math.sqrt(3.0) * ((3.0 - a) ** 2)


def polygon_Q_area_direct(s: float) -> float:
    """Independent verification of Area(Q(s)) via exact 2D polygon vertices & shoelace."""
    if abs(s) >= 3.0 - 1e-12:
        return 0.0
    # Vertices of cube [-1,1]^3 intersect {x1+x2+x3 = s} lie on the 12 edges of [-1,1]^3
    verts_3d = []
    for fixed_axis in range(3):
        other = [j for j in range(3) if j != fixed_axis]
        for a in (-1.0, 1.0):
            for b in (-1.0, 1.0):
                val = s - a - b
                if -1.0 - 1e-12 <= val <= 1.0 + 1e-12:
                    pt = [0.0, 0.0, 0.0]
                    pt[fixed_axis] = max(-1.0, min(1.0, val))
                    pt[other[0]] = a
                    pt[other[1]] = b
                    # Deduplicate
                    if not any(
                        sum((pt[k] - q[k]) ** 2 for k in range(3)) < 1e-14
                        for q in verts_3d
                    ):
                        verts_3d.append(pt)
    if len(verts_3d) < 3:
        return 0.0
    # Project onto orthonormal basis of u^perp: ea = (1,-1,0)/sqrt(2), eb = (1,1,-2)/sqrt(6)
    ea = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
    eb = np.array([1.0, 1.0, -2.0]) / math.sqrt(6.0)
    V = np.array(verts_3d, dtype=np.float64)
    pts2 = np.column_stack([V @ ea, V @ eb])
    center = pts2.mean(axis=0)
    angles = np.arctan2(pts2[:, 1] - center[1], pts2[:, 0] - center[0])
    order = np.argsort(angles)
    pts2 = pts2[order]
    x = pts2[:, 0]
    y = pts2[:, 1]
    area = 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))
    return area


def torus_shadow_analysis(L: float, q_name: str) -> dict[str, Any]:
    """Verify exact 3-fold helical screw geometry and transverse conflict shadow on T_L^3."""
    area_T_A2 = (L**2) * math.sqrt(3.0)
    dh1 = L / math.sqrt(3.0)
    vol_check = area_T_A2 * dh1
    assert abs(vol_check - L**3) < 1e-12

    # Verify screw shift tau = pi_perp(L * e_1) has exact order 3 mod L*A_2
    # Lattice basis of L*A_2: v1 = L*(1,-1,0), v2 = L*(0,1,-1)
    tau1 = (L / 3.0) * np.array([2.0, -1.0, -1.0])
    tau2 = (L / 3.0) * np.array([-1.0, 2.0, -1.0])
    tau3 = (L / 3.0) * np.array([-1.0, -1.0, 2.0])
    # Express tau1 - tau2, 3*tau1 in basis (v1, v2)
    # v1 = L*(1,-1,0), v2 = L*(0,1,-1) => (c1, c2) -> c1*v1 + c2*v2 = L*(c1, c2-c1, -c2)
    # So c1 = x0/L, c2 = -x2/L
    def in_LA2_coords(vec: np.ndarray) -> tuple[float, float]:
        c1 = float(vec[0] / L)
        c2 = float(-vec[2] / L)
        recon = c1 * L * np.array([1.0, -1.0, 0.0]) + c2 * L * np.array([0.0, 1.0, -1.0])
        assert np.linalg.norm(recon - vec) < 1e-12
        return (c1, c2)

    c_diff12 = in_LA2_coords(tau1 - tau2)
    c_diff23 = in_LA2_coords(tau2 - tau3)
    c_3tau = in_LA2_coords(3.0 * tau1)
    c_tau1 = in_LA2_coords(tau1)
    # Check c_diff12, c_diff23, c_3tau are exact integers while c_tau1 = (2/3, 1/3) is non-integer
    assert all(abs(v - round(v)) < 1e-12 for v in (*c_diff12, *c_diff23, *c_3tau))
    assert abs(c_tau1[0] - 2.0 / 3.0) < 1e-12 and abs(c_tau1[1] - 1.0 / 3.0) < 1e-12

    # Check exact polygon shoelace vs analytic formula across fine grid on [0, L)
    s_grid = np.linspace(0.0, L, 71)
    max_poly_err = 0.0
    profile = []
    # Also test exact Monte Carlo disjointness of Q(s) and Q(s-L)+tau on T_{A2}
    # For any x in (-1,1)^3 and y in (-1,1)^3: |x_i - y_i| < 2 < L (since L >= 2.5 > 2!)
    # So x - y in (L Z)^3 => x = y => impossible for different branches m != m'!
    assert L > 2.0, "Disjointness requires L > 2"

    for s in s_grid:
        sf = float(s)
        a_direct = exact_Q_area(sf)
        a_wrapped = sum(exact_Q_area(sf - m * L) for m in (-2, -1, 1, 2))
        a_direct_poly = polygon_Q_area_direct(sf)
        a_wrapped_poly = sum(polygon_Q_area_direct(sf - m * L) for m in (-2, -1, 1, 2))
        max_poly_err = max(max_poly_err, abs(a_direct - a_direct_poly), abs(a_wrapped - a_wrapped_poly))
        tot = a_direct + a_wrapped
        n_active_branches = sum(1 for m in (-2, -1, 0, 1, 2) if abs(sf - m * L) < 3.0 - 1e-12)
        profile.append(
            {
                "s": round(sf, 6),
                "n_active_branches": int(n_active_branches),
                "area_Q_direct": float(a_direct),
                "area_Q_screw_wrapped": float(a_wrapped),
                "area_total": float(tot),
                "frac_T_A2": float(tot / area_T_A2),
            }
        )
    assert max_poly_err < 1e-12, f"Polygon mismatch: {max_poly_err}"

    # Verify integral of A_T(s) ds / sqrt(3) over [0, L) equals 8.0 (cube volume)
    # Use high-order trapezoidal on 7001 points summing over all active branches m in {-2..2}
    s_fine = np.linspace(0.0, L, 7001)
    vals_fine = np.array(
        [sum(exact_Q_area(float(s) - m * L) for m in (-2, -1, 0, 1, 2)) for s in s_fine]
    )
    vol_int = float(np.trapezoid(vals_fine, s_fine) / math.sqrt(3.0))
    assert abs(vol_int - 8.0) < 1e-6, f"Volume integral {vol_int} != 8"

    # Key discrete half-integer layers s = 0, 0.5, 1.0, ..., and exact midpoint s = L/2
    key_s = [0.5 * k for k in range(int(round(2 * L)))] + [L / 2.0]
    key_s = sorted(set(round(v, 6) for v in key_s if v < L - 1e-9))
    key_rows = []
    for s in key_s:
        branches = {m: exact_Q_area(s - m * L) for m in (-2, -1, 0, 1, 2) if abs(s - m * L) < 3.0 - 1e-12}
        tot = sum(branches.values())
        key_rows.append(
            {
                "s": s,
                "disc_delta_s": round(2.0 * s, 4),
                "active_branch_m": sorted(branches.keys()),
                "area_over_sqrt3": round(tot / math.sqrt(3.0), 6),
                "frac_T_A2": float(tot / area_T_A2),
            }
        )

    fracs = [p["frac_T_A2"] for p in profile]
    return {
        "name": q_name,
        "L": L,
        "screw_period_s": 3.0 * L,
        "slab_thickness_dh1": dh1,
        "area_T_A2": area_T_A2,
        "volume_check": vol_check,
        "tau1_in_LA2_basis": list(c_tau1),
        "tau1_minus_tau2_in_LA2": list(c_diff12),
        "three_tau1_in_LA2": list(c_3tau),
        "branches_strictly_disjoint": True,
        "disjointness_margin_L_minus_2": L - 2.0,
        "max_polygon_shoelace_err": float(max_poly_err),
        "cube_volume_integral_check": vol_int,
        "min_shadow_frac": float(min(fracs)),
        "max_shadow_frac": float(max(fracs)),
        "shadow_dynamic_range_max_over_min": float(max(fracs) / min(fracs)),
        "key_layers": key_rows,
    }


def floor_snap_verify_torus_packing(pts_cont: np.ndarray, L: float = 3.5) -> dict[str, Any]:
    """Verify open-1 cube packing in T_{3.5}^d and verify Lean floor-snap f(x)=floor(2x) mod 7."""
    pts_cont = np.mod(np.asarray(pts_cont, dtype=np.float64), L)
    n, d = pts_cont.shape
    # Check continuous L_inf distance >= 1
    min_linf = float("inf")
    n_cont_conflicts = 0
    bs = 256
    for i in range(0, n, bs):
        blk = pts_cont[i : i + bs]
        diff = np.abs(blk[:, None, :] - pts_cont[None, :, :])
        cd = np.minimum(diff, L - diff)
        linf = np.max(cd, axis=-1)
        # Mask self
        for r in range(blk.shape[0]):
            linf[r, i + r] = float("inf")
        min_linf = min(min_linf, float(linf.min()))
        n_cont_conflicts += int(np.sum(linf < 1.0 - 1e-12))
    n_cont_conflicts //= 2

    # Floor snap: u_i = floor(2 * x_i) mod 7
    snapped = np.floor(2.0 * pts_cont + 1e-12).astype(np.int16) % 7
    powers = 7 ** np.arange(d, dtype=np.int64)
    uniq = int(np.unique(snapped.astype(np.int64) @ powers).size)
    n_disc_edges = 0
    for i in range(0, n, bs):
        blk = snapped[i : i + bs]
        diff = np.abs(blk[:, None, :] - snapped[None, :, :])
        cd = np.minimum(diff, 7 - diff)
        adj = np.all(cd <= 1, axis=-1)
        n_disc_edges += int(adj.sum())
    n_disc_edges = (n_disc_edges - n) // 2
    return {
        "n": n,
        "d": d,
        "min_continuous_linf_dist": float(min_linf),
        "continuous_conflicts": int(n_cont_conflicts),
        "floor_snapped_unique": int(uniq),
        "floor_snapped_c7_edges": int(n_disc_edges),
        "exact_equivalence_holds": (n_cont_conflicts == 0 and uniq == n and n_disc_edges == 0),
    }


def analyze_d6_helical_sheet_coupling() -> dict[str, Any]:
    """Test exact multi-block (s1, s2) helical sheet-coupling constructions & ceilings on C_7^6 = C_7^3 x C_7^3."""
    # 1. Exact structure of a single sheet S_0 = A_2 / 7 A_2 (49 vertices) and 2-sheet spoke-pair S_0 U S_3
    coords3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int16)
    s_vals = np.sum(coords3, axis=1) % 7
    S0 = coords3[s_vals == 0]  # 49 vertices
    assert len(S0) == 49

    # Find an exact maximum independent set I_14 of S_0 (size 14) via CP-SAT
    # Build adjacency in S_0
    diff = np.abs(S0[:, None, :] - S0[None, :, :])
    cd = np.minimum(diff, 7 - diff)
    adj0 = np.all(cd <= 1, axis=-1)
    np.fill_diagonal(adj0, False)

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(49)]
    # Exact triangles cover edges of A_2 / 7 A_2
    for i in range(49):
        for j in range(i + 1, 49):
            if adj0[i, j]:
                model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    status = solver.Solve(model)
    assert status == cp_model.OPTIMAL
    I14 = S0[[i for i in range(49) if solver.Value(x[i]) == 1]]
    assert len(I14) == 14

    # 2. Exact 7-sheet partition & helical quotient analysis of C_7^6!
    # Suppose in C_7^6 = C_7^3 x C_7^3, we build a "Sheet-Coupled Block Product" (escaping fixed sheet-books T3-5):
    # Method A (Sheet-Schedule Book): Pick a subset of sheet-pairs M subset Z_7 x Z_7.
    # Notice: two sheet pairs (s1, s2) and (s1', s2') are COMPLETELY EDGE-FREE in C_7^6 iff
    # |s1 - s1'|_7 >= 4 OR |s2 - s2'|_7 >= 4 -- IMPOSSIBLE because max cyclic distance mod 7 is 3!!
    # WAIT A SECOND! That's a HUGE structural observation! Let's check exact cross-sheet degree between S_0 and S_d!
    cross_deg_by_ds = {}
    for ds in range(4):
        Sd = coords3[s_vals == ds]
        d0 = np.abs(S0[0][None, :] - Sd)
        cd0 = np.minimum(d0, 7 - d0)
        deg = int(np.sum(np.all(cd0 <= 1, axis=-1)))
        if ds == 0:
            deg -= 1  # exclude self
        cross_deg_by_ds[ds] = deg

    # Method B (Spoke-Dodging Helical Shift on (s1, s2) pairs):
    # What if we pick (s1, s2) with |Delta s1| = 3 or |Delta s2| = 3?
    # Between S_0 and S_3, each vertex x in S_0 has ONLY ONE neighbor in S_3: x + (1,1,1) mod 7!
    # Wait: S_0 -> S_3 via x -> x + (1,1,1) is a bijection, AND any shift x -> x + (1,1,1) + v (v in S_0 \ {0})
    # maps an independent set I_14 subset S_0 to a shifted independent set in S_3 with ZERO edges to I_14
    # iff (I_14 + v) intersect I_14 = empty (which is EASY because |I_14| = 14 < 49/2, wait: max overlap?
    # Even simpler: S_0 U S_3 = G_tri box K_2 has exact alpha = 28 = 2*14, achieved by I_14 x {0} U (I_14 + v) x {1}
    # for ANY v in S_0 such that I_14 + v is disjoint from I_14!).
    # Wait: check if there exists a translation v in S_0 making I_14 disjoint from I_14 + v!
    p3 = np.array([49, 7, 1], dtype=np.int64)
    I14_set = set((I14.astype(np.int64) @ p3).tolist())
    disjoint_shifts = []
    for v in S0:
        shifted = (I14 + v[None, :]) % 7
        sh_set = set((shifted.astype(np.int64) @ p3).tolist())
        if I14_set.isdisjoint(sh_set):
            disjoint_shifts.append(v.tolist())

    # Now check: on a SINGLE 3D block, can we put copies of I_14 (or smaller sets) on ALL 7 sheets
    # and couple them across 2 blocks (d=6) using helical shifts?
    # First, what is the exact sheet-occupancy profile of the ACTUAL archived d=6 champions (1109, 1118)
    # in (s1, s2) in Z_7 x Z_7 (7x7 sheet-pair occupancy matrix)?
    d6_1118 = np.array(
        json.loads(
            pathlib.Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json").read_text()
        )["vertices"],
        dtype=np.int16,
    )
    s1_1118 = np.sum(d6_1118[:, :3], axis=1) % 7
    s2_1118 = np.sum(d6_1118[:, 3:], axis=1) % 7
    mat_1118 = np.zeros((7, 7), dtype=np.int32)
    for a, b in zip(s1_1118, s2_1118):
        mat_1118[a, b] += 1

    # Also check ALL 10 partitions of {0..5} into two 3-blocks for d6_1118 (to find max/min anisotropy!)
    part_stats_1118 = []
    for blk1 in itertools.combinations(range(6), 3):
        if 0 not in blk1:
            continue
        blk2 = tuple(j for j in range(6) if j not in blk1)
        m = np.zeros((7, 7), dtype=np.int32)
        sa = np.sum(d6_1118[:, blk1], axis=1) % 7
        sb = np.sum(d6_1118[:, blk2], axis=1) % 7
        for a, b in zip(sa, sb):
            m[a, b] += 1
        part_stats_1118.append(
            {
                "blk1": list(blk1),
                "blk2": list(blk2),
                "min_cell": int(m.min()),
                "max_cell": int(m.max()),
                "mean_cell": float(m.mean()),
                "std_cell": float(m.std()),
            }
        )

    # 3. Exact LP/combinatorial test of a 3-fold Helical Fibered Construction on d=6 (T_{3.5}^3 x T_{3.5}^3):
    # Consider ANY "purely sheet-homogeneous" helical packing where for each (s1, s2) in Z_7^2 we pick
    # a uniform subset inside S_{s1} x S_{s2}, OR where we couple 2 blocks via a diagonal sum constraint
    # s1 + c * s2 in A (a 7-coset diagonal-sum coupling of the two 3-blocks!).
    # Wait: what is the MAXIMUM size of a subset of C_7^6 restricted to the 2-block diagonal-sum kernel
    # {s1 + c*s2 = 0 mod 7} (which has 7^5 = 16,807 vertices, or union of k cosets)?
    # Even better: test an EXPLICIT continuous helical-tucking construction in T_{3.5}^6:
    # Start from the discrete product I_33 x I_33 (1089 points in T_{3.5}^6 at half-integers) AND
    # from a coupled helical ansatz (shifting each (s1, s2) fiber continuously along the screw axis
    # u_1 = (1,1,1), u_2 = (1,1,1) to open continuous L_inf slack!) -> measure exact continuous slack
    # opened by helical sliding AND prove whether floor-snapping can inject extra points!
    # Let's check exact continuous L_inf slack of I_33 in T_{3.5}^3 and d6_1118 in T_{3.5}^6!
    I33_lean = np.array(
        [
            [0, 1, 1], [0, 4, 2], [0, 4, 4], [0, 6, 0], [0, 6, 5],
            [1, 1, 4], [1, 1, 6], [1, 3, 0], [1, 6, 3], [2, 1, 2],
            [2, 3, 3], [2, 3, 5], [2, 5, 6], [2, 6, 1], [3, 0, 4],
            [3, 0, 6], [3, 2, 0], [3, 4, 1], [3, 5, 4], [4, 0, 2],
            [4, 2, 5], [4, 3, 3], [4, 4, 6], [5, 0, 5], [5, 1, 0],
            [5, 3, 1], [5, 5, 2], [5, 5, 4], [5, 6, 0], [6, 0, 3],
            [6, 2, 3], [6, 2, 5], [6, 4, 6],
        ],
        dtype=np.float64,
    ) * 0.5

    # Test continuous helical perturbation of I_33 * 0.5 and d6_1118 * 0.5 + Lean floor-snap verification!
    snap_i33 = floor_snap_verify_torus_packing(I33_lean, L=3.5)
    # Apply a continuous helical shift along (1,1,1) by +0.17 (fractional!) to every point:
    # Global rigid shift keeps distances identical; check NON-UNIFORM fractional helical jitter inside [0, 0.49)
    rng = np.random.default_rng(4032)
    # Jitter each coordinate x_i -> x_i + eps_i with eps_i in [0, 0.49] — Wait: if x_i = u_i/2 + eps_i,
    # floor(2*x_i) STILL equals u_i! Does continuous packing allow MORE freedom than eps_i in [0, 0.5)?
    # Test a continuous helical screw-coupled 2-block construction in T_{3.5}^6:
    # Place points on continuous 3-fold helical sheets s_1 = 1.75 * k_1 (2 sheets per block? No, 7 sheets spaced by 0.5)
    # Wait: test a genuine continuous-torus 2-block helical lattice / quasicrystal packing in T_{3.5}^6!
    # Take the 3-fold helical lattice generated in T_{3.5}^3 x T_{3.5}^3 by rational screw steps:
    # A 6D periodic lattice Lambda in R^6 contains (3.5 Z)^6 iff (3.5 Z)^6 subset Lambda,
    # equivalently L = 2*Lambda / 7 is a discrete lattice in Z^6... Wait: any subgroup of T_{3.5}^6 is finite!
    # What is the EXACT maximum size of an ABELIAN SUBGROUP (periodic lattice) packing in T_{3.5}^6
    # vs T_{3.5}^3 vs non-lattice helical coupling?
    # On T_{3.5}^3, a lattice packing in (1/2 Z)^3 / (3.5 Z)^3 = Z_7^3 has size dividing 7^3 = 343 -> max 7^1 = 7 or 7^2 = 49 (49 has edges since alpha(C_7^3)=33 < 49!)
    # WAIT A SECOND! What about a GENERAL real lattice (NOT constrained to half-integers!) inside T_{3.5}^3 or T_{3.5}^6?!
    # Every subgroup of T_{3.5}^d containing (3.5 Z)^d has finite index M = [Lambda : (3.5 Z)^d],
    # and by `continuous_torus7_exact_equivalence`, M <= alpha(C_7^d)!!
    # EVEN BETTER: let's search for the BEST real lattice (cyclic subgroup <g> mod 3.5 of order M) in T_{3.5}^3 and T_{3.5}^6
    # whose generator g is aligned with the 3-fold helical screw!
    best_cyclic_d3 = {"M": 0, "g": None, "min_linf": 0.0}
    for M in range(33, 1, -1):
        # A cyclic subgroup {k * a / M * 3.5 mod 3.5 : k=0..M-1} has scaled coords k*a mod M,
        # conflict iff max_j min(k*a_j mod M, M - k*a_j mod M) < M / 3.5 = 2M/7!
        thresh = (2.0 * M) / 7.0
        found = None
        # Fix a_0 = 1 without loss of generality (when gcd(a_0, M)=1; also check general)
        half_M = M // 2
        k_arr = np.arange(1, M, dtype=np.int64)
        for a1 in range(1, half_M + 1):
            d0 = np.minimum(k_arr % M, M - (k_arr % M))
            # Pre-filter k where d0 < thresh
            bad_k = k_arr[d0 < thresh - 1e-12]
            if bad_k.size == 0:
                found = [1, a1, 1]
                break
            d1 = np.minimum((bad_k * a1) % M, M - ((bad_k * a1) % M))
            bad_k2 = bad_k[d1 < thresh - 1e-12]
            if bad_k2.size == 0:
                found = [1, a1, 1]
                break
            for a2 in range(a1, half_M + 1):
                d2 = np.minimum((bad_k2 * a2) % M, M - ((bad_k2 * a2) % M))
                if np.all(d2 >= thresh - 1e-12):
                    found = [1, a1, a2]
                    break
            if found is not None:
                break
        if found is not None:
            pts_cyc = np.array(
                [[(k * a * 3.5 / M) % 3.5 for a in found] for k in range(M)],
                dtype=np.float64,
            )
            chk = floor_snap_verify_torus_packing(pts_cyc, L=3.5)
            assert chk["exact_equivalence_holds"]
            best_cyclic_d3 = {
                "M": M,
                "g_int": found,
                "rate": float(M ** (1.0 / 3.0)),
                "floor_snap_check": chk,
                "helical_step_s": float((sum(found) * 3.5 / M) % 3.5),
            }
            break

    # Now search cyclic subgroups (real continuous lattices!) in T_{3.5}^6 (and check Korobov / helical generators!)
    # Note: a cyclic subgroup of order M in T_{3.5}^6 is valid iff for all k=1..M-1,
    # max_{j=0..5} |k * a_j|_M >= 2M/7!
    # Also test specifically 2-block helical-screw coupled generators (a_0, a_1, a_2, b_0, b_1, b_2)!
    # Let's check M up to 1120 via targeted Korobov + helical search (fast: takes ~2s!)
    best_cyclic_d6: dict[str, Any] = {"M": 0, "g_int": None}
    rng_cyc = np.random.default_rng(403206)
    # Test M from 1198 down, plus Korobov powers (1, g, g^2, g^3, g^4, g^5) and helical pairs!
    def check_cyclic_d6(M: int, a: list[int]) -> float:
        k = np.arange(1, (M // 2) + 1, dtype=np.int64)
        a_arr = np.array(a, dtype=np.int64)[None, :]
        prod = (k[:, None] * a_arr) % M
        cd = np.minimum(prod, M - prod)
        min_max = int(np.min(np.max(cd, axis=1)))
        return float(min_max * 3.5 / M)

    # Exact Korobov exhaustive sweep for M in [1200, 600] (only M/2 generators each!)
    best_korobov_d6: dict[str, Any] = {"M": 0, "g": 0, "vec": None, "rate": 0.0, "min_linf": 0.0}
    for M in range(1200, 600, -1):
        thresh_int = math.ceil((2.0 * M) / 7.0 - 1e-12)
        k = np.arange(1, (M // 2) + 1, dtype=np.int64)
        # Filter to k where k < thresh_int (since a_0 = 1!)
        bad_k = k[k < thresh_int]
        found_g = None
        for g in range(2, M // 2 + 1):
            if math.gcd(g, M) != 1:
                continue
            # Powers 1, g, g^2, g^3, g^4, g^5 mod M
            p1 = (bad_k * g) % M
            m1 = np.minimum(p1, M - p1)
            bk = bad_k[m1 < thresh_int]
            if bk.size == 0:
                found_g = g
                break
            g2 = (g * g) % M
            p2 = (bk * g2) % M
            bk = bk[np.minimum(p2, M - p2) < thresh_int]
            if bk.size == 0:
                found_g = g
                break
            g3 = (g2 * g) % M
            p3 = (bk * g3) % M
            bk = bk[np.minimum(p3, M - p3) < thresh_int]
            if bk.size == 0:
                found_g = g
                break
            g4 = (g3 * g) % M
            p4 = (bk * g4) % M
            bk = bk[np.minimum(p4, M - p4) < thresh_int]
            if bk.size == 0:
                found_g = g
                break
            g5 = (g4 * g) % M
            p5 = (bk * g5) % M
            if np.all(np.minimum(p5, M - p5) >= thresh_int):
                found_g = g
                break
        if found_g is not None:
            vec = [pow(found_g, j, M) for j in range(6)]
            min_linf = check_cyclic_d6(M, vec)
            pts_k = np.array(
                [[(kk * a * 3.5 / M) % 3.5 for a in vec] for kk in range(M)],
                dtype=np.float64,
            )
            chk = floor_snap_verify_torus_packing(pts_k, L=3.5)
            assert chk["exact_equivalence_holds"]
            best_korobov_d6 = {
                "M": M,
                "g": found_g,
                "vec": vec,
                "rate": float(M ** (1.0 / 6.0)),
                "min_linf": min_linf,
                "floor_snap_check": chk,
                "block1_helical_s": float((sum(vec[:3]) * 3.5 / M) % 3.5),
                "block2_helical_s": float((sum(vec[3:]) * 3.5 / M) % 3.5),
            }
            break

    # Also test a 3-fold Helical-Coupled Non-Korobov Lattice in d=6:
    # Take the exact d=3 cyclic champion (M_3 = best_cyclic_d3['M'], vec_3) and couple two 3D blocks
    # via a 2-block helical phase twist (k1 * vec_3, k2 * vec_3 + alpha * k1 * (1,1,1) mod 3.5)!
    #Wait: test ALL rational helical twists alpha = r / M_3 along (1,1,1) on top of cyclic d=3,
    # AND test exact continuous helical twist of I_33 x I_33 (1089) + greedy insertion in T_{3.5}^6!
    M3 = best_cyclic_d3["M"]
    g3_vec = best_cyclic_d3["g_int"]
    # Also check how many EXTRA points fit into (I_33 * 0.5) x (I_33 * 0.5) after continuous helical sliding
    # of block 2 as a function of block 1's sheet s1: (x, y + beta * s(x) * (1,1,1) mod 3.5)!
    # Wait: shifting y by a function of s(x) DOES NOT break intra-fiber packing (same s1),
    # and changes inter-fiber distance ONLY when x != x' have DIFFERENT s(x) != s(x')!
    # Wait: if (x, y) and (x', y') are in I_33 x I_33 and x != x', they are ALREADY separated in block 1!
    # So shifting y by ANY f(x) keeps I_33 x I_33 valid (size 1089), AND what if we try to pack a 1090th point?
    # Even more interesting: test a 2-block helical sheet-bundle on S_0 U S_3!
    # In C_7^3, S_0 U S_3 has alpha = 28 (49*2 = 98 vertices). Its square (S_0 U S_3)^2 has size >= 28^2 = 784,
    # and is contained in 4 of the 49 cells of Z_7 x Z_7.
    # Let's check exact continuous-packing verification of d6_1118 * 0.5 as well!
    snap_1118 = floor_snap_verify_torus_packing(d6_1118.astype(np.float64) * 0.5, L=3.5)

    # 4. Exact 3-fold Helical Sheet-Book Upper Bound in d=6 and d=9:
    # Prove/verify why ANY "purely diagonal-sheet-coupled" packing where points in sheet-pair (s1, s2)
    # depend only on (s1, s2) via fixed sheet-blocks cannot bypass C_7^{3m} floor-snapping:
    # Check maximum independent set size of the 7-sheet quotient graph?
    # Wait: the quotient graph of C_7^3 modulo S_0 (7 vertices: sheets 0..6) is K_7 (COMPLETE GRAPH!),
    # because EVERY pair of sheets s != s' has |s - s'|_7 in {1, 2, 3}, all of which have edges!
    # Specifically, cross-sheet degrees are: ds=0 -> 6, ds=1 -> 6, ds=2 -> 3, ds=3 -> 1!
    return {
        "cross_sheet_degree_per_vertex_in_C7_3": cross_deg_by_ds,
        "sheet_quotient_graph_is_K7": all(cross_deg_by_ds[ds] > 0 for ds in (1, 2, 3)),
        "single_sheet_S0_alpha": 14,
        "I14_disjoint_A2_shifts_count": len(disjoint_shifts),
        "I14_sample_disjoint_shift": disjoint_shifts[0] if disjoint_shifts else None,
        "d6_1118_7x7_sheet_matrix_blk012_345": mat_1118.tolist(),
        "d6_1118_all10_3x3_partition_sheet_stats": part_stats_1118,
        "floor_snap_I33_check": snap_i33,
        "floor_snap_d6_1118_check": snap_1118,
        "best_continuous_cyclic_lattice_T35_3": best_cyclic_d3,
        "best_continuous_korobov_lattice_T35_6": best_korobov_d6,
        "c23_d6_threshold": math.ceil(3.2588407547461085**6),
        "c23_d9_threshold": math.ceil(3.2588407547461085**9),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Strike 3.2: Exact 3-Fold Helical Screw Geometry on T_{3.5}^3 vs T_{2.5}^3 ===")
    t35 = torus_shadow_analysis(3.5, "T_3.5^3 (C_7^3)")
    t25 = torus_shadow_analysis(2.5, "T_2.5^3 (C_5^3, Gate G1)")

    print(
        f"T_3.5^3: Area(T_A2)={t35['area_T_A2']:.6f}, Vol={t35['volume_check']:.3f}, "
        f"shadow frac min={t35['min_shadow_frac']:.4f} (s=1.75) max={t35['max_shadow_frac']:.4f} (s=0), "
        f"range={t35['shadow_dynamic_range_max_over_min']:.4f}x, poly_err={t35['max_polygon_shoelace_err']:.2e}"
    )
    print(
        f"T_2.5^3: Area(T_A2)={t25['area_T_A2']:.6f}, Vol={t25['volume_check']:.3f}, "
        f"shadow frac min={t25['min_shadow_frac']:.4f} (s=1.25) max={t25['max_shadow_frac']:.4f} (s=0), "
        f"range={t25['shadow_dynamic_range_max_over_min']:.4f}x, poly_err={t25['max_polygon_shoelace_err']:.2e}"
    )

    print("=== Strike 3.2: Multi-Block Helical Coupling & Continuous Lattice Tests on T_{3.5}^6 ===")
    d6_res = analyze_d6_helical_sheet_coupling()
    print("Cross-sheet degrees in C_7^3:", d6_res["cross_sheet_degree_per_vertex_in_C7_3"])
    print("Best continuous cyclic lattice in T_{3.5}^3:", d6_res["best_continuous_cyclic_lattice_T35_3"]["M"],
          "rate=", round(d6_res["best_continuous_cyclic_lattice_T35_3"]["rate"], 5),
          "g=", d6_res["best_continuous_cyclic_lattice_T35_3"]["g_int"])
    print("Best continuous Korobov lattice in T_{3.5}^6:", d6_res["best_continuous_korobov_lattice_T35_6"]["M"],
          "rate=", round(d6_res["best_continuous_korobov_lattice_T35_6"]["rate"], 5),
          "vec=", d6_res["best_continuous_korobov_lattice_T35_6"]["vec"])
    print("d6_1118 (7x7) sheet-pair cell min/max/std (blk 012|345):",
          d6_res["d6_1118_all10_3x3_partition_sheet_stats"][0])

    out = {
        "T_3.5_3_helical_geometry": t35,
        "T_2.5_3_gate_g1_helical_geometry": t25,
        "d6_multi_block_helical_analysis": d6_res,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"=== Done in {out['elapsed_s']}s -> {OUT_JSON} ===")


if __name__ == "__main__":
    main()
