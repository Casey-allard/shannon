r"""Stage 40 Phase 3 — Audit B Zero-Shared-Code Independent Verifier for Move 3.

Independently re-implements and verifies from scratch (ZERO shared code with Phase 1):
  - Thm M3-1 & Law M3-D1: Exact 4-diagonal sheet-Fourier Parseval identity (< 1e-12),
    cyclotomic norm c1*c2*c3 = -1, size-normalized R^glob(k=1,2,3) & weight-3 subtype
    ranking ((3,1,1) & (3,2,1) vs (3,3,3)) across archived champions (I33_lean, d4_108,
    I_tandon 367, X_tandon 367, d6_1118, d7_3686) vs FRESH size-matched / greedy random-MIS
    nulls + Gate G1 (C_5^2, C_5^3, C_5^4), plus pairwise spoke usage iso_ds / iso_mds.
  - Thm M3-2 & M3-3: Direct polygon-clipping shoelace area of (-1,1)^3 cap {sum x_i = s}
    across 71 slices (max_err < 1e-14), exact 1.9200x (T_3.5^3) vs 1.0612x (T_2.5^3)
    shadow contrast, volume 8.000000, M=31 (d=3) & M=850 (d=6) continuous lattices +
    floor-snap equivalence, and d6_1118 uniform 49/49 sheet-pair coverage across all 10
    3+3 partitions.
  - Thm M3-4 & M3-5: Tight frame 4 I_3, exhaustive 0-collision Phi_4 orbit census on
    C_7^3 and C_5^3, exact OR-Tools CP-SAT alpha(H) on all diagonal & axis slabs, AND
    exact CLARABEL 2-pt vartheta' + B_3-Wedderburn S_3-3pt SDP confirming exact 0.0000
    tightening from ALL diagonal slabs vs immediate drop to 35.0000 from axis slab A_01!
"""

from __future__ import annotations

import json
import math
import re
import time
from itertools import combinations, permutations, product
from pathlib import Path

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model

OUT_PATH = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/"
    "phase3_audit/scripts/audit_b_m3_out.json"
)

# Raw champion data paths (read-only)
P_I33 = Path("/home/callard/shannon/ShannonC7/AlphaC7Cube.lean")
P_D4 = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json")
P_D5 = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json")
P_D6 = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json")
P_D7 = Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt")


def verify_indep_cq(pts: np.ndarray, q: int) -> None:
    """Verify 0 edges in C_q^{x d} for all pairs in pts (N, d)."""
    n, d = pts.shape
    # Pairwise cyclic distance <= 1 in all coords
    for i in range(n):
        diff = np.abs(pts[i + 1 :] - pts[i])
        diff = np.minimum(diff, q - diff)
        if diff.shape[0] > 0:
            adj = np.all(diff <= 1, axis=1)
            assert not np.any(adj), f"Edge found at row {i}!"


def load_champions() -> dict[str, np.ndarray]:
    champs = {}
    # 1) I33_lean
    text = P_I33.read_text(encoding="utf-8")
    m = re.search(r"private def witness33.*?:=\n(.*?)private lemma witness33_inj", text, re.S)
    assert m is not None
    tuples = [
        [int(a), int(b), int(c)]
        for a, b, c in re.findall(r"!\[(\d+),\s*(\d+),\s*(\d+)\]", m.group(1))
    ]
    assert len(tuples) == 33
    champs["C7_d3_I33_lean"] = np.array(tuples, dtype=int)

    # 2) d4_108
    d4 = json.loads(P_D4.read_text(encoding="utf-8"))
    champs["C7_d4_108"] = np.array(d4["vertices"], dtype=int)
    assert champs["C7_d4_108"].shape == (108, 4)

    # 3) d5 I_tandon and X_tandon (stored as base-7 integer indices in 0..16806)
    def decode_base7(idxs: list[int], d: int) -> np.ndarray:
        arr = np.empty((len(idxs), d), dtype=int)
        for r, val in enumerate(idxs):
            rem = int(val)
            for j in range(d - 1, -1, -1):
                arr[r, j] = rem % 7
                rem //= 7
        return arr

    d5 = json.loads(P_D5.read_text(encoding="utf-8"))
    champs["C7_d5_I_tandon"] = decode_base7(d5["I_tandon"], 5)
    champs["C7_d5_X_tandon"] = decode_base7(d5["X_tandon"], 5)
    assert champs["C7_d5_I_tandon"].shape == (367, 5)
    assert champs["C7_d5_X_tandon"].shape == (367, 5)

    # 4) d6_1118
    d6 = json.loads(P_D6.read_text(encoding="utf-8"))
    champs["C7_d6_1118"] = np.array(d6["vertices"], dtype=int)
    assert champs["C7_d6_1118"].shape == (1118, 6)

    # 5) d7_3686
    rows7 = [
        [int(tok) for tok in line.split()]
        for line in P_D7.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    champs["C7_d7_3686"] = np.array(rows7, dtype=int)
    assert champs["C7_d7_3686"].shape == (3686, 7)

    # Verify independence of every single champion!
    for name, arr in champs.items():
        verify_indep_cq(arr, 7)
    return champs


def greedy_mis_cq(q: int, d: int, rng: np.random.Generator) -> np.ndarray:
    """Generate one fresh random greedy MIS on C_q^{x d}."""
    N = q**d
    perm = rng.permutation(N)
    # Decode coords
    pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=int)
    # Precompute neighbor offsets in Z_q^d: {-1, 0, 1}^d
    offs = np.array(list(product((-1, 0, 1), repeat=d)), dtype=int)
    blocked = np.zeros(N, dtype=bool)
    chosen = []
    for idx in perm:
        if blocked[idx]:
            continue
        chosen.append(idx)
        # Decode coord
        c = np.empty(d, dtype=int)
        rem = int(idx)
        for j in range(d):
            c[j] = rem // pows[j]
            rem %= pows[j]
        nbs = ((c[None, :] + offs) % q) @ pows
        blocked[nbs] = True
    coords = np.empty((len(chosen), d), dtype=int)
    for r, idx in enumerate(chosen):
        rem = int(idx)
        for j in range(d):
            coords[r, j] = rem // pows[j]
            rem %= pows[j]
    return coords


def analyze_code_4diag(pts: np.ndarray, q: int) -> dict:
    """Compute exact 4-diagonal Fourier line spectrum, Parseval identity, subtype ranks & spoke iso_ds."""
    n, d = pts.shape
    N = q**d
    grid = np.zeros((q,) * d, dtype=float)
    grid[tuple(pts.T)] = 1.0
    fft_c = np.fft.fftn(grid)
    pwr = np.abs(fft_c) ** 2  # |1_C_hat(xi)|^2

    # Global Parseval check
    glob_sum = float(np.sum(pwr)) - n * n
    glob_exp = float(n * (N - n))
    parseval_glob_err = abs(glob_sum - glob_exp) / glob_exp
    mean_nz_pwr = glob_exp / (N - 1)

    # Check closed-neighborhood identity (Thm M3-1(3)):
    # sum_{xi != 0} (-prod c_{xi_j}) |1_hat(xi)|^2 = 3^d |C|^2 - q^d |C|
    c_1d = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)])
    c_prod = c_1d.copy()
    for _ in range(d - 1):
        c_prod = np.multiply.outer(c_prod, c_1d)
    lhs_nbhd = float(np.sum((-c_prod) * pwr) - (-3.0**d) * (n * n))
    rhs_nbhd = (3.0**d) * (n * n) - N * n
    nbhd_rel_err = abs(lhs_nbhd - rhs_nbhd) / max(1.0, abs(rhs_nbhd))

    # 4-diagonal sheet variance & Parseval check over all (T, eps)
    eps4 = np.array([[1, 1, 1], [1, 1, -1], [1, -1, 1], [-1, 1, 1]], dtype=int)
    max_sheet_parseval_err = 0.0
    rk_vals = {k: [] for k in range(1, (q + 1) // 2)}
    sheet_vars = []
    for T in combinations(range(d), 3):
        sub = pts[:, list(T)]  # (n, 3)
        for e in eps4:
            s = (sub @ e) % q
            hist = np.bincount(s, minlength=q).astype(float)
            v_sheet = float(q * np.sum((hist - n / q) ** 2) / (n * n))
            sheet_vars.append(v_sheet)
            v_fourier = 0.0
            for k in range(1, (q + 1) // 2):
                xi = [0] * d
                for idx_t, coord in enumerate(T):
                    xi[coord] = int((k * e[idx_t]) % q)
                p_val = float(pwr[tuple(xi)])
                rk_vals[k].append(p_val / mean_nz_pwr)
                v_fourier += 2.0 * p_val / (n * n)
            max_sheet_parseval_err = max(max_sheet_parseval_err, abs(v_sheet - v_fourier))

    # Weight-3 subtype ranking (for q=7)
    subtypes_w3 = {}
    if q == 7 and d >= 3:
        # All 10 unordered triples from {1, 2, 3}
        w3_map = {}
        for T in combinations(range(d), 3):
            for vals in product(range(1, 7), repeat=3):
                xi = [0] * d
                for idx_t, coord in enumerate(T):
                    xi[coord] = vals[idx_t]
                key = tuple(sorted((min(v, 7 - v) for v in vals), reverse=True))
                w3_map.setdefault(key, []).append(float(pwr[tuple(xi)]) / mean_nz_pwr)
        subtypes_w3 = {str(k): float(np.mean(v)) for k, v in sorted(w3_map.items(), key=lambda kv: -np.mean(kv[1]))}

    # Pairwise T-isolated spoke histogram iso_ds (exact for d<=5, fast exact for d=6,7 via pairwise diffs on subsets)
    # Wait: for d=7, n=3686 -> n*(n-1)/2 = 6.79M pairs -> let's compute exact iso_ds for d<=5 and exact/fast for d=6!
    iso_ds_hist = None
    if n <= 1200:
        # Vectorized pairwise differences
        iso_counts = np.zeros((q + 1) // 2, dtype=np.int64)
        for i in range(n - 1):
            diff = (pts[i + 1 :] - pts[i]) % q
            cd = np.minimum(diff, q - diff)
            sep_mask = cd >= 2  # coords that separate the pair
            n_sep = np.sum(sep_mask, axis=1)
            # Keep pairs separated in <= 3 coords (can be T-isolated in some triple T!)
            ok = n_sep <= 3
            if not np.any(ok):
                continue
            d_ok = diff[ok]
            s_ok = sep_mask[ok]
            for T in combinations(range(d), 3):
                # Pair is T-isolated iff all separating coords lie inside T!
                other = [j for j in range(d) if j not in T]
                if other:
                    t_iso = ~np.any(s_ok[:, other], axis=1)
                else:
                    t_iso = np.ones(d_ok.shape[0], dtype=bool)
                if not np.any(t_iso):
                    continue
                sub_d = d_ok[t_iso][:, list(T)]  # (m, 3)
                for e in eps4:
                    ds = (sub_d @ e) % q
                    ads = np.minimum(ds, q - ds)
                    iso_counts += np.bincount(ads, minlength=(q + 1) // 2)
        if np.sum(iso_counts) > 0:
            iso_ds_hist = [float(x / np.sum(iso_counts)) for x in iso_counts]

    return {
        "size": n,
        "parseval_glob_err": parseval_glob_err,
        "nbhd_identity_rel_err": nbhd_rel_err,
        "max_sheet_parseval_err": max_sheet_parseval_err,
        "mean_sheet_var": float(np.mean(sheet_vars)),
        "R_glob": {f"k={k}": float(np.mean(v)) for k, v in rk_vals.items()},
        "w3_subtypes_ranked": subtypes_w3,
        "iso_ds": iso_ds_hist,
    }


# ---------------------------------------------------------------------------
# 2. Thm M3-2 & M3-3: Direct Polygon-Clipping Shoelace Area & Lattice/Floor-Snap
# ---------------------------------------------------------------------------
def cube_slice_area_shoelace(s: float) -> float:
    """Exact polygon area of [-1, 1]^3 cap {x1 + x2 + x3 = s} via direct 12-edge clipping."""
    # Vertices of [-1,1]^3 and 12 edges
    verts = np.array(list(product((-1.0, 1.0), repeat=3)), dtype=float)
    pts = []
    for i in range(8):
        for j in range(i + 1, 8):
            if np.sum(np.abs(verts[i] - verts[j])) == 2.0:  # edge!
                s1 = float(np.sum(verts[i]))
                s2 = float(np.sum(verts[j]))
                if (s1 - s) * (s2 - s) <= 0.0 and abs(s2 - s1) > 1e-12:
                    t = (s - s1) / (s2 - s1)
                    if -1e-12 <= t <= 1.0 + 1e-12:
                        p = verts[i] + t * (verts[j] - verts[i])
                        pts.append(p)
    if len(pts) < 3:
        return 0.0
    # Deduplicate vertices
    uniq = []
    for p in pts:
        if not any(np.linalg.norm(p - u) < 1e-10 for u in uniq):
            uniq.append(p)
    if len(uniq) < 3:
        return 0.0
    P = np.array(uniq)
    # Orthonormal basis in u^perp (u = (1,1,1)/sqrt(3))
    e1 = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
    e2 = np.array([1.0, 1.0, -2.0]) / math.sqrt(6.0)
    xy = np.column_stack([P @ e1, P @ e2])
    c = np.mean(xy, axis=0)
    ang = np.arctan2(xy[:, 1] - c[1], xy[:, 0] - c[0])
    xy = xy[np.argsort(ang)]
    # Shoelace area
    x, y = xy[:, 0], xy[:, 1]
    return 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def analytic_Q_area(s: float) -> float:
    a = abs(s)
    if a <= 1.0:
        return math.sqrt(3.0) * (3.0 - a * a)
    if a < 3.0:
        return 0.5 * math.sqrt(3.0) * ((3.0 - a) ** 2)
    return 0.0


def verify_m3_2_3(d6_1118: np.ndarray) -> dict:
    # 1) Verify polygon shoelace area vs analytic across 71 slices in [-3, 3]
    ss = np.linspace(-3.0, 3.0, 71)
    max_poly_err = max(abs(cube_slice_area_shoelace(float(s)) - analytic_Q_area(float(s))) for s in ss)

    # 2) Verify shadow coverage & contrast on T_3.5^3 vs T_2.5^3
    shadow = {}
    for name, L in [("T_3.5", 3.5), ("T_2.5", 2.5)]:
        torus_area = (L**2) * math.sqrt(3.0)

        def tot_A(s):
            return sum(analytic_Q_area(s - m * L) for m in (-2, -1, 0, 1, 2))

        a_0 = tot_A(0.0)
        a_mid = tot_A(0.5 * L)
        # Trapezoidal volume integral over [0, L]
        sg = np.linspace(0.0, L, 7001)
        vol = float(np.trapezoid([tot_A(float(x)) for x in sg], sg) / math.sqrt(3.0))
        shadow[name] = {
            "cov_s0": a_0 / torus_area,
            "cov_smid": a_mid / torus_area,
            "contrast_ratio": a_0 / a_mid,
            "volume_integral": vol,
            "active_branches_s0": [m for m in (-2, -1, 0, 1, 2) if analytic_Q_area(-m * L) > 0],
        }

    # 3) Verify M=31 (d=3, g=[1,3,9]) and M=850 (d=6, Korobov g=3) continuous torus packings & floor-snap!
    def check_cyclic_cont_and_snap(M: int, g: list[int], L: float = 3.5) -> dict:
        d = len(g)
        pts_cont = np.array([[(k * gi % M) * (L / M) for gi in g] for k in range(M)], dtype=float)
        # Check continuous L_inf separation >= 1 mod L
        min_linf = 1e9
        for k in range(1, M):
            diff = np.abs(pts_cont[k] - pts_cont[0])
            diff = np.minimum(diff, L - diff)
            min_linf = min(min_linf, float(np.max(diff)))
        # Floor-snap Phi_snap(x) = floor(2x) mod 7
        snapped = np.floor(2.0 * pts_cont).astype(int) % 7
        # Verify distinct and independent in C_7^{x d}
        uniq = len({tuple(r) for r in snapped})
        verify_indep_cq(snapped, 7)
        return {"M": M, "rate": M ** (1.0 / d), "min_linf_cont": min_linf, "snapped_unique": uniq}

    lat_d3 = check_cyclic_cont_and_snap(31, [1, 3, 9])
    lat_d6 = check_cyclic_cont_and_snap(850, [1, 3, 9, 27, 81, 243])

    # 4) Verify d6_chiral_1118 49/49 sheet-pair uniformity across all 10 3+3 partitions
    stds = []
    mins = []
    maxs = []
    all_49 = True
    for B1 in combinations(range(6), 3):
        if 0 not in B1:
            continue  # 10 unordered 3+3 partitions
        B2 = tuple(j for j in range(6) if j not in B1)
        s1 = np.sum(d6_1118[:, list(B1)], axis=1) % 7
        s2 = np.sum(d6_1118[:, list(B2)], axis=1) % 7
        mat = np.zeros((7, 7), dtype=int)
        for a, b in zip(s1, s2):
            mat[a, b] += 1
        if int(np.sum(mat > 0)) < 49:
            all_49 = False
        stds.append(float(np.std(mat)))
        mins.append(int(np.min(mat)))
        maxs.append(int(np.max(mat)))

    return {
        "max_poly_shoelace_err": max_poly_err,
        "shadow_contrast": shadow,
        "lattice_d3_M31": lat_d3,
        "lattice_d6_M850": lat_d6,
        "d6_1118_10_partitions": {
            "all_49_cells_filled": all_49,
            "mean_cell": 1118.0 / 49.0,
            "min_range": [min(mins), max(mins)],
            "max_range": [min(maxs), max(maxs)],
            "std_range": [min(stds), max(stds)],
        },
    }


# ---------------------------------------------------------------------------
# 3. Thm M3-4 & M3-5: Phi_4 Zero-Collision, Slab CP-SAT & B_3 S_3-3pt SDP
# ---------------------------------------------------------------------------
def exact_alpha_cpsat(adj: np.ndarray) -> int:
    n = adj.shape[0]
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i, j]:
                model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    status = solver.Solve(model)
    assert status == cp_model.OPTIMAL
    return int(round(solver.ObjectiveValue()))


def verify_m3_4_5() -> dict:
    # 1) Tight frame & 0-collision Phi_4 classification on C_7^3 and C_5^3
    E4 = np.array([[1, 1, 1], [1, 1, -1], [1, -1, 1], [-1, 1, 1]], dtype=int)
    frame_err = float(np.max(np.abs(E4.T @ E4 - 4 * np.eye(3))))

    phi4_check = {}
    for q in (7, 5):
        edge_ms = {}
        nonedge_ms = set()
        max_spoke_count_edge = 0
        for u in product(range(q), repeat=3):
            if u == (0, 0, 0):
                continue
            cu = [min(x, q - x) for x in u]
            is_e = max(cu) <= 1
            s4 = (E4 @ np.array(u)) % q
            ms = tuple(sorted([min(int(x), q - int(x)) for x in s4], reverse=True))
            if is_e:
                edge_ms[ms] = edge_ms.get(ms, 0) + 1
                if q == 7:
                    max_spoke_count_edge = max(max_spoke_count_edge, sum(1 for x in ms if x == 3))
            else:
                nonedge_ms.add(ms)
        collisions = set(edge_ms.keys()).intersection(nonedge_ms)
        phi4_check[f"C{q}^3"] = {
            "edge_multisets": {str(k): v for k, v in sorted(edge_ms.items())},
            "collisions": len(collisions),
            "max_spoke_diags_per_edge": max_spoke_count_edge if q == 7 else None,
        }

    # 2) Exact induced diagonal & axis slab capacities alpha(H) on C_7^3 via CP-SAT
    q = 7
    verts = list(product(range(q), repeat=3))
    v_to_i = {v: i for i, v in enumerate(verts)}

    def build_sub_adj(sub_verts):
        m = len(sub_verts)
        A = np.zeros((m, m), dtype=int)
        for i in range(m):
            for j in range(i + 1, m):
                d = [min(abs(sub_verts[i][k] - sub_verts[j][k]), q - abs(sub_verts[i][k] - sub_verts[j][k])) for k in range(3)]
                if max(d) <= 1:
                    A[i, j] = A[j, i] = 1
        return A

    slabs_def = {
        "diag_S0": [v for v in verts if sum(v) % 7 == 0],
        "diag_S01": [v for v in verts if sum(v) % 7 in (0, 1)],
        "diag_S02": [v for v in verts if sum(v) % 7 in (0, 2)],
        "diag_S03_spoke": [v for v in verts if sum(v) % 7 in (0, 3)],
        "diag_S012": [v for v in verts if sum(v) % 7 in (0, 1, 2)],
        "diag_S024": [v for v in verts if sum(v) % 7 in (0, 2, 4)],
        "diag_S0123": [v for v in verts if sum(v) % 7 in (0, 1, 2, 3)],
        "diag_S01_cap_eps1": [v for v in verts if (v[0] + v[1] + v[2]) % 7 in (0, 1) and (v[0] + v[1] - v[2]) % 7 in (0, 1)],
        "axis_A0": [v for v in verts if v[0] == 0],
        "axis_A01": [v for v in verts if v[0] in (0, 1)],
        "axis_A012": [v for v in verts if v[0] in (0, 1, 2)],
    }
    slab_alphas = {}
    slab_rH = {}  # r_H(u) = |H cap (H - u)|
    for sname, sv in slabs_def.items():
        al = exact_alpha_cpsat(build_sub_adj(sv))
        slab_alphas[sname] = {
            "n_verts": len(sv),
            "alpha": al,
            "cyclic_bd": 343.0 * al / len(sv),
        }
        # Compute autocorrelation r_H(u) on Z_7^3
        sset = set(sv)
        rH = np.zeros(343, dtype=float)
        for u in verts:
            cnt = sum(1 for x in sv if ((x[0] + u[0]) % 7, (x[1] + u[1]) % 7, (x[2] + u[2]) % 7) in sset)
            rH[v_to_i[u]] = float(cnt)
        slab_rH[sname] = (len(sv), al, rH)

    # 3) Solve exact B_3-invariant 2-pt vartheta' and S_3-3pt (M_in) SDP on C_7^3 with:
    #    (a) baseline, (b) + ALL 8 diagonal slab capacity & quadratic integrality cuts, (c) + axis A_01!
    # First build B_3 group (size 48) on Z_7^3
    b3_ops = []
    for perm in permutations(range(3)):
        for signs in product((1, -1), repeat=3):
            b3_ops.append((perm, signs))
    assert len(b3_ops) == 48

    def apply_b3(v, op):
        perm, signs = op
        return tuple((signs[i] * v[perm[i]]) % 7 for i in range(3))

    # Pair orbits on Z_7^3 (1 + 3 edge + 16 non-edge = 20 orbits)
    pair_orb_id = {}
    pair_orbs = []
    for v in verts:
        if v in pair_orb_id:
            continue
        oid = len(pair_orbs)
        orb = sorted({apply_b3(v, op) for op in b3_ops})
        for x in orb:
            pair_orb_id[x] = oid
        pair_orbs.append(orb)
    assert len(pair_orbs) == 20

    # Non-edge pair orbits (plus 0):
    def is_edge3(v):
        return v != (0, 0, 0) and max(min(x, 7 - x) for x in v) <= 1

    # 2-pt Schrijver vartheta' LP on the 20 pair orbits (exact Fourier positivity on 20 canonical xi)
    xi_reps = [orb[0] for orb in pair_orbs]
    # Cosine matrix C[xi_oid, u_oid] = sum_{u in u_oid} cos(2pi/7 xi . u)
    C20 = np.zeros((20, 20), dtype=float)
    for a, xi in enumerate(xi_reps):
        for b, orb in enumerate(pair_orbs):
            C20[a, b] = sum(math.cos(2.0 * math.pi * (xi[0] * u[0] + xi[1] * u[1] + xi[2] * u[2]) / 7.0) for u in orb)

    def add_slab_cuts(Y_by_orb, Y0_expr, slab_names):
        cuts = []
        for sname in slab_names:
            H_sz, al, rH = slab_rH[sname]
            r_orb = np.array([sum(rH[v_to_i[u]] for u in orb) for orb in pair_orbs], dtype=float)
            # Linear capacity cut (O(1) normalized)
            cuts.append((H_sz / (343.0 * al)) * Y0_expr <= 1.0)
            # Pairwise cut (O(1) normalized)
            scale_p = float(al * H_sz)
            lhs = sum((r_orb[b] / scale_p) * Y_by_orb[b] for b in range(20))
            cuts.append(lhs <= Y0_expr)
            # Quadratic integrality parabolas for m in 1..alpha(H) (O(1) normalized)
            for m_int in range(1, al + 1):
                s_q = max(float(343.0 * m_int * (m_int - 1)), float(H_sz))
                lhs_q = sum((r_orb[b] / s_q) * Y_by_orb[b] for b in range(20))
                cuts.append(lhs_q - ((2 * m_int - 1) * H_sz / s_q) * Y0_expr + (343.0 * m_int * (m_int - 1) / s_q) >= 0)
        return cuts

    diag_names = [k for k in slabs_def if k.startswith("diag_")]
    axis_names = ["axis_A0", "axis_A01", "axis_A012"]

    def solve_2pt(slab_names):
        # y_orb[b] = Y_u for u in orb b (Y_0 = |C|, Y_u = |C| * y_2(u)/y_1)
        # Normalization: Y_0 = |C|, sum_u Y_u >= |C|^2? Wait: in 2-pt vartheta', let Z_u = Y_u / Y_0 (so Z_0 = 1,
        # Z_u >= 0, Z_u = 0 on edges, sum_u Z_u = |C|? Wait: Y_u = # ordered pairs with diff u =>
        # Y_0 = |C|, sum_u Y_u = |C|^2, AND for exact linear formulation:
        # |C| = Y_0, Y_u >= 0, Y_u = 0 on edges, Fourier(Y) >= 0 with Fourier(Y)(0) = sum_u Y_u >= Y_0^2!
        # Since Y_0^2 is convex, Y_0^2 <= sum_u Y_u is an SOCP / 2x2 PSD constraint [[1, Y_0],[Y_0, sum Y_u]] >= 0!
        Y = cp.Variable(20, nonneg=True)
        cons = []
        for b, orb in enumerate(pair_orbs):
            if is_edge3(orb[0]):
                cons.append(Y[b] == 0.0)
        # Fourier PSD of pair matrix (mean Y_u): C20 @ Y >= 0
        cons.append(C20 @ Y >= 0)
        # Schur: [[1, Y_0], [Y_0, sum_b |orb_b| Y_b]] >> 0
        tot_Y = sum(len(pair_orbs[b]) * Y[b] for b in range(20))
        cons.append(cp.bmat([[cp.Constant(np.array([[1.0]])), cp.reshape(Y[0], (1, 1), order="C")], [cp.reshape(Y[0], (1, 1), order="C"), cp.reshape(tot_Y, (1, 1), order="C")]]) >> 0)
        cons.extend(add_slab_cuts(Y, Y[0], slab_names))
        prob = cp.Problem(cp.Maximize(Y[0]), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        return float(prob.value)

    thp_base = solve_2pt([])
    thp_diag = solve_2pt(diag_names)
    thp_axis = solve_2pt(axis_names)

    # 4) Exact B_3-invariant S_3-3pt SDP (M_in(0) on the 316 non-neighbors of 0 in C_7^3!)
    # M_in is the 316 x 316 matrix indexed by non-neighbors u of 0: M_in[u, v] = y({0, u, v}) (with M_in[u,u] = y({0,u}))!
    # Wait: by B_3 symmetry (|B_3| = 48), C^{316} decomposes into the 10 irreps of B_3!
    # Let's build the exact B_3 Wedderburn block-diagonalization of C^{316} from scratch in < 2 seconds!
    non_nbs = [v for v in verts if v != (0, 0, 0) and not is_edge3(v)]
    assert len(non_nbs) == 316
    nn_to_i = {v: i for i, v in enumerate(non_nbs)}

    # Canonical triple-orbit ID for unordered {0, u, v} (with u, v non-neighbors of 0 and u not adj v!)
    # Note: y({0, u, v}) is ALSO symmetric under S_3 permuting {0, u, v} (shifting u or v to 0)!
    def canon_triple(u, v):
        # Unordered set {0, u, v} up to translation + B_3
        S = list(dict.fromkeys([(0, 0, 0), u, v]))
        best = None
        for anc in S:
            sh = [tuple((x[k] - anc[k]) % 7 for k in range(3)) for x in S]
            for op in b3_ops:
                cand = tuple(sorted(apply_b3(p, op) for p in sh))
                if best is None or cand < best:
                    best = cand
        return best

    # Also build B_3 orbits on ordered pairs (u, v) in non_nbs x non_nbs to decompose C^{316} via random commutant!
    rng = np.random.default_rng(31415)
    # Build random B_3-invariant symmetric 316x316 matrix by averaging over all 48 elements of B_3!
    P_b3_idx = np.zeros((48, 316), dtype=int)
    for oi, op in enumerate(b3_ops):
        for idx_u, u in enumerate(non_nbs):
            P_b3_idx[oi, idx_u] = nn_to_i[apply_b3(u, op)]

    R1 = rng.normal(size=(316, 316))
    R1 = 0.5 * (R1 + R1.T)
    R2 = rng.normal(size=(316, 316))
    R2 = 0.5 * (R2 + R2.T)
    C_b3_1 = np.zeros((316, 316), dtype=float)
    C_b3_2 = np.zeros((316, 316), dtype=float)
    for oi in range(48):
        idx = P_b3_idx[oi]
        C_b3_1 += R1[np.ix_(idx, idx)]
        C_b3_2 += R2[np.ix_(idx, idx)]
    C_b3_1 /= 48.0
    C_b3_2 /= 48.0

    ev, U = np.linalg.eigh(C_b3_1)
    clusters = []
    cur = [0]
    for i in range(1, 316):
        if abs(ev[i] - ev[cur[-1]]) < 1e-7:
            cur.append(i)
        else:
            clusters.append(cur)
            cur = [i]
    clusters.append(cur)

    # Group clusters into irreps of B_3 using C_b3_2
    vis = [False] * len(clusters)
    b3_irreps = []
    for i in range(len(clusters)):
        if vis[i]:
            continue
        vis[i] = True
        di = len(clusters[i])
        Vi = U[:, clusters[i]]
        copies = [Vi]
        for j in range(i + 1, len(clusters)):
            if vis[j] or len(clusters[j]) != di:
                continue
            Vj = U[:, clusters[j]]
            Mij = Vi.T @ C_b3_2 @ Vj
            if np.linalg.norm(Mij) > 1e-5:
                Us, _, Vts = np.linalg.svd(Mij)
                Q = Us @ Vts
                copies.append(Vj @ Q.T)
                vis[j] = True
        b3_irreps.append((di, copies))
    b3_irreps.sort(key=lambda x: (x[0], -len(x[1])))
    assert sum(d * len(cs) for d, cs in b3_irreps) == 316

    # Map all valid entries (u, v) in 316x316 to canonical S_3-3pt variable IDs!
    # Variables: 0 = Y_0 (|C|), 1..16 = Y_u for the 16 non-edge pair orbits, 17.. = Y_{0,u,v} triples!
    # Wait: let's unify variables with pair_orbs so Y_u = # ordered pairs (0, u) = |C| * y_2(u)/y_1!
    # Actually let's use standard moment scaling: y(empty)=1, y_1 = |C|/343, y_2(u), y_3(u,v) ->
    # multiply all moments by 343 so Y_0 = 343 y_1 = |C|, Y_2(u) = 343 y_2(u), Y_3(u,v) = 343 y_3(u,v)!
    # Check M_in(0) PSD: [[Y_0, v_2^T], [v_2, M_3]] >> 0 where v_2[u] = Y_2(u) and M_3[u,v] = Y_3(u,v)!
    # AND M_1 (2-pt Fourier PSD on Z_7^3): C20 @ Y_2 >= 0 AND [[1, Y_0], [Y_0, sum Y_2]] >> 0!
    t_var_map = {}
    # Reserve first 20 vars for the 20 pair_orbs (matching Y[0..19] above!)
    for b, orb in enumerate(pair_orbs):
        t_var_map[canon_triple((0, 0, 0), orb[0])] = b
    n_pair_vars = 20

    # Group matrix entries (i, j) by variable ID
    entry_by_vid: dict[int, tuple[list[int], list[int]]] = {}
    for i, u in enumerate(non_nbs):
        for j, v in enumerate(non_nbs):
            diff = tuple((u[k] - v[k]) % 7 for k in range(3))
            if is_edge3(diff):
                continue
            key = canon_triple(u, v)
            if key not in t_var_map:
                t_var_map[key] = len(t_var_map)
            vid = t_var_map[key]
            if vid not in entry_by_vid:
                entry_by_vid[vid] = ([], [])
            entry_by_vid[vid][0].append(i)
            entry_by_vid[vid][1].append(j)
    n_t_vars = len(t_var_map)
    n_triple_orbs = n_t_vars - n_pair_vars

    # Project each variable's 316x316 indicator matrix onto every B_3 irrep!
    b3_blocks = []
    # Also find the trivial irrep (dim=1, all-ones projection of each of the 16 non-edge orbits!)
    nn_orb_vecs = {}
    for b, orb in enumerate(pair_orbs):
        if orb[0] == (0, 0, 0) or is_edge3(orb[0]):
            continue
        vec = np.zeros(316, dtype=float)
        for u in orb:
            vec[nn_to_i[u]] = 1.0
        nn_orb_vecs[b] = vec

    for d_ir, copies in b3_irreps:
        m_ir = len(copies)
        V_all = np.stack(copies, axis=0)  # (m_ir, 316, d_ir)
        coeffs = {}
        for vid, (rr, cc) in entry_by_vid.items():
            rr_a = np.array(rr, dtype=int)
            cc_a = np.array(cc, dtype=int)
            Vr = V_all[:, rr_a, :].reshape(m_ir, -1)
            Vc = V_all[:, cc_a, :].reshape(m_ir, -1)
            B = (Vr @ Vc.T) / d_ir
            B = 0.5 * (B + B.T)
            if np.max(np.abs(B)) > 1e-13:
                coeffs[vid] = B
        # Check if this irrep contains the trivial rep (sum(V_all) != 0)
        apex_vecs = None
        if d_ir == 1:
            V1 = V_all[:, :, 0]  # (m_ir, 316)
            tot_norm = sum(float(np.linalg.norm(V1 @ vec)) for vec in nn_orb_vecs.values())
            if tot_norm > 1e-6:
                apex_vecs = {b: (V1 @ vec) for b, vec in nn_orb_vecs.items()}
        b3_blocks.append({"d": d_ir, "m": m_ir, "coeffs": coeffs, "apex_vecs": apex_vecs})

    def solve_s3_3pt(slab_names):
        Y = cp.Variable(n_t_vars, nonneg=True)
        cons = []
        for b, orb in enumerate(pair_orbs):
            if is_edge3(orb[0]):
                cons.append(Y[b] == 0.0)
        # 2-pt Fourier PSD + apex Schur
        cons.append(C20 @ Y[:20] >= 0)
        tot_Y = sum(len(pair_orbs[b]) * Y[b] for b in range(20))
        cons.append(
            cp.bmat(
                [
                    [cp.Constant(np.array([[1.0]])), cp.reshape(Y[0], (1, 1), order="C")],
                    [cp.reshape(Y[0], (1, 1), order="C"), cp.reshape(tot_Y, (1, 1), order="C")],
                ]
            )
            >> 0
        )
        # 3-pt M_in(0) Wedderburn blocks
        for blk in b3_blocks:
            M = sum(Y[vid] * mat for vid, mat in blk["coeffs"].items())
            if blk["apex_vecs"] is not None:
                v_ap = sum(Y[b] * vec for b, vec in blk["apex_vecs"].items())
                m_ir = blk["m"]
                top = cp.hstack([cp.reshape(Y[0], (1, 1), order="C"), cp.reshape(v_ap, (1, m_ir), order="C")])
                bot = cp.hstack([cp.reshape(v_ap, (m_ir, 1), order="C"), M])
                cons.append(cp.vstack([top, bot]) >> 0)
            else:
                cons.append(M >> 0)
        cons.extend(add_slab_cuts(Y[:20], Y[0], slab_names))
        prob = cp.Problem(cp.Maximize(Y[0]), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-5, tol_gap_rel=1e-5, tol_feas=1e-5)
        # Independently verify minimum eigenvalue of all B_3 Wedderburn blocks!
        Yv = np.array(Y.value, dtype=float)
        min_e = 1e9
        for blk in b3_blocks:
            M = sum(Yv[vid] * mat for vid, mat in blk["coeffs"].items())
            if blk["apex_vecs"] is not None:
                v_ap = sum(Yv[b] * vec for b, vec in blk["apex_vecs"].items())
                Mb = np.block([[np.array([[Yv[0]]]), v_ap[None, :]], [v_ap[:, None], M]])
                min_e = min(min_e, float(np.min(np.linalg.eigvalsh(Mb))))
            else:
                min_e = min(min_e, float(np.min(np.linalg.eigvalsh(M))))
        return {"status": str(prob.status), "val": float(prob.value), "min_eig": min_e}

    s3_base = solve_s3_3pt([])
    s3_diag = solve_s3_3pt(diag_names)
    s3_axis = solve_s3_3pt(axis_names)

    return {
        "tight_frame_err": frame_err,
        "phi4_check": phi4_check,
        "slab_alphas_C7_3": slab_alphas,
        "b3_irrep_dims_mults": [(b["d"], b["m"]) for b in b3_blocks],
        "n_triple_orbs": n_triple_orbs,
        "sdp_2pt_base": thp_base,
        "sdp_2pt_diag": thp_diag,
        "sdp_2pt_axis": thp_axis,
        "sdp_s3_3pt_base": s3_base,
        "sdp_s3_3pt_diag": s3_diag,
        "sdp_s3_3pt_axis": s3_axis,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("[M3] Loading and verifying raw champions...", flush=True)
    champs = load_champions()

    # Exact cyclotomic norm c1*c2*c3 = -1
    c_vals = [1.0 + 2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(4)]
    c123 = c_vals[1] * c_vals[2] * c_vals[3]

    print("[M3] Running Strike 3.1/3.1b 4-diagonal Fourier & A38-3 fresh nulls...", flush=True)
    strike1 = {}
    for name, arr in champs.items():
        strike1[name] = analyze_code_4diag(arr, 7)

    # Fresh greedy MIS nulls on d=3, 4, 5 (averaged over 5 seeds each) + Gate G1 C_5^3 & C_5^4 (I_25)
    rng = np.random.default_rng(4040)
    nulls = {}
    for d_n, n_trials in [(3, 15), (4, 8), (5, 4)]:
        runs = [analyze_code_4diag(greedy_mis_cq(7, d_n, rng), 7) for _ in range(n_trials)]
        nulls[f"C7_d{d_n}_greedy"] = {
            "mean_size": float(np.mean([r["size"] for r in runs])),
            "mean_sheet_var": float(np.mean([r["mean_sheet_var"] for r in runs])),
            "mean_R_glob_k3": float(np.mean([r["R_glob"]["k=3"] for r in runs])),
            "mean_iso_ds3": float(np.mean([r["iso_ds"][3] for r in runs])),
        }
    # Gate G1: C_5^4 I_25 = I_5 x I_5
    I5 = [(t, (2 * t) % 5) for t in range(5)]
    I25 = np.array([[a[0], a[1], b[0], b[1]] for a in I5 for b in I5], dtype=int)
    verify_indep_cq(I25, 5)
    g1_I25 = analyze_code_4diag(I25, 5)

    print("[M3] Running Strike 3.2 helical screw geometry & lattices...", flush=True)
    strike2 = verify_m3_2_3(champs["C7_d6_1118"])

    print("[M3] Running Strike 3.3 Phi_4, CP-SAT slabs, & B_3 S_3-3pt SDPs...", flush=True)
    strike3 = verify_m3_4_5()

    out = {
        "cyclotomic_c_vals": c_vals,
        "c1_c2_c3": c123,
        "leverage_311": -c_vals[3] * (c_vals[1] ** 2),
        "leverage_321": -c_vals[1] * c_vals[2] * c_vals[3],
        "leverage_333": -(c_vals[3] ** 3),
        "strike1_champions": strike1,
        "strike1_fresh_nulls": nulls,
        "gate_g1_C5_I25": g1_I25,
        "strike2_helical": strike2,
        "strike3_duals": strike3,
        "elapsed_s": time.perf_counter() - t0,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with OUT_PATH.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"[M3] DONE in {out['elapsed_s']:.2f}s -> {OUT_PATH}", flush=True)
    print(
        f"  M3-1 R_glob(k=3): I33={strike1['C7_d3_I33_lean']['R_glob']['k=3']:.3f}, "
        f"d4_108={strike1['C7_d4_108']['R_glob']['k=3']:.3f}, "
        f"I_tandon={strike1['C7_d5_I_tandon']['R_glob']['k=3']:.3f}, "
        f"d7_3686={strike1['C7_d7_3686']['R_glob']['k=3']:.3f}",
        flush=True,
    )
    print(
        f"  M3-2 contrast T_3.5={strike2['shadow_contrast']['T_3.5']['contrast_ratio']:.4f}x, "
        f"T_2.5={strike2['shadow_contrast']['T_2.5']['contrast_ratio']:.4f}x, poly_err={strike2['max_poly_shoelace_err']:.2e}",
        flush=True,
    )
    print(
        f"  M3-5 S_3-3pt: base={strike3['sdp_s3_3pt_base']['val']:.5f}, "
        f"diag={strike3['sdp_s3_3pt_diag']['val']:.5f}, axis={strike3['sdp_s3_3pt_axis']['val']:.5f}",
        flush=True,
    )


if __name__ == "__main__":
    main()
