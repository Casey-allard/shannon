#!/home/callard/shannon/.venv/bin/python -B
"""
Probe S2A: Saturn Potential-Vorticity / Void-Fluid Contour Analysis &
Odd-Parity Void-Fluid / Local-Patch SDP on C_5^d, C_6^d, C_7^d, C_10^d.

CPU-only (12 threads). Writes probeS2A_out.json in the same directory.
"""
import os
os.environ["OMP_NUM_THREADS"] = "12"
os.environ["OPENBLAS_NUM_THREADS"] = "12"
os.environ["MKL_NUM_THREADS"] = "12"

import json
import math
import re
import time
from collections import Counter, deque
from pathlib import Path

import numpy as np
import cvxpy as cp

OUT_DIR = Path("/home/callard/shannon/research/04_specialized_attacks/saturn_geometry_c7/saturn_dual")
LEAN_SMALL_POWERS = Path("/home/callard/shannon/ShannonC7/SmallPowers.lean")


# ---------------------------------------------------------------------------
# 1. Lean Trie7 Parser (read-only extraction of exact C_7^{3,4,5} witnesses)
# ---------------------------------------------------------------------------
def parse_trie7_expr(expr_str: str, depth: int):
    """Parse a Lean `Trie7 depth` S-expression into a list of tuples in Z_7^depth."""
    tokens = re.findall(r"\.node|\.leaf|\.empty|\(|\)", expr_str)
    pos = 0

    def parse_node(d: int):
        nonlocal pos
        if pos >= len(tokens):
            raise ValueError("Unexpected EOF in Trie7")
        tok = tokens[pos]
        if tok == "(":
            pos += 1
            res = parse_node(d)
            if tokens[pos] != ")":
                raise ValueError(f"Expected ')', got {tokens[pos]} at {pos}")
            pos += 1
            return res
        elif tok == ".empty":
            pos += 1
            return []
        elif tok == ".leaf":
            pos += 1
            if d != 0:
                raise ValueError(f".leaf at depth {d}")
            return [()]
        elif tok == ".node":
            pos += 1
            if d <= 0:
                raise ValueError(f".node at depth {d}")
            pts = []
            for digit in range(7):
                sub = parse_node(d - 1)
                for t in sub:
                    pts.append((digit,) + t)
            return pts
        else:
            raise ValueError(f"Unexpected token {tok} at {pos}")

    res = parse_node(depth)
    return res


def extract_lean_def(text: str, def_name: str) -> str:
    """Extract the RHS of `def <def_name> : ... := <rhs>` up to the next top-level decl."""
    pat = re.compile(rf"^def\s+{re.escape(def_name)}\s*:[^\n]*:=\s*\n?(.*?)(?=\n(?:def|theorem|private|/--|#|\Z))",
                     re.MULTILINE | re.DOTALL)
    m = pat.search(text)
    if not m:
        raise RuntimeError(f"Could not find def {def_name} in {LEAN_SMALL_POWERS}")
    return m.group(1)


def load_c7_lean_witnesses():
    text = LEAN_SMALL_POWERS.read_text(encoding="utf-8")
    w3 = parse_trie7_expr(extract_lean_def(text, "c7Pow3Trie"), 3)
    w4 = parse_trie7_expr(extract_lean_def(text, "c7Pow4Trie"), 4)
    w5 = []
    for s_idx in range(7):
        sub = parse_trie7_expr(extract_lean_def(text, f"ps367Slice{s_idx}"), 4)
        for t in sub:
            w5.append((s_idx,) + t)
    assert len(w3) == 33, f"Expected 33, got {len(w3)}"
    assert len(w4) == 108, f"Expected 108, got {len(w4)}"
    assert len(w5) == 367, f"Expected 367, got {len(w5)}"
    return w3, w4, w5


def find_c7_pow2_witness():
    """Find an exact 10-element independent set in C_7^2 (exact alpha(C_7^2) = 10)."""
    # Classic exact 10-set in C_7^2 via backtracking/orbit construction
    pts = [(i, j) for i in range(7) for j in range(7)]
    adj = {}
    for u in pts:
        adj[u] = set()
        for v in pts:
            if u != v and all(min((u[k] - v[k]) % 7, (v[k] - u[k]) % 7) <= 1 for k in range(2)):
                adj[u].add(v)
    # Use known Baumert-McEliece-Rodemich-Rumsey 10-set or fast exact search
    best = []
    def bt(cand, chosen):
        nonlocal best
        if len(chosen) == 10:
            best = list(chosen)
            return True
        if len(chosen) + len(cand) < 10:
            return False
        for idx, u in enumerate(cand):
            nxt = [v for v in cand[idx + 1:] if v not in adj[u]]
            chosen.append(u)
            if bt(nxt, chosen):
                return True
            chosen.pop()
        return False
    # Fix (0,0) by vertex transitivity
    cand0 = [v for v in pts if v != (0, 0) and v not in adj[(0, 0)]]
    ok = bt(cand0, [(0, 0)])
    assert ok and len(best) == 10
    return best


def verify_indep_and_tiles(S, n, d):
    """Verify S is independent in C_n^d and its 2^d-tiles are strictly pairwise disjoint."""
    S_set = set(S)
    assert len(S_set) == len(S), "Duplicate points in S"
    grid = np.zeros((n,) * d, dtype=np.int8)
    # Build offsets {0,1}^d
    offsets = []
    for mask in range(1 << d):
        offsets.append(tuple((mask >> k) & 1 for k in range(d)))
    for x in S:
        for off in offsets:
            p = tuple((x[k] + off[k]) % n for k in range(d))
            if grid[p] != 0:
                raise AssertionError(f"Tile overlap at {p} for C_{n}^{d}")
            grid[p] = 1
    assert int(grid.sum()) == (1 << d) * len(S)
    return grid


# ---------------------------------------------------------------------------
# 2. Exact Void-Fluid Contour, Parity, Connected Components, and RSM Analysis
# ---------------------------------------------------------------------------
def lovasz_theta_cycle(n: int) -> float:
    if n % 2 == 0:
        return n / 2.0
    c = math.cos(math.pi / n)
    return (n * c) / (1.0 + c)


def analyze_void_fluid(name: str, n: int, d: int, S):
    tile_grid = verify_indep_and_tiles(S, n, d)
    void_grid = (1 - tile_grid).astype(np.int8)
    N = n ** d
    num_tiles = len(S)
    tile_vol = (1 << d) * num_tiles
    void_vol = int(void_grid.sum())
    assert void_vol == N - tile_vol

    rho = void_vol / N
    th = lovasz_theta_cycle(n)
    rho_lovasz = 1.0 - (2.0 * th / n) ** d

    # 1. Odd-parity 1D-line void histograms across all d * n^{d-1} axis lines
    line_hist = Counter()
    line_densities = []
    for axis in range(d):
        sums = void_grid.sum(axis=axis).ravel()
        for val in sums:
            ival = int(val)
            line_hist[ival] += 1
            line_densities.append(ival / n)
    total_lines = d * (n ** (d - 1))
    assert sum(line_hist.values()) == total_lines
    line_densities = np.array(line_densities, dtype=np.float64)
    z_line = float(np.var(line_densities))
    excess_line_frac = float(sum(cnt for k, cnt in line_hist.items() if k >= 3) / total_lines)
    parity_ok = all((k % 2) == (n % 2) for k in line_hist.keys())

    # 2. Void-fluid connected components, isolated void fraction, void-void L1 edges
    # Build flat index representation for fast BFS on up to 7^5 = 16,807 vertices
    void_flat = void_grid.ravel()
    strides = [n ** (d - 1 - k) for k in range(d)]

    def neighbors_l1(idx):
        coords = []
        rem = idx
        for s in strides:
            coords.append(rem // s)
            rem %= s
        nbrs = []
        for k in range(d):
            c = coords[k]
            s = strides[k]
            # +1 mod n
            c_plus = (c + 1) % n
            nbrs.append(idx + (c_plus - c) * s)
            # -1 mod n
            c_minus = (c - 1) % n
            nbrs.append(idx + (c_minus - c) * s)
        return nbrs

    visited = np.zeros(N, dtype=np.bool_)
    comp_sizes = []
    vv_deg_sum = 0
    isolated_voids = 0

    for idx in np.flatnonzero(void_flat):
        idx = int(idx)
        # Count L1 void neighbors for degree
        deg = 0
        for nb in neighbors_l1(idx):
            if void_flat[nb]:
                deg += 1
        vv_deg_sum += deg
        if deg == 0:
            isolated_voids += 1
        if not visited[idx]:
            q = deque([idx])
            visited[idx] = True
            csz = 0
            while q:
                u = q.popleft()
                csz += 1
                for nb in neighbors_l1(u):
                    if void_flat[nb] and not visited[nb]:
                        visited[nb] = True
                        q.append(nb)
            comp_sizes.append(csz)

    comp_sizes.sort(reverse=True)
    vv_edges_l1 = vv_deg_sum // 2
    num_comps = len(comp_sizes)
    largest_comp = comp_sizes[0] if comp_sizes else 0
    iso_frac = (isolated_voids / void_vol) if void_vol > 0 else 0.0
    giant_frac = (largest_comp / void_vol) if void_vol > 0 else 0.0
    avg_vv_deg = (vv_deg_sum / void_vol) if void_vol > 0 else 0.0

    # 3. Discrete contour perimeter-to-volume & RSM invariants
    # Each void vertex has 2d L1 neighbors; perimeter = 2d*|E_S| - 2*|E_vv|
    perimeter = 2 * d * void_vol - 2 * vv_edges_l1
    perim_to_vol = (perimeter / void_vol) if void_vol > 0 else 0.0
    r_iso = (perimeter / (2 * d * void_vol)) if void_vol > 0 else 0.0
    z_pv = rho * (1.0 - rho)
    if 0.0 < rho < 1.0:
        s_rsm_nats = -(rho * math.log(rho) + (1.0 - rho) * math.log(1.0 - rho))
        s_rsm_bits = s_rsm_nats / math.log(2.0)
    else:
        s_rsm_nats = 0.0
        s_rsm_bits = 0.0
    d_grad = perimeter / N

    return {
        "name": name,
        "n": n,
        "d": d,
        "N": N,
        "alpha_S": num_tiles,
        "tile_vol": tile_vol,
        "void_vol": void_vol,
        "rho": round(rho, 8),
        "rho_lovasz": round(rho_lovasz, 8),
        "rho_excess_over_lovasz": round(rho - rho_lovasz, 8),
        "parity_all_lines_ok": parity_ok,
        "total_1d_lines": total_lines,
        "line_void_histogram": {str(k): int(v) for k, v in sorted(line_hist.items())},
        "excess_line_frac_ge3": round(excess_line_frac, 8),
        "void_l1_components": num_comps,
        "largest_component": largest_comp,
        "top5_components": comp_sizes[:5],
        "isolated_voids": isolated_voids,
        "isolated_void_frac": round(iso_frac, 8),
        "giant_comp_frac": round(giant_frac, 8),
        "void_void_l1_edges": vv_edges_l1,
        "avg_void_l1_deg": round(avg_vv_deg, 8),
        "contour_perimeter": perimeter,
        "perimeter_to_vol": round(perim_to_vol, 8),
        "max_possible_perim_to_vol": 2 * d,
        "compactness_R_iso": round(r_iso, 8),
        "rsm_casimir_C1_C2": round(rho, 8),
        "rsm_pv_enstrophy_Z": round(z_pv, 8),
        "rsm_entropy_nats": round(s_rsm_nats, 8),
        "rsm_entropy_bits": round(s_rsm_bits, 8),
        "rsm_line_enstrophy_Z_line": round(z_line, 8),
        "rsm_dirichlet_energy": round(d_grad, 8),
    }


# ---------------------------------------------------------------------------
# 3. Odd-Parity Void-Fluid LP & Coupled Moment SDP on C_5^d and C_7^d
# ---------------------------------------------------------------------------
def solve_void_fluid_moment_sdp(n: int, d: int, add_odd_parity_1d: bool = True,
                                add_quad_odd_parity: bool = True,
                                add_2d_slice_floor: bool = False,
                                alpha_2d: int = None):
    """
    Solve the Z_n^d-invariant Lovasz-Schrijver moment SDP coupled with exact
    void-fluid odd-parity constraints in Fourier space.

    Variables:
      c >= 0: vertex density E[1_{0 in S}] = E[|S|] / n^d
      f[x] >= 0 for x in Z_n^d: pair density E[1_{0 in S} 1_{x in S}]
        with f[0] = c, f[x] = 0 for x in N_{C_n^d}(0), f[x] = f[-x].
    PSD moment matrix M = [[1, c 1^T], [c 1, F]] >= 0 is equivalent (via Z_n^d DFT) to:
      hat{f}[0] >= n^d * c^2   (SOCP / quad_over_lin constraint!)
      hat{f}[k] >= 0           for all k != 0.

    Void-fluid pair correlation:
      g[delta] = E[e_0 e_delta] = 1 - 2^{d+1} c + (f * w)[delta]
      where w[r] = |{(t, s) in {0,1}^d x {0,1}^d : t - s = r mod n}|.
    Constraints:
      - g[delta] >= 0 for all delta (void-void nonnegativity)
      - 1D odd-parity linear: rho = 1 - 2^d c >= 1/n
      - 1D odd-parity quadratic: E[(|E cap L| - 1)(|E cap L| - 3)] >= 0
          <=> n * sum_{r=0}^{n-1} g[r e_a] - 4 n rho + 3 >= 0   for each axis a
      - Optional 2D slice floor (if d >= 2): rho >= 1 - 4 * alpha(C_n^2) / n^2.
    """
    N = n ** d
    # Build coordinate arrays and symmetry orbits under negation x <-> -x (and coordinate perms)
    # For speed, group by canonical orbit under coordinate permutations + coordinate reflections!
    # Wait: tile autocorrelation w[r] = prod_k (2 if r_k=0 else 1 if r_k in {1, n-1} else 0)
    # is invariant under ALL coordinate permutations AND sign flips r_k -> -r_k mod n!
    # So the entire problem is B_d (hyperoctahedral group) invariant!
    shape = (n,) * d
    coords = np.indices(shape).reshape(d, -1).T  # (N, d)

    def canon(pt):
        # Canonical representative under signed permutations (B_d)
        folded = tuple(sorted(min(int(c), n - int(c)) for c in pt))
        return folded

    orbit_map = {}
    orbit_list = []
    idx_to_orb = np.empty(N, dtype=np.int32)
    for idx in range(N):
        key = canon(coords[idx])
        if key not in orbit_map:
            orbit_map[key] = len(orbit_list)
            orbit_list.append(key)
        idx_to_orb[idx] = orbit_map[key]

    num_orbs = len(orbit_list)
    orb_sizes = np.bincount(idx_to_orb, minlength=num_orbs)

    # Identify zero orbit and adjacent orbits (max_k min(c_k, n-c_k) <= 1, not all 0)
    zero_orb = orbit_map[(0,) * d]
    adj_orbs = []
    for o_idx, key in enumerate(orbit_list):
        if o_idx != zero_orb and max(key) <= 1:
            adj_orbs.append(o_idx)

    # Build B_d-reduced DFT matrix: for each unique frequency orbit k_key,
    # hat{f}(k) = sum_{o} C[k_orb, o] * f_orb[o]
    # where C[k_orb, o] = sum_{x in orb(o)} cos(2*pi * (k . x) / n)
    # Since f is even (invariant under x -> -x), DFT is purely real!
    C_dft = np.zeros((num_orbs, num_orbs), dtype=np.float64)
    # Pick one representative k for each orbit
    orb_rep = [None] * num_orbs
    orb_members = [[] for _ in range(num_orbs)]
    for idx in range(N):
        o = idx_to_orb[idx]
        orb_members[o].append(coords[idx])
        if orb_rep[o] is None:
            orb_rep[o] = coords[idx]

    for k_o in range(num_orbs):
        k_vec = orb_rep[k_o]
        for x_o in range(num_orbs):
            pts_x = np.array(orb_members[x_o], dtype=np.float64)
            dots = pts_x @ k_vec
            C_dft[k_o, x_o] = np.sum(np.cos(2.0 * np.pi * dots / n))

    # Build tile autocorrelation kernel w[r] in Fourier space:
    # hat{w}(k) = |sum_{t in {0,1}^d} omega^{-k.t}|^2 = prod_{j=0}^{d-1} (2 + 2 cos(2*pi k_j / n))
    w_hat_orb = np.zeros(num_orbs, dtype=np.float64)
    for k_o in range(num_orbs):
        k_vec = orb_rep[k_o]
        val = 1.0
        for kj in k_vec:
            val *= (2.0 + 2.0 * math.cos(2.0 * math.pi * kj / n))
        w_hat_orb[k_o] = val

    # Inverse DFT for (f * w)[delta] at each orbit representative delta:
    # (f * w)[delta] = (1/N) sum_{k} hat{f}(k) hat{w}(k) cos(2*pi k.delta / n)
    #                = (1/N) sum_{k_o} hat{f}_orb[k_o] * w_hat_orb[k_o] * C_dft[delta_o, k_o]
    # Wait: sum_{k in orb(k_o)} cos(2*pi k.delta / n) = C_dft[delta_o, k_o] (by symmetry of C_dft!)
    # Let's double check: C_dft[k_o, x_o] = sum_{x in orb(x_o)} cos(2*pi k_rep . x / n).
    # So sum_{k in orb(k_o)} cos(2*pi delta_rep . k / n) = C_dft[delta_o, k_o]. Exact!
    W_conv = (C_dft * w_hat_orb[None, :]) @ C_dft / N  # maps f_orb -> (f * w)_orb

    # 1D axis line sum of g[r e_0] for r = 0..n-1:
    # Each r corresponds to orbit canon((r, 0, ..., 0))
    line_orbs = [orbit_map[canon((r,) + (0,) * (d - 1))] for r in range(n)]

    # Build CVXPY problem
    f_orb = cp.Variable(num_orbs, nonneg=True)
    c = f_orb[zero_orb]
    f_hat = C_dft @ f_orb

    constraints = []
    # f[x] = 0 on neighbors
    for o in adj_orbs:
        constraints.append(f_orb[o] == 0)
    # PSD moment matrix: f_hat[0] >= N * c^2 and f_hat[k] >= 0 for k != 0
    constraints.append(f_hat[zero_orb] >= N * cp.square(c))
    for k_o in range(num_orbs):
        if k_o != zero_orb:
            constraints.append(f_hat[k_o] >= 0)

    # Void-fluid correlation g_orb = 1 - 2^{d+1} c + W_conv @ f_orb
    rho = 1.0 - (1 << d) * c
    g_orb = 1.0 - (1 << (d + 1)) * c + W_conv @ f_orb
    constraints.append(g_orb >= 0)
    constraints.append(rho >= 0)

    if add_odd_parity_1d:
        constraints.append(rho >= 1.0 / n)
    if add_quad_odd_parity:
        line_sum_g = cp.sum([g_orb[o] for o in line_orbs])
        # E[(|E cap L| - 1)(|E cap L| - 3)] = n * sum_r g[r e_0] - 4 n rho + 3 >= 0
        constraints.append(n * line_sum_g - 4.0 * n * rho + 3.0 >= 0)
    if add_2d_slice_floor and d >= 2 and alpha_2d is not None:
        rho_2d_min = 1.0 - (4.0 * alpha_2d) / (n * n)
        constraints.append(rho >= rho_2d_min)

    prob = cp.Problem(cp.Maximize(N * c), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    val = float(prob.value)
    c_val = float(c.value)
    rho_val = 1.0 - (1 << d) * c_val
    g_val = g_orb.value
    quad_slack = float(n * sum(g_val[o] for o in line_orbs) - 4.0 * n * rho_val + 3.0)
    # L1 void-void adjacency correlation g[e_0]
    e0_orb = orbit_map[canon((1,) + (0,) * (d - 1))]
    g_l1_adj = float(g_val[e0_orb])
    return {
        "status": prob.status,
        "num_orbs": num_orbs,
        "ub_alpha": round(val, 8),
        "min_rho": round(rho_val, 8),
        "quad_odd_parity_slack": round(quad_slack, 8),
        "void_l1_pair_corr": round(g_l1_adj, 8),
    }


def check_lovasz_tensor_moment_on_odd_parity(n: int, d_max: int = 6):
    """
    Evaluate the exact Lovasz tensor-power moment matrix M* = (M_1*)^{otimes d}
    on ALL 1D odd-parity constraints (both linear rho >= 1/n and quadratic
    E[(|E cap L|-1)(|E cap L|-3)] >= 0) for d = 1..d_max!
    """
    th = lovasz_theta_cycle(n)
    # 1D optimal Lovasz Schrijver moment f_1(r) for C_n:
    # Solve 1D to get exact f_1(0..n-1)
    # Actually closed form: c_1 = th / n, f_1(0) = th/n, f_1(1) = f_1(n-1) = 0,
    # and sum_r f_1(r) = n * c_1^2 = th^2 / n, with hat{f}_1(k) >= 0.
    # For C_5: f_1 = [sqrt(5)/5, 0, (5-sqrt(5))/10, (5-sqrt(5))/10, 0]? Check sum:
    # sqrt(5)/5 + (5-sqrt(5))/5 = 1 = th^2 / 5!
    # Solve exact 1D SDP via CVXPY to get f_1 to 1e-11 precision:
    f1 = cp.Variable(n, nonneg=True)
    # Symmetric: f1[r] == f1[n-r]
    cons = [f1[1] == 0, f1[n - 1] == 0]
    for r in range(1, n):
        cons.append(f1[r] == f1[n - r])
    # DFT
    ks = np.arange(n)
    C1 = np.cos(2.0 * np.pi * np.outer(ks, ks) / n)
    f1_hat = C1 @ f1
    cons.append(f1_hat[0] >= n * cp.square(f1[0]))
    for k in range(1, n):
        cons.append(f1_hat[k] >= 0)
    prob = cp.Problem(cp.Maximize(n * f1[0]), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    f1_val = np.array(f1.value, dtype=np.float64)
    c1 = f1_val[0]
    # 1D tile autocorrelation w1: w1[0] = 2, w1[1] = w1[n-1] = 1, else 0
    w1 = np.zeros(n)
    w1[0] = 2.0
    w1[1] = 1.0
    w1[n - 1] = 1.0
    # Circular convolution (f1 * w1)[r]
    fw1 = np.array([sum(f1_val[(r - s) % n] * w1[s] for s in range(n)) for r in range(n)])
    # In d dimensions, for the tensor-power moment f_d(x) = prod_j f_1(x_j):
    # (f_d * w_d)(r e_0) = (f1 * w1)[r] * ((f1 * w1)[0])^{d-1}!
    # Wait: (f1 * w1)[0] = 2 f1[0] + f1[1] + f1[n-1] = 2 c_1!
    # So sum_{r=0}^{n-1} (f_d * w_d)(r e_0) = (sum_r (f1 * w1)[r]) * (2 c_1)^{d-1}
    # And sum_r (f1 * w1)[r] = (sum_r f1[r]) * (sum_r w1[r]) = (n c_1^2) * 4 = 4 n c_1^2!
    # Therefore:
    # sum_{r=0}^{n-1} g_d(r e_0) = n (1 - 2^{d+1} c_1^d) + 4 n c_1^2 (2 c_1)^{d-1}
    #                            = n (1 - 2^{d+1} c_1^d + 2^{d+1} c_1^{d+1})!
    # CHECK THAT CLOSED FORM!
    results = []
    for d in range(1, d_max + 1):
        rho_d = 1.0 - (2.0 * c1) ** d
        # Exact tensor-power g_d(r e_0) = 1 - 2^{d+1} c_1^d + fw1[r] * (2 c_1)^{d-1}
        g_line = 1.0 - 2.0 * ((2.0 * c1) ** d) + fw1 * ((2.0 * c1) ** (d - 1))
        min_g_line = float(np.min(g_line))
        sum_g_line = float(np.sum(g_line))
        quad_val = n * sum_g_line - 4.0 * n * rho_d + 3.0
        lin_slack = rho_d - 1.0 / n
        results.append({
            "d": d,
            "vartheta_d": round(th ** d, 8),
            "rho_lovasz": round(rho_d, 8),
            "lin_odd_parity_slack_rho_minus_1_over_n": round(lin_slack, 8),
            "quad_odd_parity_val": round(quad_val, 8),
            "min_g_line": round(min_g_line, 8),
            "satisfies_lin_1d": bool(lin_slack >= -1e-9),
            "satisfies_quad_1d": bool(quad_val >= -1e-9),
        })
    return results


def main():
    t0 = time.time()
    print("=== Probe S2A: Saturn Void-Fluid Contour Analysis ===")

    # 1. Construct exact optimal witnesses
    w_c7_3, w_c7_4, w_c7_5 = load_c7_lean_witnesses()
    w_c7_2 = find_c7_pow2_witness()

    witnesses = [
        ("C5^1", 5, 1, [(0,), (2,)]),
        ("C5^2", 5, 2, [(i, (2 * i) % 5) for i in range(5)]),
        ("C5^3", 5, 3, [(i, (2 * i) % 5, k) for i in range(5) for k in (0, 2)]),
        ("C6^1", 6, 1, [(0,), (2,), (4,)]),
        ("C6^2", 6, 2, [(i, j) for i in (0, 2, 4) for j in (0, 2, 4)]),
        ("C6^3", 6, 3, [(i, j, k) for i in (0, 2, 4) for j in (0, 2, 4) for k in (0, 2, 4)]),
        ("C10^1", 10, 1, [(2 * i,) for i in range(5)]),
        ("C10^2", 10, 2, [(2 * i, 2 * j) for i in range(5) for j in range(5)]),
        ("C7^1", 7, 1, [(0,), (2,), (4,)]),
        ("C7^2", 7, 2, w_c7_2),
        ("C7^3", 7, 3, w_c7_3),
        ("C7^4", 7, 4, w_c7_4),
        ("C7^5", 7, 5, w_c7_5),
    ]

    contour_results = []
    for name, n, d, S in witnesses:
        res = analyze_void_fluid(name, n, d, S)
        contour_results.append(res)
        print(f"  {name:5s}: |S|={res['alpha_S']:4d}, |E_S|={res['void_vol']:5d} "
              f"(rho={res['rho']:.5f}, Lovasz={res['rho_lovasz']:.5f}), "
              f"comps={res['void_l1_components']:4d}, iso={res['isolated_void_frac']:.4f}, "
              f"giant={res['giant_comp_frac']:.4f}, P/V={res['perimeter_to_vol']:.4f}, "
              f"R_iso={res['compactness_R_iso']:.4f}, Z_line={res['rsm_line_enstrophy_Z_line']:.6f}")

    # 2. Odd-Parity 1D & k-Slice Void-Density Crossover Table
    alpha_known = {
        5: {1: 2, 2: 5, 3: 10, 4: 25, 5: 50},
        7: {1: 3, 2: 10, 3: 33, 4: 108, 5: 367},
    }
    crossover_table = {}
    for n in (5, 7):
        th = lovasz_theta_cycle(n)
        rows = []
        for k, ak in alpha_known[n].items():
            rho_min_k = 1.0 - ((2.0 / n) ** k) * ak
            # Find smallest d where rho_lovasz(d) >= rho_min_k
            d_cross = None
            for d in range(1, 25):
                rho_lov = 1.0 - (2.0 * th / n) ** d
                if rho_lov >= rho_min_k - 1e-12:
                    d_cross = d
                    break
            rows.append({
                "patch_dim_k": k,
                "alpha_Cn_k": ak,
                "rho_min_k": round(rho_min_k, 8),
                "crossover_dim_d_star": d_cross,
                "rho_lovasz_at_d_star": round(1.0 - (2.0 * th / n) ** d_cross, 8) if d_cross else None,
            })
        crossover_table[f"C_{n}"] = rows

    # 3. Coupled Odd-Parity Void-Fluid Moment SDP on C_5^{1..4} and C_7^{1..4}
    print("\n=== Coupled Odd-Parity Void-Fluid Moment SDP ===")
    sdp_results = []
    for n, d_list in [(5, [1, 2, 3, 4, 5]), (7, [1, 2, 3, 4, 5])]:
        th = lovasz_theta_cycle(n)
        for d in d_list:
            r_base = solve_void_fluid_moment_sdp(n, d, add_odd_parity_1d=False, add_quad_odd_parity=False)
            r_lin = solve_void_fluid_moment_sdp(n, d, add_odd_parity_1d=True, add_quad_odd_parity=False)
            r_quad = solve_void_fluid_moment_sdp(n, d, add_odd_parity_1d=True, add_quad_odd_parity=True)
            r_2d = solve_void_fluid_moment_sdp(n, d, add_odd_parity_1d=True, add_quad_odd_parity=True,
                                               add_2d_slice_floor=(d >= 2), alpha_2d=alpha_known[n][2])
            lp_1d = ((n - 1.0) / n) * ((n / 2.0) ** d)
            entry = {
                "graph": f"C_{n}^{d}",
                "n": n,
                "d": d,
                "alpha_known": alpha_known[n][d],
                "vartheta_d": round(th ** d, 8),
                "pure_1d_odd_parity_lp": round(lp_1d, 8),
                "sdp_base_schrijver": r_base,
                "sdp_plus_1d_lin_odd_parity": r_lin,
                "sdp_plus_1d_quad_odd_parity": r_quad,
                "sdp_plus_2d_slice_floor": r_2d,
            }
            sdp_results.append(entry)
            print(f"  C_{n}^{d}: alpha={alpha_known[n][d]:4d}, th^d={th**d:9.4f}, "
                  f"LP_1D={lp_1d:9.4f}, SDP_base={r_base['ub_alpha']:9.4f}, "
                  f"SDP+1D_lin={r_lin['ub_alpha']:9.4f}, SDP+1D_quad={r_quad['ub_alpha']:9.4f}, "
                  f"SDP+2D_floor={r_2d['ub_alpha']:9.4f}")

    # 4. Exact Tensor-Power Lovasz Moment Check on Odd-Parity Constraints (d=1..6)
    print("\n=== Lovasz Tensor-Power Moment M* vs Odd-Parity Constraints ===")
    lovasz_tensor_check = {
        "C_5": check_lovasz_tensor_moment_on_odd_parity(5, 6),
        "C_7": check_lovasz_tensor_moment_on_odd_parity(7, 6),
    }
    for gname, rows in lovasz_tensor_check.items():
        print(f"  {gname}:")
        for r in rows:
            print(f"    d={r['d']}: rho*={r['rho_lovasz']:.6f}, lin_slack={r['lin_odd_parity_slack_rho_minus_1_over_n']:+.6f}, "
                  f"quad_val={r['quad_odd_parity_val']:+.6f}, sat_lin={r['satisfies_lin_1d']}, sat_quad={r['satisfies_quad_1d']}")

    out = {
        "meta": {
            "script": "probeS2A_void_fluid_contour.py",
            "elapsed_sec": round(time.time() - t0, 3),
            "threads": 12,
        },
        "contour_analysis": contour_results,
        "void_density_crossover_table": crossover_table,
        "coupled_void_fluid_sdp": sdp_results,
        "lovasz_tensor_moment_odd_parity_check": lovasz_tensor_check,
    }
    out_path = OUT_DIR / "probeS2A_out.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nWrote {out_path} in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
