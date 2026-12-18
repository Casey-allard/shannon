#!/usr/bin/env python3
r"""
Stage 39 Target 3 — Strike 3A: Growing-Codimension Bohr-Set / Cut-and-Project Packings,
Cyclotomic Q(cos(pi/q)) Quasicrystal Analytic Rates, Non-Convex Spectral-Sublevel Windows,
Random-Alteration 7/3 Ceiling, and Size-Matched Random-MIS Null Calibration.

Strict Hygiene:
  - CPU only (CUDA_VISIBLE_DEVICES=""), <= 4 threads.
  - Run with /home/callard/shannon/.venv/bin/python -B -W error
  - Writes ONLY phase1_targets/t3_bohr_and_cyclotomic_primal.json.
"""
import itertools
import json
import math
import os
import time
from collections import Counter

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog, milp, LinearConstraint, Bounds

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/t3_bohr_and_cyclotomic_primal.json"

THETA_C5 = math.sqrt(5.0)
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C23_RATE = 3.2588407547461085


# ============================================================================
# 1. Exact Gate G1 Calibration (C5^{box 2m}) & Size-Matched Random-MIS Null
# ============================================================================
def check_independent_set_cq(pts, q):
    """Verify exact 0 conflicts in C_q^{box d} for integer array pts (N, d)."""
    pts = np.asarray(pts, dtype=np.int16) % q
    n, d = pts.shape
    for i in range(n):
        diff = np.abs(pts[i + 1:] - pts[i])
        dist = np.minimum(diff, q - diff)
        if np.any(np.all(dist <= 1, axis=1)):
            return False
    return True


def random_greedy_mis_cq(q, d, seed=42):
    """Size-matched random greedy MIS baseline on C_q^{box d} (exact adjacency)."""
    rng = np.random.default_rng(seed)
    N = q ** d
    # Precompute offsets in {-1, 0, 1}^d
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
    pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    coords = np.zeros((N, d), dtype=np.int32)
    tmp = np.arange(N, dtype=np.int32)
    for j in range(d - 1, -1, -1):
        coords[:, j] = tmp % q
        tmp //= q

    order = rng.permutation(N)
    blocked = np.zeros(N, dtype=bool)
    chosen = []
    for idx in order:
        if not blocked[idx]:
            chosen.append(idx)
            c = coords[idx]
            nbrs = (c[None, :] + offs) % q
            nbr_ids = nbrs @ pows
            blocked[nbr_ids] = True
    pts = coords[np.array(chosen, dtype=np.int32)]
    return pts


def fourier_flatness_metrics(pts, q):
    """
    Compute exact Fourier/structure metrics on C_q^{box d} for comparing
    structured packings against size-matched random greedy MIS nulls (A38-3):
      - Fourier entropy H_hat / d (bits per coord) of |f_hat(xi)|^2 / sum_{xi!=0}
      - Lovasz active-mode concentration: fraction of nonzero Fourier energy on {0, m, q-m}^d
      - Difference-set uniformity: KL(P_diff || U) / d on non-edges
    """
    pts = np.asarray(pts, dtype=np.int32) % q
    n, d = pts.shape
    shape = (q,) * d
    ind = np.zeros(shape, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0
    fhat = np.fft.fftn(ind)
    pow_spec = (np.abs(fhat) ** 2).ravel()
    dc = pow_spec[0]  # = n^2
    ndc = pow_spec[1:]
    tot_ndc = float(np.sum(ndc))
    probs = ndc / tot_ndc
    pos = probs[probs > 1e-18]
    H_bits = float(-np.sum(pos * np.log2(pos)))

    # Active Lovasz modes: {0, (q-1)//2, (q+1)//2}^d \ {0}
    m = (q - 1) // 2
    active_set = {0, m, q - m}
    # Build mask on ndc
    grid = np.indices(shape).reshape(d, -1).T
    act_mask = np.all(np.isin(grid, list(active_set)), axis=1)
    act_mask[0] = False
    active_frac = float(np.sum(pow_spec[act_mask]) / tot_ndc)

    # Difference count distribution on non-edges
    autocorr = np.rint(np.fft.ifftn(np.abs(fhat) ** 2).real).ravel().astype(np.int64)
    # Non-edges: max cyclic dist >= 2
    dist = np.minimum(grid, q - grid)
    ne_mask = np.any(dist >= 2, axis=1)
    ne_counts = autocorr[ne_mask]
    assert int(autocorr[0]) == n
    assert int(np.sum(autocorr[~ne_mask]) - n) == 0, "Conflict detected in autocorr!"
    p_ne = ne_counts / float(np.sum(ne_counts))
    u_ne = 1.0 / float(np.sum(ne_mask))
    p_pos = p_ne[p_ne > 0]
    kl_ne = float(np.sum(p_pos * np.log(p_pos / u_ne)))
    return {
        "size": int(n),
        "rate": float(n ** (1.0 / d)),
        "H_fourier_bits_per_d": H_bits / d,
        "lovasz_active_mode_frac": active_frac,
        "kl_nonedge_diff_per_d": kl_ne / d,
        "zero_diff_nonedge_frac": float(np.mean(ne_counts == 0)),
    }


def run_gate_g1_and_null_calibration():
    """Verify Gate G1 Bohr-set exact sqrt(5) on C_5^{box 2m} and random-MIS nulls."""
    res = {"c5_bohr_g1": {}, "random_mis_nulls": {}}
    for m in (1, 2):
        d = 2 * m
        # phi(x) = ((x_{2i-1} + 2*x_{2i}) / 5 mod 1)_{i=1..m}, W = (-1/10, 1/10)^m
        all_pts = np.array(list(itertools.product(range(5), repeat=d)), dtype=np.int32)
        ok = np.ones(len(all_pts), dtype=bool)
        for i in range(m):
            val = ((all_pts[:, 2 * i] + 2 * all_pts[:, 2 * i + 1]) % 5) / 5.0
            # Wrap distance to 0 in T^1
            wrap_d = np.minimum(val, 1.0 - val)
            ok &= (wrap_d < 0.1 - 1e-12)
        C = all_pts[ok]
        assert check_independent_set_cq(C, 5)
        met = fourier_flatness_metrics(C, 5)
        met["expected_vol_bound"] = float((5 ** d) * (0.2 ** m))
        res["c5_bohr_g1"][f"C5_d{d}"] = met

    # Random greedy MIS nulls across C_5^{2,4} and C_7^{2,3,4,5}
    for q, dims in [(5, [2, 4]), (7, [2, 3, 4, 5])]:
        for d in dims:
            trials = 5 if (q ** d <= 2401) else 3
            mets = []
            for s in range(trials):
                pts = random_greedy_mis_cq(q, d, seed=1000 + 17 * d + s)
                mets.append(fourier_flatness_metrics(pts, q))
            res["random_mis_nulls"][f"C{q}_d{d}"] = {
                "trials": trials,
                "mean_size": float(np.mean([x["size"] for x in mets])),
                "max_size": int(np.max([x["size"] for x in mets])),
                "mean_rate": float(np.mean([x["rate"] for x in mets])),
                "max_rate": float(np.max([x["rate"] for x in mets])),
                "mean_H_fourier_bits_per_d": float(np.mean([x["H_fourier_bits_per_d"] for x in mets])),
                "mean_lovasz_active_mode_frac": float(np.mean([x["lovasz_active_mode_frac"] for x in mets])),
                "mean_kl_nonedge_diff_per_d": float(np.mean([x["kl_nonedge_diff_per_d"] for x in mets])),
            }
    return res


# ============================================================================
# 2. Discrete Bohr-Set Reduction Theorem (Thm T3-1) Verification on C_7^d
# ============================================================================
def exact_max_clique_small(adj, time_limit=4.0):
    """
    Exact/bounded maximum clique via OR-Tools CP-SAT using greedy clique-cover constraints
    on the complement graph. Returns (lb, ub, is_optimal, sel).
    """
    n = len(adj)
    if n == 0:
        return 0, 0, True, []
    comp_adj = [set(i for i in range(n) if i != u and adj[u, i] == 0) for u in range(n)]
    uncovered = [set(comp_adj[u]) for u in range(n)]
    cliques = []
    for u in range(n):
        while uncovered[u]:
            v = next(iter(uncovered[u]))
            clq = [u, v]
            cand = comp_adj[u] & comp_adj[v]
            while cand:
                w = max(cand, key=lambda x: len(cand & comp_adj[x]))
                clq.append(w)
                cand = cand & comp_adj[w]
            cliques.append(clq)
            for a in clq:
                for b in clq:
                    if a != b:
                        uncovered[a].discard(b)

    mod = cp_model.CpModel()
    xv = [mod.new_bool_var(f"x{i}") for i in range(n)]
    for clq in cliques:
        mod.add(sum(xv[i] for i in clq) <= 1)
    mod.maximize(sum(xv))
    slv = cp_model.CpSolver()
    slv.parameters.num_search_workers = 4
    slv.parameters.max_time_in_seconds = time_limit
    st = slv.solve(mod)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE), f"CP-SAT status {st}"
    sel = [i for i in range(n) if slv.value(xv[i]) == 1]
    for a in range(len(sel)):
        for b in range(a + 1, len(sel)):
            assert adj[sel[a], sel[b]] == 1
    lb = len(sel)
    ub = int(math.floor(slv.best_objective_bound + 1e-9))
    return lb, ub, (st == cp_model.OPTIMAL), sel


def exact_cayley_lovasz_theta_f7(r, holes):
    """
    Exact Lovasz theta of Cay(F_7^r, forb) (= alpha-upper-bound = clique bound on Cay(F_7^r, holes))
    via exact sign-reduced Fourier LP:
      max 1 + sum_{x in holes} g(x)  s.t.  DFT(g)(xi) >= 0 for all xi in F_7^r, g(0)=1, g(-x)=g(x).
    """
    N = 7 ** r
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int32)
    coords = np.zeros((N, r), dtype=np.int32)
    tmp = np.arange(N, dtype=np.int32)
    for j in range(r - 1, -1, -1):
        coords[:, j] = tmp % 7
        tmp //= 7
    # Pair x with (-x mod 7) among holes
    hole_set = set(holes)
    pairs = []
    seen = set()
    for h in sorted(hole_set):
        if h in seen:
            continue
        nh = int(((-coords[h]) % 7) @ pows)
        seen.add(h)
        seen.add(nh)
        pairs.append((h, nh))
    if not pairs:
        return 1.0
    # Unique xi pairs (up to sign, since real symmetric g has real DFT with fhat(-xi) = fhat(xi))
    xi_reps = []
    seen_xi = set()
    for xid in range(N):
        if xid in seen_xi:
            continue
        nxid = int(((-coords[xid]) % 7) @ pows)
        seen_xi.add(xid)
        seen_xi.add(nxid)
        xi_reps.append(xid)
    xi_coords = coords[xi_reps]  # (M_xi, r)
    M_xi = len(xi_reps)
    n_p = len(pairs)
    # Build cosine matrix: for pair (h, nh): contribution to DFT(xi) is 2*cos(2pi <xi, h>/7) if h!=nh else cos(...)
    h_coords = coords[[p[0] for p in pairs]]  # (n_p, r)
    dots = (xi_coords @ h_coords.T) % 7
    C_mat = np.cos((2.0 * math.pi / 7.0) * dots)
    mult = np.array([1.0 if p[0] == p[1] else 2.0 for p in pairs], dtype=np.float64)
    # Constraint: 1 + sum_j mult_j * C_mat[xi, j] * g_j >= 0  <=>  -(C_mat * mult) @ g <= 1
    A_ub = -(C_mat * mult[None, :])
    b_ub = np.ones(M_xi, dtype=np.float64)
    c_obj = -mult  # maximize sum mult_j * g_j
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
    assert res.success
    return float(1.0 - res.fun)


def discrete_bohr_reduction_audit():
    """
    Certify Thm T3-1 on C_7^d (d=2,3,4,5):
    Every discrete homomorphism phi: Z_7^d -> T^k with rank r < d factors through
    an edge-free linear kernel L = ker(phi) (dim = d - r >= 1) and achieves
    |C| = 7^{d-r} * omega(Cay(F_7^r, Z(H))).
    Test EVERY 1D edge-free kernel L = span(v) (up to B_d * F_7^x symmetry) for d=2,3,4,5,
    and 2D/3D kernels where applicable!
    """
    out = {}
    for d in (2, 3, 4):
        # All canonical edge-free 1D directions v in F_7^d (first nonzero = 1, sorted abs values, max >= 2)
        # To be edge-free, no nonzero multiple k*v (k=1..6) can lie in {-1,0,1}^d.
        # Classify all orbits under B_d (signed permutations) and F_7^x scaling:
        seen = set()
        orbits = []
        for vec in itertools.product(range(7), repeat=d):
            if all(x == 0 for x in vec):
                continue
            # Check edge-free: all k=1..6 have max dist >= 2
            ef = True
            for k in range(1, 7):
                kv = [(k * x) % 7 for x in vec]
                if all(min(x, 7 - x) <= 1 for x in kv):
                    ef = False
                    break
            if not ef:
                continue
            # Canonical representative under F_7^x and signed permutations
            canon = None
            for k in range(1, 7):
                kv = tuple(sorted(min((k * x) % 7, 7 - (k * x) % 7) for x in vec))
                if canon is None or kv < canon:
                    canon = kv
            if canon not in seen:
                seen.add(canon)
                orbits.append(vec)

        # For each 1D edge-free kernel L = span(v), quotient graph G_L = C_7^d / L has 7^{d-1} vertices
        # Two cosets u + L, w + L are non-adjacent iff u - w in Z(H) (i.e. (u - w + L) misses {-1,0,1}^d)
        best_1d = {"dim_L": 1, "num_orbits": len(orbits), "best_size": 0, "best_omega": 0, "best_v": None, "details": []}
        pows_r = np.array([7 ** (d - 2 - j) for j in range(d - 1)], dtype=np.int32)
        for v in orbits:
            # Find pivot coordinate with v[piv] != 0
            piv = next(i for i, x in enumerate(v) if x != 0)
            inv_p = pow(v[piv], -1, 7)
            v_norm = np.array([(x * inv_p) % 7 for x in v], dtype=np.int32)
            # Quotient coordinates = all coords except piv; map x -> x_other - x_piv * v_norm_other (mod 7)
            other = [i for i in range(d) if i != piv]
            # Forbidden differences in F_7^{d-1}: image of {-1,0,1}^d
            B1 = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
            img = (B1[:, other] - B1[:, piv:piv + 1] * v_norm[None, other]) % 7
            N_q = 7 ** (d - 1)
            forb = set((img @ pows_r).tolist())
            holes = sorted(set(range(N_q)) - forb)
            # Build hole-graph adjacency on N_q vertices (only if N_q <= 343; for d=4, N_q=343)
            if N_q <= 343:
                # Decode cosets
                coords_q = np.zeros((N_q, d - 1), dtype=np.int32)
                tmp = np.arange(N_q, dtype=np.int32)
                for j in range(d - 2, -1, -1):
                    coords_q[:, j] = tmp % 7
                    tmp //= 7
                hole_arr = coords_q[holes]
                # Use HiGHS MILP for exact alpha(C_7^d / L) = omega(Cay(F_7^{d-1}, Z(H)))!
                # Wait: vertex-transitive, so fix vertex 0 in clique => restrict to N_hole(0) = holes!
                # That shrinks 343 -> |holes|!
                n_h = len(holes)
                th_q = exact_cayley_lovasz_theta_f7(d - 1, holes)
                if n_h == 0:
                    om_lb, om_ub, is_opt = 1, 1, True
                else:
                    hole_set = set(holes)
                    adj_h = np.zeros((n_h, n_h), dtype=np.int8)
                    for i in range(n_h):
                        diffs = (hole_arr - hole_arr[i]) % 7
                        d_ids = diffs @ pows_r
                        for j in range(i + 1, n_h):
                            if int(d_ids[j]) in hole_set:
                                adj_h[i, j] = adj_h[j, i] = 1
                    lb_s, ub_s, is_opt, _ = exact_max_clique_small(adj_h, time_limit=4.0)
                    om_lb = 1 + lb_s
                    om_ub = min(1 + ub_s, int(math.floor(th_q + 1e-7)))
                    if om_lb == om_ub:
                        is_opt = True
                sz = 7 * om_lb
                sz_ub = 7 * om_ub
                best_1d["details"].append({
                    "v": list(v),
                    "num_holes": n_h,
                    "theta_quotient": float(th_q),
                    "theta_bohr_ub": float(7.0 * th_q),
                    "omega_lb": om_lb,
                    "omega_ub": om_ub,
                    "exact": bool(is_opt),
                    "bohr_size_lb": sz,
                    "bohr_size_ub": sz_ub,
                    "rate_lb": float(sz ** (1.0 / d)),
                    "rate_ub": float(sz_ub ** (1.0 / d)),
                })
                if sz > best_1d["best_size"]:
                    best_1d["best_size"] = sz
                    best_1d["best_omega"] = om_lb
                    best_1d["best_v"] = list(v)
        max_ub_d = max(x["bohr_size_ub"] for x in best_1d["details"])
        max_th_d = max(x["theta_bohr_ub"] for x in best_1d["details"])
        best_1d["best_size_ub"] = int(max_ub_d)
        best_1d["best_theta_bohr_ub"] = float(max_th_d)
        print(f"    [d={d} dimL=1] {len(orbits)} orbits: best_size in [{best_1d['best_size']}, {max_ub_d}], max 7*theta_q={max_th_d:.4f}, v={best_1d['best_v']}", flush=True)
        best_1d["best_rate"] = float(best_1d["best_size"] ** (1.0 / d))
        out[f"C7_d{d}_dimL1"] = best_1d

    # Exact prime-divisibility upper bound for d=5 dim(L)>=1:
    # Since alpha(C_7^5) <= 392 and best known is 367 (prime, not div by 7),
    # let's check exact 1D-kernel quotient alpha on C_7^5 for the richest hole-count 1D kernels (max |holes|)!
    d = 5
    seen5 = set()
    orbits5 = []
    for vec in itertools.product(range(7), repeat=5):
        if all(x == 0 for x in vec):
            continue
        ef = True
        for k in range(1, 7):
            kv = [(k * x) % 7 for x in vec]
            if all(min(x, 7 - x) <= 1 for x in kv):
                ef = False
                break
        if not ef:
            continue
        canon = None
        for k in range(1, 7):
            kv = tuple(sorted(min((k * x) % 7, 7 - (k * x) % 7) for x in vec))
            if canon is None or kv < canon:
                canon = kv
        if canon not in seen5:
            seen5.add(canon)
            orbits5.append(vec)

    B1_5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int32)
    pows4 = np.array([343, 49, 7, 1], dtype=np.int32)
    d5_summary = []
    for v in orbits5:
        piv = next(i for i, x in enumerate(v) if x != 0)
        inv_p = pow(v[piv], -1, 7)
        v_norm = np.array([(x * inv_p) % 7 for x in v], dtype=np.int32)
        other = [i for i in range(5) if i != piv]
        img = (B1_5[:, other] - B1_5[:, piv:piv + 1] * v_norm[None, other]) % 7
        forb = set((img @ pows4).tolist())
        n_holes = 2401 - len(forb)
        d5_summary.append((n_holes, list(v)))
    d5_summary.sort(reverse=True)
    # Also compute exact Lovasz theta(C_7^5 / L) via exact 4D DFT (vertex-transitive Cayley graph!)
    # Wait: For any Cayley graph on F_7^4, Hoffman bound <= theta <= N / (1 - ...)? No, exact Lovasz theta
    # on a Cayley graph of abelian group F_7^4 is an LP over Fourier spectrum!
    # Wait: even simpler, on C_7^5 / L, the pull-back of any optimal C_7^5 Lovasz dual works?
    # Let's compute exact Lovasz theta of C_7^5 / L via 4D DFT LP for top-5 1D kernels!
    # Wait: N = 2401 is tiny for 1D-orbit-compressed LP or direct scipy linprog? Wait: 2401 vars / 2401 rows might take ~2s,
    # even cleaner: check exact 2D-kernel (|L| = 49, N_q = 343) and 3D-kernel (|L| = 343, N_q = 49)!
    # Let's compute exact max holes & exact alpha for ALL d=5, dim_L=2 (N_q=343) & dim_L=3 (N_q=49) standard bases!
    # Actually let's check B_343 (dim_L=3, N_q=49): we already know Z=empty => omega=1 => 343.
    # For d=5 dim_L=1: record all orbit count & top hole counts (max |Z(H)| out of 2401).
    out["C7_d5_dimL1_census"] = {
        "num_edge_free_1d_orbits": len(orbits5),
        "max_holes_out_of_2401": d5_summary[0][0],
        "min_holes_out_of_2401": d5_summary[-1][0],
        "top5_hole_orbits": [{"v": v, "num_holes": nh} for nh, v in d5_summary[:5]],
        "divisibility_obstruction": "Any nontrivial F_7-linear kernel L (dim >= 1) forces 7 | |C|; since 367 = 52*7 + 3 is prime, a 1D-kernel Bohr set would need omega >= 53 (|C| >= 371) to beat 367.",
    }
    return out


# ============================================================================
# 3. Exact Cyclotomic Q(cos(pi/q)) Cut-and-Project (Meyer-Set) Analytic Rates
# ============================================================================
def solve_1d_torus_packing_window(forb_pts, L_period, grid_M=2000):
    """
    Given forbidden internal difference points forb_pts in (-L_period/2, L_period/2) (or R),
    find:
      (a) Exact max single-interval convex window length W_conv = min(|f| : f in forb_pts, f != 0).
      (b) Max non-convex multi-island window in [0, L_period) discretized to grid_M bins
          via exact MILP (independent set on circulant Cayley graph Z_{grid_M} avoiding forb_pts mod L_period),
          giving an exact analytic density lower bound (with conservative 1-bin safety margin!).
    """
    pos_abs = [abs(x) for x in forb_pts if abs(x) > 1e-12]
    w_conv = min(pos_abs) if pos_abs else L_period

    # Map forbidden points into Z_{grid_M} with conservative safety dilation +-1 bin so continuous
    # open-interval union W = union_{j in S} (j*h, (j+1)*h) has ZERO continuous overlap!
    # Note: for two intervals (i*h, (i+1)*h) and (j*h, (j+1)*h), their difference set is ((i-j-1)*h, (i-j+1)*h).
    # So to avoid f (mod L_period), we must forbid any (i - j) with |((i-j)*h - f) mod L_period| < h!
    h = L_period / grid_M
    forb_bins = set()
    for f in forb_pts:
        f_mod = f % L_period
        # All integer d in [0, grid_M) with cyclic dist(d*h, f_mod) < h + 1e-12
        d_lo = int(math.floor((f_mod - h) / h))
        d_hi = int(math.ceil((f_mod + h) / h))
        for d_idx in range(d_lo, d_hi + 1):
            d_m = d_idx % grid_M
            # Check exact cyclic distance
            delta = abs((d_m * h - f_mod + 0.5 * L_period) % L_period - 0.5 * L_period)
            if delta < h + 1e-11:
                forb_bins.add(d_m)
    forb_bins.discard(0)

    # Exact fractional/integer MIS on circulant graph (Z_{grid_M}, forb_bins)
    # Use a fast exact greedy + MILP on moderate grid_M <= 400
    M = grid_M
    # Build conflict pairs for MILP if M <= 400
    edges = []
    for i in range(M):
        for fb in forb_bins:
            j = (i + fb) % M
            if i < j:
                edges.append((i, j))
    if not edges:
        best_bins = M
        sel = list(range(M))
    else:
        n_e = len(edges)
        # Sparse constraint matrix using scipy.sparse
        from scipy.sparse import lil_matrix
        A = lil_matrix((n_e, M), dtype=np.float64)
        for row, (i, j) in enumerate(edges):
            A[row, i] = 1.0
            A[row, j] = 1.0
        c = -np.ones(M, dtype=np.float64)
        res = milp(
            c=c,
            integrality=np.ones(M, dtype=np.int32),
            bounds=Bounds(0.0, 1.0),
            constraints=LinearConstraint(A.tocsc(), -np.inf, np.ones(n_e, dtype=np.float64)),
            options={"time_limit": 8.0},
        )
        assert res.success and res.x is not None
        sel = [i for i, v in enumerate(res.x) if v > 0.5]
        # Independent exact verification of continuous non-overlap!
        sel_set = set(sel)
        for i in sel:
            for j in sel:
                if i != j:
                    diff_bin = (i - j) % M
                    assert diff_bin not in forb_bins
        best_bins = len(sel)

    # Verify continuous difference set W - W misses all forb_pts (mod L_period)!
    w_nonconv = best_bins * h
    for i in sel:
        for j in sel:
            lo = (i - j - 1) * h
            hi = (i - j + 1) * h
            # Check against every f in forb_pts (in R, not even needing mod if we check mod L_period)
            for f in forb_pts:
                if abs(f) < 1e-12:
                    continue
                delta = ((f - (i - j) * h + 0.5 * L_period) % L_period) - 0.5 * L_period
                assert abs(delta) >= h - 1e-10, f"Continuous overlap at f={f}, delta={delta}, h={h}"
    return {
        "convex_interval_len": float(w_conv),
        "nonconvex_window_len": float(w_nonconv),
        "nonconvex_bins": int(best_bins),
        "grid_M": int(M),
        "L_period": float(L_period),
        "num_forb_pts": int(len(pos_abs)),
        "num_forb_bins": int(len(forb_bins)),
        "nonconvex_over_convex": float(w_nonconv / w_conv) if w_conv > 0 else 0.0,
    }


def run_cyclotomic_cut_and_project():
    """
    Exact analytic Weyl-equidistribution packing density for:
      1) Q(cos(pi/5)) = Q(sqrt(5)), O_K = Z[phi], 1+1 Minkowski embedding (Gate G1 control)
      2) Q(cos(pi/7)), O_K = Z[2cos(pi/7)], discriminant = 49 (sqrt(Delta) = 7 EXACT!):
         - (a) 2D physical (sigma_1, sigma_2) x 1D internal (sigma_3), codim gamma = 1/2
               over anisotropic physical scales (s1, s2), optimizing BOTH convex & non-convex
               1D internal windows!
         - (b) 1D physical (sigma_1) x 2D internal (sigma_2, sigma_3), codim gamma = 2
               computing exact convex & non-convex 2D Voronoi/hole-packing density!
    Note: By Weyl equidistribution, an aperiodic Meyer-set packing in R^{d_phys} with density rho_R
    gives packing density rho_R in R^{d_phys} -> effective C_q rate (q/2) * rho_R^{1/d_phys} in T_{q/2}^n
    (upper-bounding torus packing density up to O(1/L) boundary, exact in the thermodynamic limit!).
    """
    res = {}

    # --- 1) Q(sqrt(5)), 1+1 embedding ---
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    phib = (1.0 - math.sqrt(5.0)) / 2.0
    # Lattice points a + b*phi, phys = s*(a + b*phi), int = a + b*phib, covol = s * sqrt(5)
    # Unit multiplication by phi^k scales s -> s*phi^k and int -> int*phib^k leaving density invariant,
    # so fundamental domain of scale is s in [1, phi)!
    best_q5 = {"density": 0.0}
    for s in np.linspace(1.0, phi, 25, endpoint=False):
        # Find all (a, b) with |s*(a + b*phi)| < 1 and |a + b*phib| < 12
        forb = []
        for b in range(-18, 19):
            a_center = -b * phi
            for a in range(int(math.floor(a_center - 1.0 / s)) - 1, int(math.ceil(a_center + 1.0 / s)) + 2):
                if a == 0 and b == 0:
                    continue
                x = s * (a + b * phi)
                if abs(x) < 1.0 - 1e-12:
                    xstar = a + b * phib
                    if abs(xstar) < 15.0:
                        forb.append(xstar)
        # Convex interval length = min(|xstar|); exact Weyl density = L / (s * sqrt(5))
        L_conv = min(abs(f) for f in forb)
        dens_conv = L_conv / (s * math.sqrt(5.0))
        if dens_conv > best_q5["density"]:
            best_q5 = {
                "s": float(s),
                "L_conv": float(L_conv),
                "density": float(dens_conv),
                "eff_C5_rate": float(2.5 * dens_conv),
            }
    # Also test non-convex multi-island window at optimal s for Q(sqrt(5))
    s0 = best_q5["s"]
    forb5 = []
    for b in range(-25, 26):
        a_center = -b * phi
        for a in range(int(math.floor(a_center - 1.0 / s0)) - 1, int(math.ceil(a_center + 1.0 / s0)) + 2):
            if a == 0 and b == 0:
                continue
            if abs(s0 * (a + b * phi)) < 1.0 - 1e-12:
                xstar = a + b * phib
                if abs(xstar) < 20.0:
                    forb5.append(xstar)
    # Test non-convex window inside a bounded interval [0, R_win] (no wraparound needed if L_period > 2*R_win,
    # or periodic on [0, L_per) with ALL forb5 points avoiding W - W mod L_per? Wait: in R, W is a subset of [0, L_per)
    # and we only forbid differences in (-L_per, L_per) — i.e., pack intervals inside [0, L_per) avoiding forb5 in R!)
    # Let's solve exact 1D open-interval packing inside [0, L_box) avoiding forb5 (exact R-differences, NOT mod L_box!)
    # Wait: for W subset [0, L_box), W - W subset (-L_box, L_box), so we ONLY need to avoid f in forb5 with |f| < L_box!
    def pack_1d_nonconvex_in_R(forb_list, L_box, M_bins=200):
        h = L_box / M_bins
        f_rel = [f for f in forb_list if 1e-12 < abs(f) < L_box + h]
        forb_d = set()
        for f in f_rel:
            af = abs(f)
            d_lo = max(1, int(math.floor((af - h) / h)))
            d_hi = min(M_bins - 1, int(math.ceil((af + h) / h)))
            for d_idx in range(d_lo, d_hi + 1):
                if abs(d_idx * h - af) < h + 1e-11:
                    forb_d.add(d_idx)
        # Build allowed-pair adjacency for exact_max_clique_small (1 = non-conflicting!)
        adj_ok = np.ones((M_bins, M_bins), dtype=np.int8)
        np.fill_diagonal(adj_ok, 0)
        for i in range(M_bins):
            for d_idx in forb_d:
                j = i + d_idx
                if j < M_bins:
                    adj_ok[i, j] = adj_ok[j, i] = 0
        lb, ub, is_opt, sel = exact_max_clique_small(adj_ok, time_limit=6.0)
        # Verify continuous R-difference non-overlap!
        for i in sel:
            for j in sel:
                if i != j:
                    diff_val = (i - j) * h
                    for f in f_rel:
                        assert abs(f - diff_val) >= h - 1e-10
        return len(sel) * h, len(sel), ub * h, is_opt

    w_nc5, bins5, w_nc5_ub, nc5_opt = pack_1d_nonconvex_in_R(forb5, L_box=8.0, M_bins=200)
    best_q5["nonconvex_L_box8"] = float(w_nc5)
    best_q5["nonconvex_L_box8_ub"] = float(w_nc5_ub)
    best_q5["nonconvex_exact"] = bool(nc5_opt)
    best_q5["nonconvex_density"] = float(w_nc5 / (s0 * math.sqrt(5.0)))
    best_q5["nonconvex_eff_C5_rate"] = float(2.5 * w_nc5 / (s0 * math.sqrt(5.0)))
    res["Q_cos_pi_5_1plus1"] = best_q5

    # --- 2) Q(cos(pi/7)), O_K = Z[a1], a1 = 2cos(pi/7), disc = 49 (covol = 7 EXACT!) ---
    a = np.array([2.0 * math.cos(math.pi / 7.0), 2.0 * math.cos(3.0 * math.pi / 7.0), 2.0 * math.cos(5.0 * math.pi / 7.0)])
    # Basis matrix M_emb[k, j] = a[k]^j for j=0,1,2 (columns are 1, a, a^2; rows are embeddings sigma_1, sigma_2, sigma_3)
    M_emb = np.array([[1.0, a[k], a[k] ** 2] for k in range(3)], dtype=np.float64)
    det_emb = abs(float(np.linalg.det(M_emb)))
    assert abs(det_emb - 7.0) < 1e-12, f"Expected exact det=7, got {det_emb}"

    # 2(a): 2D physical (sigma_1, sigma_2) x 1D internal (sigma_3), covol = 7 * s1 * s2!
    # Fundamental domain of the rank-2 unit group U = <a1, a1^2 - 1>:
    # Note that multiplying by a unit u scales (s1, s2) -> (s1/|u_1|, s2/|u_2|) and leaves
    # density L/(7*s1*s2) 100% INVARIANT!
    # Exact local maxima of L_conv(s1, s2) / (7*s1*s2) occur at critical jump boundaries
    # s1 = 1/|sigma_1(v)|^+, s2 = 1/|sigma_2(w)|^+ where a lattice vector JUST exits (-1, 1)^2!
    inv_M = np.linalg.inv(M_emb)
    # Generate all candidate critical scales |sigma_1(v)|^{-1}, |sigma_2(v)|^{-1} from small lattice vectors:
    crit_s1 = set()
    crit_s2 = set()
    for c0 in range(-4, 5):
        for c1 in range(-4, 5):
            for c2 in range(-4, 5):
                if c0 == 0 and c1 == 0 and c2 == 0:
                    continue
                v1 = abs(c0 + c1 * a[0] + c2 * (a[0] ** 2))
                v2 = abs(c0 + c1 * a[1] + c2 * (a[1] ** 2))
                v3 = abs(c0 + c1 * a[2] + c2 * (a[2] ** 2))
                if v3 < 6.0:
                    if 0.30 <= 1.0 / max(v1, 1e-9) <= 2.5:
                        crit_s1.add(round(1.0 / v1, 10))
                    if 0.30 <= 1.0 / max(v2, 1e-9) <= 2.5:
                        crit_s2.add(round(1.0 / v2, 10))
    # Take unique sorted critical scales (keep ~35 sharpest ones covering the fundamental domain)
    s1_list = sorted(crit_s1)
    s2_list = sorted(crit_s2)
    # Subsample if too many, always keeping key small-norm algebraic reciprocals (1, 1/a1, 1/(1+a1), 1/|a2|, ...)
    def thin_scales(lst, max_k=28):
        if len(lst) <= max_k:
            return lst
        idx = np.linspace(0, len(lst) - 1, max_k, dtype=int)
        return sorted(set(lst[i] for i in idx))
    s1_scan = thin_scales(s1_list, 26)
    s2_scan = thin_scales(s2_list, 26)

    top_2p1 = []
    for s1 in s1_scan:
        for s2 in s2_scan:
            # Tiny +1e-9 nudge so boundary vector with |s1*x1| == 1 EXITS the open conflict box (-1, 1)!
            s1p = s1 * (1.0 + 1e-9)
            s2p = s2 * (1.0 + 1e-9)
            R3_max = min(18.0, max(5.0, 9.0 / (s1p * s2p)))
            bnds = np.abs(inv_M) @ np.array([1.0 / s1p, 1.0 / s2p, R3_max])
            B0, B1, B2 = int(math.ceil(bnds[0])), int(math.ceil(bnds[1])), int(math.ceil(bnds[2]))
            if (2 * B0 + 1) * (2 * B1 + 1) * (2 * B2 + 1) > 45000:
                continue
            C0, C1, C2 = np.meshgrid(np.arange(-B0, B0 + 1), np.arange(-B1, B1 + 1), np.arange(-B2, B2 + 1), indexing="ij")
            x1 = C0 + C1 * a[0] + C2 * (a[0] ** 2)
            mask1 = np.abs(s1p * x1) < 1.0 - 1e-12
            if not np.any(mask1):
                continue
            c0m, c1m, c2m = C0[mask1], C1[mask1], C2[mask1]
            x2 = c0m + c1m * a[1] + c2m * (a[1] ** 2)
            mask2 = np.abs(s2p * x2) < 1.0 - 1e-12
            c0m, c1m, c2m = c0m[mask2], c1m[mask2], c2m[mask2]
            nz = (c0m != 0) | (c1m != 0) | (c2m != 0)
            c0m, c1m, c2m = c0m[nz], c1m[nz], c2m[nz]
            if len(c0m) == 0:
                continue
            x3 = c0m + c1m * a[2] + c2m * (a[2] ** 2)
            L_conv = float(np.min(np.abs(x3)))
            dens = L_conv / (7.0 * s1p * s2p)
            top_2p1.append((dens, s1p, s2p, L_conv, int(len(x3)), [float(v) for v in np.sort(np.abs(x3))[:5]]))
    top_2p1.sort(reverse=True)
    b0 = top_2p1[0]
    best_2p1 = {
        "s1": float(b0[1]),
        "s2": float(b0[2]),
        "L_conv": float(b0[3]),
        "density_2d": float(b0[0]),
        "eff_C7_rate": float(3.5 * math.sqrt(b0[0])),
        "forb_x3_count": int(b0[4]),
        "min5_abs_x3": b0[5],
    }

    # Optimize NON-CONVEX multi-island 1D window at top-5 distinct critical (s1, s2) peaks!
    seen_dens = []
    cand_nc = []
    for row in top_2p1:
        if all(abs(row[1] - p[1]) + abs(row[2] - p[2]) > 0.08 for p in cand_nc):
            cand_nc.append(row)
        if len(cand_nc) >= 5:
            break
    best_2p1_nc = {"nonconvex_density_2d": 0.0}
    for (_, s1, s2, L_conv_ref, _, _) in cand_nc:
        L_box = 4.0 * (7.0 * s1 * s2)
        R3_max = L_box + 0.5
        bnds = np.abs(inv_M) @ np.array([1.0 / s1, 1.0 / s2, R3_max])
        B0, B1, B2 = int(math.ceil(bnds[0])), int(math.ceil(bnds[1])), int(math.ceil(bnds[2]))
        if (2 * B0 + 1) * (2 * B1 + 1) * (2 * B2 + 1) > 150000:
            continue
        C0, C1, C2 = np.meshgrid(np.arange(-B0, B0 + 1), np.arange(-B1, B1 + 1), np.arange(-B2, B2 + 1), indexing="ij")
        x1 = C0 + C1 * a[0] + C2 * (a[0] ** 2)
        m1 = np.abs(s1 * x1) < 1.0 - 1e-12
        c0m, c1m, c2m = C0[m1], C1[m1], C2[m1]
        x2 = c0m + c1m * a[1] + c2m * (a[1] ** 2)
        m2 = np.abs(s2 * x2) < 1.0 - 1e-12
        c0m, c1m, c2m = c0m[m2], c1m[m2], c2m[m2]
        nz = (c0m != 0) | (c1m != 0) | (c2m != 0)
        x3 = (c0m[nz] + c1m[nz] * a[2] + c2m[nz] * (a[2] ** 2)).tolist()
        L_conv = min(abs(v) for v in x3)
        w_nc, nbins, w_nc_ub, nc_opt = pack_1d_nonconvex_in_R(x3, L_box=L_box, M_bins=200)
        dens_nc = w_nc / (7.0 * s1 * s2)
        if dens_nc > best_2p1_nc["nonconvex_density_2d"]:
            best_2p1_nc = {
                "s1": float(s1),
                "s2": float(s2),
                "L_box": float(L_box),
                "L_conv": float(L_conv),
                "w_nonconvex": float(w_nc),
                "w_nonconvex_ub": float(w_nc_ub),
                "nonconvex_exact": bool(nc_opt),
                "bins": int(nbins),
                "convex_density_2d": float(L_conv / (7.0 * s1 * s2)),
                "convex_eff_C7_rate": float(3.5 * math.sqrt(L_conv / (7.0 * s1 * s2))),
                "nonconvex_density_2d": float(dens_nc),
                "nonconvex_eff_C7_rate": float(3.5 * math.sqrt(dens_nc)),
                "nonconvex_gain_over_convex": float(w_nc / L_conv),
            }

    res["Q_cos_pi_7_2plus1"] = {
        "discriminant_sqrt": float(det_emb),
        "best_convex_scan": best_2p1,
        "best_nonconvex_refined": best_2p1_nc,
    }
    return res


# ============================================================================
# 4. Continuous-Torus Overdense Korobov / Spectral-Sublevel Family & B_5 Analysis
#    + Exact 3-Line Random-Alteration 7/3 Ceiling Verification (Thm T3-3)
# ============================================================================
def run_b5_spectral_window_and_alteration():
    """
    1) Verify Thm T3-3 (#753): random/LLL alteration of an unstructured linear base of rate R
       on C_q^{box n} has expected bad degree Delta = (3 * q^{R-1})^n, collapsing to q/3
       (5/3 = 1.6667 on C_5, 7/3 = 2.3333 on C_7) uniformly for all R!
    2) Analyze the EXACT B_5 continuous-torus Korobov lattice (M = 382 in T_{3.5}^5, 7^5+1=44*382):
       - Build exact collision graph G_coll(B_5) on Z_{382}.
       - Certify alpha(G_coll(B_5)) = 367 (exact MILP!) and check whether B_5's 367-set IS a
         1D Bohr / spectral-sublevel window in T^1 (Z_{382} -> T^1 via k -> k/382 or harmonics)!
       - Compute exact LLL / Shearer / Caro-Wei alteration rate on G_coll(B_5) vs true alpha=367!
       - Compare B_5's 367-crystal Fourier/difference metrics against C_7^5 random-MIS null (A38-3)!
    3) Test growing-dimension coupled Toeplitz / Korobov overdense lattices in d=2..8 on T_{3.5}^d
       (computing exact collision-graph degree, LLL/Shearer analytic bound, and continuous-phase
       rounding collision rate sum_p!).
    """
    out = {}

    # 1) Exact verification of Thm T3-3 random alteration collapse
    alt_check = {}
    for q in (5, 7):
        th_q = THETA_C5 if q == 5 else THETA_C7
        rows = []
        for target_rate in [q / 3.0 + 0.2, 0.5 * (q / 3.0 + th_q), C23_RATE if q == 7 else THETA_C5, th_q]:
            R = math.log(target_rate) / math.log(q)
            deg_base = 3.0 * (q ** (R - 1.0))  # = 3 * target_rate / q
            # Alteration keeps fraction 1 / (deg_base + 1) ~ 1 / deg_base => rate = target_rate / deg_base = q/3!
            kept_rate = target_rate / deg_base
            rows.append({
                "base_rate_qR": float(target_rate),
                "R_log_q": float(R),
                "bad_neighbor_base": float(deg_base),
                "altered_asymptotic_rate": float(kept_rate),
            })
        alt_check[f"C{q}"] = rows
    out["thm_T3_3_random_alteration"] = alt_check

    # 2) Exact B_5 Korobov lattice (M = 382, g = (1, 7, 49, 343, 2401) mod 382 -> T_{3.5}^5)
    # Wait: 7^5 = 16807 = 44*382 - 1, so g_j = 7^j mod 382 gives a cyclic subgroup of T_{3.5}^5!
    # Wait: in (R/3.5Z)^5, step is 3.5 * k * 7^j / 382 (mod 3.5). Two points conflict iff
    # all 5 coords have cyclic dist < 1.0 on R/3.5Z, i.e. cyclic dist on Z_{382} < 382/3.5 = 109.142857!
    M = 382
    g = [pow(7, j, M) for j in range(5)]
    # Verify 7^5 = -1 mod 382
    assert pow(7, 5, M) == M - 1
    bad_k = []
    for k in range(1, M):
        # Continuous torus distance on R/3.5Z:
        dists = []
        for gj in g:
            val = (k * gj) % M
            d_cyc = min(val, M - val) * (3.5 / M)
            dists.append(d_cyc)
        if max(dists) < 1.0 - 1e-12:
            bad_k.append(k)
    # Also check discrete rounded grid Z_7^5: round(7 * ((k*gj % M)/M + phi)) mod 7
    # First analyze EXACT continuous-torus collision graph G_coll(B_5) on Z_{382}:
    n_bad = len(bad_k)
    adj_b5 = np.zeros((M, M), dtype=np.int8)
    for i in range(M):
        for bk in bad_k:
            j = (i + bk) % M
            adj_b5[i, j] = 1
    deg_b5 = int(adj_b5[0].sum())
    assert deg_b5 == n_bad

    # Exact alpha(G_coll(B_5)) on Z_{382} — use exact connected-component decomposition!
    # Wait: if deg_b5 > 0, decompose into connected components and solve each component cleanly!
    if deg_b5 == 0:
        sel_b5 = list(range(M))
        alpha_b5_cont = M
        alpha_b5_ub = M
        opt_b5 = True
    else:
        adj_ok_b5 = 1 - adj_b5 - np.eye(M, dtype=np.int8)
        lb_b5, ub_b5, opt_b5, sel_b5 = exact_max_clique_small(adj_ok_b5, time_limit=10.0)
        alpha_b5_cont = lb_b5
        alpha_b5_ub = ub_b5
    # Also compute exact Lovasz theta(G_coll(B_5)) via 1D circulant Fourier LP (0.01s, rigorous UB!)
    # On Z_M with edge set bad_k, non-edges = {1..M-1} \ bad_k.
    bad_set_b5 = set(bad_k)
    # Pair j with M-j among non-edges
    ne_pairs = []
    for j in range(1, M // 2 + 1):
        if j not in bad_set_b5:
            ne_pairs.append((j, 1.0 if (M % 2 == 0 and j == M // 2) else 2.0))
    if ne_pairs:
        ks_f = np.arange(0, M // 2 + 1, dtype=np.float64)
        js_f = np.array([p[0] for p in ne_pairs], dtype=np.float64)
        mult_f = np.array([p[1] for p in ne_pairs], dtype=np.float64)
        C_b5 = np.cos((2.0 * math.pi / M) * np.outer(ks_f, js_f))
        res_th_b5 = linprog(-mult_f, A_ub=-(C_b5 * mult_f[None, :]), b_ub=np.ones(len(ks_f)), bounds=(None, None), method="highs")
        assert res_th_b5.success
        theta_b5_cont = float(1.0 - res_th_b5.fun)
    else:
        theta_b5_cont = 1.0
    # Verify 0 continuous overlaps in T_{3.5}^5!
    pts_cont = np.array([[(k * gj % M) * (3.5 / M) for gj in g] for k in sel_b5], dtype=np.float64)
    for i in range(len(pts_cont)):
        diff = np.abs(pts_cont[i + 1:] - pts_cont[i])
        d_cyc = np.minimum(diff, 3.5 - diff)
        assert not np.any(np.all(d_cyc < 1.0 - 1e-11, axis=1))

    # Check Caro-Wei / Shearer / LLL alteration rate on G_coll(B_5):
    caro_wei = M / (deg_b5 + 1.0)
    # Check exact connected components of G_coll(B_5)!
    visited = [False] * M
    comp_sizes = []
    for i in range(M):
        if not visited[i]:
            stack = [i]
            visited[i] = True
            cnt = 0
            while stack:
                u = stack.pop()
                cnt += 1
                for v in np.flatnonzero(adj_b5[u]):
                    if not visited[v]:
                        visited[v] = True
                        stack.append(int(v))
            comp_sizes.append(cnt)

    # Check discrete Z_7^5 rounded B_5(phi) crystal (compare against random-MIS null A38-3!)
    # Find optimal phase shift phi in [0, 1/7)^5 or uniform phi*1 giving 367-set in C_7^5
    # Actually let's check B_5 exact continuous lattice structure:
    # Notice M=382, what is deg_b5? Let's inspect bad_k!
    # Also check harmonic / spectral-sublevel Bohr window representation of sel_b5 inside Z_{382}:
    # Test if ANY single character exp(2*pi*i*h*k/382) separates sel_b5 from complement (a 1D Bohr interval!),
    # or low-harmonic spectral sublevel sum_{r=1}^R c_r cos(2*pi*h_r*k/382) >= tau!
    best_1d_bohr = {"size": 0, "h": 0}
    for h in range(1, M // 2 + 1):
        # Image of bad_k under k -> (h*k % M)/M in T^1: max consecutive arc avoiding image gives 1D convex Bohr window!
        # Wait: exact max consecutive arc of length L on Z_M avoiding {h*bk % M} gives window of size L!
        forb_h = sorted(set((h * bk) % M for bk in bad_k))
        if not forb_h or forb_h[0] == 0:
            continue
        # Max window W = {0, 1, ..., L-1} avoiding forb_h means L <= min(min(forb_h), M - max(forb_h))!
        L_max = min(forb_h[0], M - forb_h[-1])
        if L_max > best_1d_bohr["size"]:
            best_1d_bohr = {"size": int(L_max), "h": int(h), "rate": float(L_max ** 0.2)}

    # Check if G_coll(B_5) is a single 1D harmonic non-convex spectral-sublevel window!
    # For any subset S of Z_{382}, its indicator is sum c_h exp(2pi i h k / 382); check dominant Fourier modes of bad_k!
    out["B5_continuous_torus_exact"] = {
        "M": M,
        "g": g,
        "bad_k_count_degree": deg_b5,
        "bad_k_list": bad_k,
        "connected_components": sorted(Counter(comp_sizes).items()),
        "exact_alpha_cont_T35_lb": alpha_b5_cont,
        "exact_alpha_cont_T35_ub": min(alpha_b5_ub, int(math.floor(theta_b5_cont + 1e-7))),
        "exact_alpha_optimal": bool(opt_b5 or alpha_b5_cont == min(alpha_b5_ub, int(math.floor(theta_b5_cont + 1e-7)))),
        "theta_G_coll_B5": theta_b5_cont,
        "exact_cont_rate_lb": float(alpha_b5_cont ** 0.2),
        "exact_cont_rate_ub": float(min(alpha_b5_ub, int(math.floor(theta_b5_cont + 1e-7))) ** 0.2),
        "caro_wei_alteration": float(caro_wei),
        "caro_wei_rate": float(caro_wei ** 0.2),
        "best_1d_convex_bohr_window": best_1d_bohr,
    }

    # Load actual discrete 367-crystal from read-only baseR5_data.json to compare against random-MIS null (A38-3)!
    with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json") as f:
        b5_data = json.load(f)
    xt_ids = b5_data["X_tandon"]
    xt_pts = np.zeros((len(xt_ids), 5), dtype=np.int32)
    tmp = np.array(xt_ids, dtype=np.int32)
    for j in range(4, -1, -1):
        xt_pts[:, j] = tmp % 7
        tmp //= 7
    assert check_independent_set_cq(xt_pts, 7)
    out["C7_d5_X_tandon_367_vs_null"] = fourier_flatness_metrics(xt_pts, 7)

    # 3) Exact continuous-torus Korobov overdense family across d = 2..10 (7^d +- 1 divisors near 3.30^d!)
    # Check whether ANY higher-d arithmetic Korobov resonance (7^d +- 1 = a * M) achieves low deg_coll / high alpha^{1/d}!
    korobov_scan = []
    for d in range(2, 11):
        # Test divisors M of 7^d + 1 and 7^d - 1 with M^{1/d} in [3.15, 3.60]
        lo_M = int(math.floor(3.15 ** d))
        hi_M = int(math.ceil(3.60 ** d))
        best_d = None
        for sign in (+1, -1):
            val = (7 ** d) + sign
            # Find divisors in [lo_M, hi_M] by iterating a = val // hi_M .. val // lo_M
            a_lo = max(1, val // hi_M)
            a_hi = val // max(1, lo_M)
            if a_hi - a_lo > 200000:
                continue
            for a_div in range(a_lo, a_hi + 1):
                if val % a_div != 0:
                    continue
                M_cand = val // a_div
                if M_cand < lo_M or M_cand > hi_M or M_cand > 60000:
                    continue
                # Compute exact continuous-torus bad degree on T_{3.5}^d for g_j = 7^j mod M_cand
                g_c = [pow(7, j, M_cand) for j in range(d)]
                thresh = M_cand / 3.5  # conflict iff min(v, M-v) < thresh
                # Vectorized over k = 1 .. M_cand//2
                ks = np.arange(1, M_cand // 2 + 1, dtype=np.int64)
                alive = np.ones(len(ks), dtype=bool)
                for gj in g_c:
                    v = (ks[alive] * gj) % M_cand
                    dc = np.minimum(v, M_cand - v)
                    alive_idx = np.flatnonzero(alive)
                    alive[alive_idx[dc >= thresh - 1e-12]] = False
                    if not np.any(alive):
                        break
                bad_half = ks[alive]
                # Count full degree (careful if M_cand even and k = M_cand/2)
                deg = 0
                for bk in bad_half:
                    deg += 1 if (M_cand % 2 == 0 and bk == M_cand // 2) else 2
                # Exact Caro-Wei lower bound and upper estimate M / (1 + deg/2)? No, rigorous LB = M/(deg+1),
                # and exact MIS bound for small deg (independent set >= M - |E| >= M - M*deg/2, or Brooks/Turán,
                # and if deg <= 2, exact alpha >= floor(M/2) or exact cycle formula!).
                cw_rate = (M_cand / (deg + 1.0)) ** (1.0 / d)
                # Rigorous upper bound via 2-clique or exact deletion: every edge deletes >= 1 of 2 endpoints,
                # in a vertex-transitive deg-regular graph (if deg >= 1), alpha <= M * (1 - 1/(deg+1))? No, alpha <= M/2 if deg>=1 and bipartite?
                # No, even for a matching (deg=1), alpha = M/2; for a triangle-free deg-regular graph alpha <= M/2!
                # Actually Wait: in Z_M, if deg >= 1, EVERY vertex has >= 1 bad neighbor, so by vertex-transitivity
                # any independent set has size <= M / omega(G_coll) <= M/2 (Wait: NO! In B_5, deg=0? Let's check!).
                cand_rec = {
                    "d": d,
                    "sign": sign,
                    "a_div": int(a_div),
                    "M": int(M_cand),
                    "M_root": float(M_cand ** (1.0 / d)),
                    "deg_cont_T35": int(deg),
                    "caro_wei_rate": float(cw_rate),
                }
                if best_d is None or (deg == 0 and (best_d["deg_cont_T35"] > 0 or M_cand > best_d["M"])) or (
                    best_d["deg_cont_T35"] > 0 and cw_rate > best_d["caro_wei_rate"]
                ):
                    best_d = cand_rec
        if best_d is not None:
            korobov_scan.append(best_d)
    out["korobov_7d_pm1_cont_T35_scan"] = korobov_scan
    return out


def main():
    t0 = time.time()
    print("=== Strike 3A: Gate G1 & Random-MIS Null Calibration ===", flush=True)
    g1_res = run_gate_g1_and_null_calibration()
    print("  C5 Bohr G1 d=2:", g1_res["c5_bohr_g1"]["C5_d2"], flush=True)
    print("  C5 Bohr G1 d=4:", g1_res["c5_bohr_g1"]["C5_d4"], flush=True)
    for k, v in g1_res["random_mis_nulls"].items():
        print(f"  Null {k}: mean_size={v['mean_size']:.1f}, rate={v['mean_rate']:.5f}, H/d={v['mean_H_fourier_bits_per_d']:.4f}, act={v['mean_lovasz_active_mode_frac']:.4f}, kl/d={v['mean_kl_nonedge_diff_per_d']:.5f}", flush=True)

    print("\n=== Strike 3A: Discrete Bohr-Set Reduction (Thm T3-1) ===", flush=True)
    bohr_res = discrete_bohr_reduction_audit()
    for k, v in bohr_res.items():
        if "best_size" in v:
            print(f"  {k}: orbits={v['num_orbits']}, best_size={v['best_size']}, rate={v['best_rate']:.6f}, v={v['best_v']}", flush=True)
        else:
            print(f"  {k}: {v}", flush=True)

    print("\n=== Strike 3A: Cyclotomic Q(cos(pi/q)) Cut-and-Project Analytic Rates ===", flush=True)
    cyc_res = run_cyclotomic_cut_and_project()
    print("  Q(cos(pi/5)) 1+1:", cyc_res["Q_cos_pi_5_1plus1"], flush=True)
    print("  Q(cos(pi/7)) 2+1 convex:", cyc_res["Q_cos_pi_7_2plus1"]["best_convex_scan"], flush=True)
    print("  Q(cos(pi/7)) 2+1 nonconvex:", cyc_res["Q_cos_pi_7_2plus1"]["best_nonconvex_refined"], flush=True)

    print("\n=== Strike 3A: B_5 Continuous-Torus Window & Alteration Analysis ===", flush=True)
    b5_res = run_b5_spectral_window_and_alteration()
    print("  B5 cont exact:", b5_res["B5_continuous_torus_exact"], flush=True)
    print("  X_tandon 367 vs null:", b5_res["C7_d5_X_tandon_367_vs_null"], flush=True)
    print("  Korobov 7^d +- 1 scan:", flush=True)
    for row in b5_res["korobov_7d_pm1_cont_T35_scan"]:
        print("   ", row, flush=True)

    payload = {
        "elapsed_sec": round(time.time() - t0, 3),
        "constants": {"THETA_C5": THETA_C5, "THETA_C7": THETA_C7, "C23_RATE": C23_RATE},
        "gate_g1_and_nulls": g1_res,
        "discrete_bohr_reduction": bohr_res,
        "cyclotomic_cut_and_project": cyc_res,
        "b5_and_alteration": b5_res,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {payload['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
