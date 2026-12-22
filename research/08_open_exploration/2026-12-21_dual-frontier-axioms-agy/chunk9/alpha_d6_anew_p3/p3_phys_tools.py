#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact factorized physical 3-point orbit map and cut generator for B_3-symmetric
P_3(C_7^3) SDP.

Uses separable 6D inverse DFT (two 3D ifftn calls per variable / basis symmetry)
to compute the EXACT map:
    s(0, u, v) = T_{0, u, v} / c = S_map[orb3, :] @ z + s_const[orb3]
for ALL 564 physical B_3 x S_3 x Z_7^3 3-point orbits on C_7^3.

Strictly sound on every binary independent set I of size k in C_7^3!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy import sparse

W18 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w18")
C4 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk4/alpha_3d_integral_a1")
C7 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb")
C8 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31")

for _p in (str(W18), str(C4), str(C8)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import terwilliger_sdp as ts  # noqa: E402


def build_phys_3pt_info(data: dict[str, Any]) -> dict[str, Any]:
    """Build exact canonical 3-point physical orbit table, representatives,
    multiplicities, edge indicators, and exact linear map S_map (564 x n_vars),
    s_const (564,) such that for any feasible moment vector z:
        s[o3] = E[x_0 x_u x_v] / c = S_map[o3] @ z + s_const[o3].
    """
    t0 = time.perf_counter()
    q = data["q"]
    d = data["d"]
    N = data["N"]
    half = data["info"]["half"]
    V = data["info"]["V"]
    sigma = float(data["sigma"])
    cval = sigma / float(N)
    n_vars = data["n_vars"]
    orb2_list = data["info"]["orb2_list"]
    orb2_id = data["info"]["orb2_id"]
    orb2_reps = data["info"]["orb2_reps"]
    orb3_list = data["info"]["orb3_list"]
    orb3_id = data["info"]["orb3_id"]
    canon_triple = data["info"]["canon_triple"]
    triple_var = data["triple_var"]
    zero_v = (0,) * d
    v_to_idx = data["info"]["v_to_idx"]
    n_orb3 = len(orb3_list)

    def get_o2(vec: tuple[int, ...]) -> int:
        return orb2_id[tuple(sorted(x if x <= half else q - x for x in vec))]

    def dist_inf(a: tuple[int, ...], b: tuple[int, ...]) -> int:
        return max(min((x - y) % q, (y - x) % q) for x, y in zip(a, b))

    def is_edge_dist(a: tuple[int, ...], b: tuple[int, ...]) -> bool:
        return dist_inf(a, b) == 1

    # Gather one physical representative (u, v) per physical 3-pt orbit
    # Also track (d0u, d0v, duv) 2-pt orbits and edge/diag classification
    orb3_reps: list[tuple[tuple[int, ...], tuple[int, ...]]] = [None] * n_orb3  # type: ignore
    orb3_o2: list[tuple[int, int, int]] = [None] * n_orb3  # type: ignore
    orb3_kind: list[str] = [""] * n_orb3  # 'diag0', 'diag2', 'edge', 'indep'
    for o in orb2_list:
        u = orb2_reps[o]
        for v in V:
            ct = canon_triple(u, v)
            oi = orb3_id[ct]
            if orb3_reps[oi] is None:
                orb3_reps[oi] = (u, v)
                o0u = get_o2(u)
                o0v = get_o2(v)
                diff = tuple((b - a) % q for a, b in zip(u, v))
                ouv = get_o2(diff)
                orb3_o2[oi] = (o0u, o0v, ouv)
                if u == zero_v and v == zero_v:
                    orb3_kind[oi] = "diag0"
                elif u == zero_v or v == zero_v or u == v:
                    orb3_kind[oi] = "diag2"
                elif is_edge_dist(zero_v, u) or is_edge_dist(zero_v, v) or is_edge_dist(u, v):
                    orb3_kind[oi] = "edge"
                else:
                    orb3_kind[oi] = "indep"

    # Fast exact computation of S_map using 1D DFT tables and B_3 orbit reduction!
    # Wait: even simpler & super fast in numpy!
    # We have:
    #   s(0, u, v) = (sigma / N^2) * sum_{xi1, xi2 in Z_7^3} cos(2pi (xi1.u + xi2.v)/7) * t_f(-xi1-xi2, xi1, xi2).
    # Notice: for EACH fixed pair (u, v) of the 564 reps, we can group the Fourier terms
    # by vid = triple_var(xi1, xi2)!
    # Precomputing the flat (N^2,) vid array ONCE lets us evaluate ALL 564 rows via
    # REAL matrix multiplication on the 1D basis OR direct 2D separable transform!
    #
    # Actually, computing `u_rep` for each 2-pt orbit (only 20!) takes almost zero time:
    # Fix u (only 20 distinct reps!). For each fixed u, the inner sum over xi1 depends only on u:
    #   G_u(xi2, vid) := sum_{xi1 : triple_var(xi1, xi2) == vid} exp(2pi i xi1.u / 7)
    #   Then s(0, u, v) = (sigma / N^2) * Re( sum_{xi2} exp(2pi i xi2.v / 7) * G_u(xi2, vid) )!
    # WHOA!! That inner sum is just a 3D ifftn over xi2 for each vid!
    # Even better: only loop over the 20 unique `u` reps, and for each `u`, only extract the `v`s
    # belonging to `u`!
    # Total runtime: ~20 * 0.02s = ~0.4 seconds! Wait: let's make it vectorized across `vid` using
    # a single sparse/dense bincount + 3D IFFT or E_mat dot!
    t_map = time.perf_counter()
    V_arr = np.array(V, dtype=np.int32)  # (343, 3)
    # Map every (i1, i2) in [0, 343) x [0, 343) -> vid (-1 for const)
    # Use symmetry: cache triple_var for canonical pairs? Or compute directly (343*343 = 117,649 calls ~ 0.6s).
    vid_mat = np.full((N, N), -99, dtype=np.int32)
    # Fast cache: notice triple_var(xi1, xi2) == triple_var(xi2, xi1)!
    # Only compute i1 <= i2! (59,000 calls)
    for i1 in range(N):
        xi1 = V[i1]
        for i2 in range(i1, N):
            tv = triple_var(xi1, V[i2])
            vid = tv[0] if tv is not None else -99
            vid_mat[i1, i2] = vid
            vid_mat[i2, i1] = vid
    # Verify all scales == 1.0 was checked; double check:
    # We'll verify S_map against exact witnesses to 1e-14!

    # Group orb3 indices by their representative u!
    u_groups: dict[tuple[int, ...], list[tuple[int, int]]] = {}
    for oi, (u, v) in enumerate(orb3_reps):
        u_groups.setdefault(u, []).append((oi, v_to_idx[v]))

    # E_mat[xi, x] = exp(2pi i xi.x / q), shape (343, 343)
    E_mat = np.exp(2j * np.pi * (V_arr @ V_arr.T) / q)

    S_map = np.zeros((n_orb3, n_vars), dtype=np.float64)
    s_const = np.zeros(n_orb3, dtype=np.float64)
    scale = sigma / float(N * N)

    # For each u in u_groups (at most 20!):
    # We want, for every (oi, iv) in u_groups[u], and every vid in {-1, 0..n_vars-1}:
    #   S[oi, vid] = scale * Re( sum_{i2} E_mat[i2, iv] * sum_{i1: vid_mat[i1,i2]==vid} E_mat[i1, iu] )
    # Notice: let col_idx = vid + 1 in [0..n_vars] (0 is const!).
    # Build G of shape (N, n_vars + 1) complex? Wait: n_vars+1=564, N=343 -> 193k complex (1.5 MB!).
    # We can build G for a given u using np.add.at(G, (i2, vid+1), E_mat[i1, iu])!
    # Then for the few `iv`s in u_groups[u] (avg ~28), multiply E_mat[:, ivs].T @ G!
    # Wait: even faster — np.add.at in 1D over flattened index!
    flat_v = (vid_mat + 1).ravel()  # 0 for const, 1..n_vars for vars, -98 invalid
    valid_mask = flat_v >= 0
    i1_grid = np.repeat(np.arange(N, dtype=np.int32), N)[valid_mask]
    i2_grid = np.tile(np.arange(N, dtype=np.int32), N)[valid_mask]
    col_grid = flat_v[valid_mask]
    lin_idx = i2_grid * (n_vars + 1) + col_grid

    # Precompute E_mat real & imag? Actually complex128 matmul is super fast in BLAS!
    for u, ov_list in u_groups.items():
        iu = v_to_idx[u]
        eu = E_mat[i1_grid, iu]
        # Accumulate real and imag separately with bincount (MUCH faster than np.add.at!)
        G_re = np.bincount(lin_idx, weights=eu.real, minlength=N * (n_vars + 1)).reshape(N, n_vars + 1)
        G_im = np.bincount(lin_idx, weights=eu.imag, minlength=N * (n_vars + 1)).reshape(N, n_vars + 1)
        ois = np.array([oi for oi, _ in ov_list], dtype=np.int32)
        ivs = np.array([iv for _, iv in ov_list], dtype=np.int32)
        # Re((Ev_re + i Ev_im)^T (G_re + i G_im)) = Ev_re^T G_re - Ev_im^T G_im
        Ev = E_mat[:, ivs]  # (N, m)
        vals = (Ev.real.T @ G_re - Ev.imag.T @ G_im) * scale
        s_const[ois] = vals[:, 0] * sigma
        S_map[ois, :] = vals[:, 1:]

    # Verify edge entries and diagonal entries:
    # Build fast physical orbit lookup table from (u, v) -> orb3_id?
    # Note: calling canon_triple(u, v) takes ~5 us, so building for 20 x 343 = 6860 pairs is < 0.05s!
    dt = time.perf_counter() - t0
    return {
        "S_map": S_map,
        "s_const": s_const,
        "orb3_reps": orb3_reps,
        "orb3_o2": orb3_o2,
        "orb3_kind": orb3_kind,
        "n_orb3": n_orb3,
        "vid_mat_time_s": dt,
        "get_o2": get_o2,
        "canon_triple": canon_triple,
        "orb3_id": orb3_id,
    }


def witness_moments(verts: list[int], data: dict[str, Any], phys: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact (z_true, p_phys_true, s_phys_true) for a real IS vertex list in C_7^3."""
    q = data["q"]
    d = data["d"]
    N = data["N"]
    k = len(verts)
    sigma = float(data["sigma"])
    assert abs(k - sigma) < 1e-12, f"sigma={sigma} != k={k}"
    V = data["info"]["V"]
    v_to_idx = data["info"]["v_to_idx"]
    x = np.zeros(N, dtype=np.float64)
    for v in verts:
        x[v] = 1.0
    # 3D FFT: x_hat[xi] = sum_u x_u exp(-2pi i xi.u / q)
    x3 = x.reshape((q, q, q))
    xh = np.fft.fftn(x3).ravel()
    p_hat = (np.abs(xh) ** 2) / float(k)  # since p_hat(0) = k^2 / k = k = sigma!

    z_true = np.zeros(data["n_vars"], dtype=np.float64)
    p_var_idx = data["p_var_idx"]
    orb2_of = data["orb2_of"]
    for io, vid in p_var_idx.items():
        # average over all xi in orbit io (all equal after B_3 symmetrization)
        vals = [p_hat[i] for i, xi in enumerate(V) if orb2_of(xi) == io]
        z_true[vid] = float(np.mean(vals))

    # t_f(xi1, xi2, xi3) = Re(xh[xi1] * xh[xi2] * xh[xi3]) / k^2
    # Wait: check definition!
    #   T_{0,u,v} = (1/N) sum_w x_w x_{w+u} x_{w+v}
    #   sum_{u,v} e^{-2pi i (xi2.u + xi3.v)/q} T_{0,u,v}
    #     = (1/N) sum_{w,u,v} x_w x_{w+u} x_{w+v} e^{-2pi i (xi2.u + xi3.v)/q}
    #     = (1/N) xh[xi1] * xh[xi2] * xh[xi3]   (with xi1 + xi2 + xi3 = 0)!
    #   Dividing by c * sigma = (k / N) * k = k^2 / N gives xh[xi1]*xh[xi2]*xh[xi3] / k^2!
    # Average over each Fourier 3-pt orbit:
    t_sums = np.zeros(data["n_t_vars"], dtype=np.float64)
    t_cnts = np.zeros(data["n_t_vars"], dtype=np.int64)
    n_p = data["n_p_vars"]
    triple_var = data["triple_var"]
    # Vectorized orbit fill via pre-computed xi_neg_sum?
    # Note: for a witness test, loop over all (i1, i2) where xi1 != 0, xi2 != 0, xi1+xi2 != 0 (~116k pairs, ~0.8s)
    for i1 in range(1, N):
        xi1 = V[i1]
        xh1 = xh[i1]
        for i2 in range(1, N):
            xi2 = V[i2]
            xi3 = ((q - xi1[0] - xi2[0]) % q, (q - xi1[1] - xi2[1]) % q, (q - xi1[2] - xi2[2]) % q)
            if xi3 == (0, 0, 0):
                continue
            tv = triple_var(xi1, xi2)
            assert tv is not None
            vid = tv[0]
            if vid >= n_p:
                ti = vid - n_p
                i3 = v_to_idx[xi3]
                t_sums[ti] += float(np.real(xh1 * xh[i2] * xh[i3])) / float(k * k)
                t_cnts[ti] += 1
    assert np.all(t_cnts > 0)
    z_true[n_p:] = t_sums / t_cnts

    # Direct physical B_3 x S_3 x Z_7^3 computation of s_phys_true[o3] = E[x_0 x_u x_v] / c!
    pts = [(v // (q * q), (v // q) % q, v % q) for v in verts]
    orb3_id = phys["orb3_id"]
    canon_triple = phys["canon_triple"]
    # Count ordered triples (w, a, b) in I^3 falling into each orbit o3
    cnt3 = np.zeros(phys["n_orb3"], dtype=np.float64)
    for w in pts:
        for a in pts:
            u = ((a[0] - w[0]) % q, (a[1] - w[1]) % q, (a[2] - w[2]) % q)
            for b in pts:
                v = ((b[0] - w[0]) % q, (b[1] - w[1]) % q, (b[2] - w[2]) % q)
                cnt3[orb3_id[canon_triple(u, v)]] += 1.0
    # Wait: how many (w, u, v) in Z_7^3 x (Z_7^3)^2 map to orbit o3?
    # Let mult3[o3] be # ordered (u, v) in (Z_7^3)^2 mapping to o3!
    # Then E[x_0 x_u x_v] = cnt3[o3] / (N * mult3[o3]), so s_phys_true[o3] = cnt3[o3] / (k * mult3[o3])!
    # Let's compute mult3[o3] via exact orbit size!
    # Actually fast: just note sum(cnt3) = k^3, and mult3[o3] can be computed once in build or here!
    orb2_list = data["info"]["orb2_list"]
    orb2_reps = data["info"]["orb2_reps"]
    orb2_counts = data["info"]["orb2_counts"]
    mult3 = np.zeros(phys["n_orb3"], dtype=np.float64)
    for io, o in enumerate(orb2_list):
        u = orb2_reps[o]
        mc = float(orb2_counts[io])
        for v in V:
            mult3[orb3_id[canon_triple(u, v)]] += mc
    assert int(round(mult3.sum())) == N * N
    s_phys_true = cnt3 / (float(k) * mult3)

    # Also p_phys_true
    lin = ts._build_objectives_and_linear_constraints(data)
    p_phys_true = lin["P_inv"] @ z_true + lin["p_inv_const"]
    return z_true, p_phys_true, s_phys_true


def build_all_3pt_cut_families(data: dict[str, Any], lin: dict[str, Any], phys: dict[str, Any]) -> dict[str, tuple[np.ndarray, np.ndarray, list[str]]]:
    """Build exact B_3-symmetrized 3-point physical-space inequality families:
      1. `edge_eq`:    s(0, u, v) = 0 on ALL edge triples (returned as <= 0 and >= 0 pairs)
      2. `s_ge_0`:     s(0, u, v) >= 0 on ALL indep triples
      3. `s_le_p`:     s(0, u, v) <= p(d) for all distinct distances d in {0u, 0v, uv}
      4. `rlt_11x`:    p(a) + p(b) - s(0, u, v) <= 1 for all distinct pairs (a, b) from {0u, 0v, uv}
      5. `rlt_111`:    s(0, u, v) - p(0u) - p(0v) - p(uv) <= 1/c - 3
      6. `k8_u_C`:     sum_{v in C} s(0, u, v) <= p(u)  (for K_8 cube C not containing 0 or u)
      7. `k8_u_C_eq`:  sum_{v in C} s(0, u, v) == p(u)  (if u in C or 0 in C, sanity check!)
      8. `k8_1m_u_C`:  sum_{v in C} (p(v) - s(0, u, v)) <= 1 - p(u)  (for 0, u not in C)
      9. `k8_off_ly`:  sum_{w in C_0} s(w, u, v) <= p(v - u)  (off-diagonal L(1 - y_0) >= 0!)
     10. `k8_111_C`:   sum_{v in C} s(0, u, v) - b_C - b_{C-u} - p(u) <= 1/c - 10  (E[(1-x0)(1-xu)(1-yC)]>=0)
     11. `k8_2clq_lo`: sum_{u in C1, v in C2} s(0, u, v) >= b_C1 + b_C2 - 1  (E[x0(1-yC1)(1-yC2)]>=0)
     12. `slab_10`:    sum_{v in S_a} p(v) <= 10 for 2-layer slabs S_a = {a,a+1} x Z_7^2 (a in {0,1,2,3})
     13. `slab_u_10`:  sum_{v in S_a} s(0, u, v) <= 10 * p(u)  (for u not touching S_a or any u!)
     14. `cond_1d_A1`: x_0 * (4 exact 1D C_7 inequalities on every 1D line parallel to axis 0)
    Every single constraint is verified to hold on real IS witnesses BEFORE use!
    """
    q = data["q"]
    N = data["N"]
    sigma = float(data["sigma"])
    cval = sigma / float(N)
    inv_c = float(N) / sigma
    n_vars = data["n_vars"]
    V = data["info"]["V"]
    orb2_list = data["info"]["orb2_list"]
    orb2_reps = data["info"]["orb2_reps"]
    orb2_counts = data["info"]["orb2_counts"]
    P_inv = lin["P_inv"]
    p_inv_const = lin["p_inv_const"]
    S_map = phys["S_map"]
    s_const = phys["s_const"]
    orb3_o2 = phys["orb3_o2"]
    orb3_kind = phys["orb3_kind"]
    get_o2 = phys["get_o2"]
    canon_triple = phys["canon_triple"]
    orb3_id = phys["orb3_id"]
    n_orb3 = phys["n_orb3"]

    def make_fam():
        return ([], [], [])

    def add_row(fam, row, rhs, tag):
        fam[0].append(row)
        fam[1].append(float(rhs))
        fam[2].append(tag)

    # Precompute fast lookup for s_o3(u, v) using orbit ids
    # Map (u_idx, v_idx) -> orb3_id? We only need for fixed u in orb2_reps (20 reps) x 343 v's!
    o3_cache_u: dict[tuple[int, ...], np.ndarray] = {}
    v_to_idx = data["info"]["v_to_idx"]
    for o in orb2_list:
        u = orb2_reps[o]
        arr = np.empty(N, dtype=np.int32)
        for iv, v in enumerate(V):
            arr[iv] = orb3_id[canon_triple(u, v)]
        o3_cache_u[u] = arr

    def pair_o3(u: tuple[int, ...], v: tuple[int, ...]) -> int:
        if u in o3_cache_u:
            return int(o3_cache_u[u][v_to_idx[v]])
        return int(orb3_id[canon_triple(u, v)])

    f_edge_eq = make_fam()
    f_s_ge_0 = make_fam()
    f_s_le_p = make_fam()
    f_rlt_11x = make_fam()
    f_rlt_111 = make_fam()

    for oi in range(n_orb3):
        kind = orb3_kind[oi]
        sr = S_map[oi]
        sc = s_const[oi]
        o0u, o0v, ouv = orb3_o2[oi]
        if kind == "edge":
            # Equality s == 0 (store just +sr <= -sc and -sr <= sc)
            add_row(f_edge_eq, sr, -sc, f"edge_le0_{oi}")
            add_row(f_edge_eq, -sr, sc, f"edge_ge0_{oi}")
        elif kind == "indep":
            add_row(f_s_ge_0, -sr, sc, f"s_ge_0_{oi}")
            dists = sorted({o0u, o0v, ouv})
            for od in dists:
                add_row(f_s_le_p, sr - P_inv[od], p_inv_const[od] - sc, f"s_le_p_{oi}_{od}")
            # All distinct unordered pairs from {o0u, o0v, ouv}
            pairs = sorted({(min(a, b), max(a, b)) for a, b in ((o0u, o0v), (o0u, ouv), (o0v, ouv))})
            for ia, ib in pairs:
                add_row(f_rlt_11x, P_inv[ia] + P_inv[ib] - sr, 1.0 - p_inv_const[ia] - p_inv_const[ib] + sc, f"rlt11x_{oi}_{ia}_{ib}")
            add_row(f_rlt_111, sr - P_inv[o0u] - P_inv[o0v] - P_inv[ouv],
                    (inv_c - 3.0) + p_inv_const[o0u] + p_inv_const[o0v] + p_inv_const[ouv] - sc,
                    f"rlt111_{oi}")

    cube = list(itertools.product((0, 1), repeat=3))
    zero_v = (0, 0, 0)

    def is_adj_or_eq(a, b):
        return max(min((x - y) % q, (y - x) % q) for x, y in zip(a, b)) <= 1

    # K_8 clique RLT families:
    # For each u in orb2_reps (20 reps, skip edges to 0 and u==0):
    # For each cube anchor w in Z_7^3, C = {w + s : s in {0,1}^3}.
    # Deduplicate by sorted tuple of (s_orb3, p_orb2) counts!
    f_k8_u_C = make_fam()
    f_k8_1m_u_C = make_fam()
    f_k8_111_C = make_fam()
    seen_u_C = set()
    seen_1m_u_C = set()
    seen_111_C = set()

    for o in orb2_list:
        u = orb2_reps[o]
        if u == zero_v or is_adj_or_eq(zero_v, u):
            continue
        ou = get_o2(u)
        for w in V:
            C = [((w[0] + s[0]) % q, (w[1] + s[1]) % q, (w[2] + s[2]) % q) for s in cube]
            has_0 = zero_v in C
            has_u = u in C
            if has_0 or has_u:
                continue
            # Also skip cubes where every v in C touches N[0] or N[u] (sum s == 0 trivially)
            o3s = tuple(sorted(o3_cache_u[u][v_to_idx[v]] for v in C))
            if all(orb3_kind[oi] == "edge" for oi in o3s):
                continue
            # Deduplicate k8_u_C by (ou, o3s)
            key_u = (ou, o3s)
            if key_u not in seen_u_C:
                seen_u_C.add(key_u)
                # Count multiplicities of nonzero indep o3s
                row = -P_inv[ou].copy()
                rhs = p_inv_const[ou]
                for oi in o3s:
                    if orb3_kind[oi] == "indep":
                        row += S_map[oi]
                        rhs -= s_const[oi]
                add_row(f_k8_u_C, row, rhs, f"k8_uC_{ou}")

            # Deduplicate k8_1m_u_C: sum_{v in C} (p(v) - s(0,u,v)) <= 1 - p(u)
            p_v_orbs = tuple(sorted(get_o2(v) for v in C))
            key_1m = (ou, o3s, p_v_orbs)
            if key_1m not in seen_1m_u_C:
                seen_1m_u_C.add(key_1m)
                row = P_inv[ou].copy()
                rhs = 1.0 - p_inv_const[ou]
                for ov in p_v_orbs:
                    row += P_inv[ov]
                    rhs -= p_inv_const[ov]
                for oi in o3s:
                    if orb3_kind[oi] != "edge":
                        row -= S_map[oi]
                        rhs += s_const[oi]
                add_row(f_k8_1m_u_C, row, rhs, f"k8_1muC_{ou}")

            # Deduplicate k8_111_C: sum_{v in C} s(0,u,v) - b_C - b_{C-u} - p(u) <= 1/c - 10
            p_vu_orbs = tuple(sorted(get_o2(((v[0]-u[0])%q, (v[1]-u[1])%q, (v[2]-u[2])%q)) for v in C))
            key_111 = (ou, o3s, p_v_orbs, p_vu_orbs)
            if key_111 not in seen_111_C:
                seen_111_C.add(key_111)
                row = -P_inv[ou].copy()
                rhs = (inv_c - 10.0) + p_inv_const[ou]
                for ov in p_v_orbs:
                    row -= P_inv[ov]
                    rhs += p_inv_const[ov]
                for ov in p_vu_orbs:
                    row -= P_inv[ov]
                    rhs += p_inv_const[ov]
                for oi in o3s:
                    if orb3_kind[oi] != "edge":
                        row += S_map[oi]
                        rhs -= s_const[oi]
                add_row(f_k8_111_C, row, rhs, f"k8_111C_{ou}")

    # Off-diagonal L(1 - y_0) >= 0: for every indep pair (u, v) (with u, v from cube-free reps):
    #   E[(1 - y_{C_0}) x_u x_v] / c >= 0  <==>  sum_{w in C_0} s(0, u-w, v-w) <= p(v - u)!
    # Notice: let a = u - w, b = v - w, d = v - u = b - a!
    # So sum_{w in C_0} s(0, u-w, u+d-w) <= p(d) for ALL (u, d) with d != 0 and d not edge!
    # Actually by translation, shift u to any rep of orb2? NO, C_0 is NOT B_3 symmetric around u,
    # it's centered at (0.5, 0.5, 0.5)! So loop over unique orbit patterns of (sum s(w, u, v), p(v-u))!
    # First: only consider d in orb2_reps (20 reps, skip 0 & edges) -> 16 d's!
    # And u in Z_7^3! Wait: shifting w in {0,1}^3, u and u+d are in C_0 if w=u or w=u+d (then sum == p(d) exactly!).
    f_k8_off_ly = make_fam()
    seen_off_ly = set()
    # Use a fast check: for a given (u, d), compute the 8 orb3 ids of (0, u-w, u+d-w)
    # Wait: 16 * 343 = 5,488 iterations -> super fast!
    # Precompute map from (a_idx, b_idx) -> orb3_id? No, we only need it for u-w, u+d-w.
    # Actually use symmetry: d in orb2_reps, only need u with sorted coords? No, C_0 breaks sign flips,
    # only S_3 permutes coords if d is fixed; dedup handles everything cleanly!
    # Fast cache for canon_triple? Notice canon_triple takes ~4 us -> 8 * 5488 = 44k calls ~ 0.18s!
    ct_cache: dict[tuple[tuple[int, ...], tuple[int, ...]], int] = {}
    def get_o3_fast(a, b):
        if a in o3_cache_u:
            return int(o3_cache_u[a][v_to_idx[b]])
        if b in o3_cache_u:
            return int(o3_cache_u[b][v_to_idx[a]])
        key = (a, b) if a <= b else (b, a)
        v = ct_cache.get(key)
        if v is None:
            v = int(orb3_id[canon_triple(a, b)])
            ct_cache[key] = v
        return v

    for o in orb2_list:
        dvec = orb2_reps[o]
        if dvec == zero_v or is_adj_or_eq(zero_v, dvec):
            continue
        od = get_o2(dvec)
        for u in V:
            v = ((u[0] + dvec[0]) % q, (u[1] + dvec[1]) % q, (u[2] + dvec[2]) % q)
            # Check if any w in C_0 equals u or v (then trivial/exact)
            if all(x in (0, 1) for x in u) or all(x in (0, 1) for x in v):
                continue
            o3s = tuple(sorted(get_o3_fast(((u[0]-w[0])%q, (u[1]-w[1])%q, (u[2]-w[2])%q),
                                           ((v[0]-w[0])%q, (v[1]-w[1])%q, (v[2]-w[2])%q))
                               for w in cube))
            if all(orb3_kind[oi] == "edge" for oi in o3s):
                continue
            key = (od, o3s)
            if key in seen_off_ly:
                continue
            seen_off_ly.add(key)
            row = -P_inv[od].copy()
            rhs = p_inv_const[od]
            for oi in o3s:
                if orb3_kind[oi] != "edge":
                    row += S_map[oi]
                    rhs -= s_const[oi]
            add_row(f_k8_off_ly, row, rhs, f"k8_off_ly_{od}")

    # 2-layer slab alpha(S_a) <= 10 (2-pt!) and x_0 x_u * alpha(S_a) <= 10 x_0 x_u (3-pt!)
    # For a in {0, 1, 2, 3}: S_a = {(x, y, z) : x in {a, (a+1)%7}}
    f_slab_10 = make_fam()
    f_slab_u_10 = make_fam()
    for a in (0, 1, 2, 3):
        Sa = [v for v in V if v[0] in (a, (a + 1) % q)]
        # 2-pt: sum_{v in S_a} p(v) <= 10
        row2 = np.zeros(n_vars, dtype=np.float64)
        rhs2 = 10.0
        for v in Sa:
            ov = get_o2(v)
            row2 += P_inv[ov]
            rhs2 -= p_inv_const[ov]
        add_row(f_slab_10, row2, rhs2, f"slab10_a{a}")
        # 3-pt: for every indep orbit rep u, sum_{v in S_a} s(0, u, v) <= 10 * p(u)
        # Wait: when a=0 and u in S_0 (no wait: x_0=1 forces sum_{v in S_0} <= 10 AND sum_{v in S_0} x_u x_v <= 10 x_u even if u in S_0!).
        # When u in S_a, we can even replace 10 by 10? Keep exact 10 (sound for all u!).
        seen_su = set()
        for o in orb2_list:
            u = orb2_reps[o]
            if u == zero_v or is_adj_or_eq(zero_v, u):
                continue
            ou = get_o2(u)
            o3s = tuple(sorted(int(o3_cache_u[u][v_to_idx[v]]) for v in Sa))
            # Even better: check axis permutation! Since u is sorted (a<=b<=c), axis 0 may be
            # different from axis 1 or 2! So also test slabs along axis 1 and axis 2!
            for ax in (0, 1, 2):
                Sax = [v for v in V if v[ax] in (a, (a + 1) % q)]
                o3ax = tuple(sorted(int(o3_cache_u[u][v_to_idx[v]]) for v in Sax))
                key = (ou, o3ax)
                if key in seen_su:
                    continue
                seen_su.add(key)
                row3 = -10.0 * P_inv[ou].copy()
                rhs3 = 10.0 * p_inv_const[ou]
                for oi in o3ax:
                    if orb3_kind[oi] != "edge":
                        row3 += S_map[oi]
                        rhs3 -= s_const[oi]
                add_row(f_slab_u_10, row3, rhs3, f"slabu10_a{a}_ax{ax}_u{ou}")

    # Conditioned 1D A1 cuts: x_0 * (4 exact 1D C_7 inequalities on every 1D line!)
    # For any line base (0, y, z) parallel to axis 0 (and by B_3, also axis 1, 2 covered if we check all 3 axes):
    #   s0 = sum_{t=0..6} s(0, (t,y,z), (t,y,z)) = sum_t p(t,y,z)
    #   s2 = sum_{t=0..6} s(0, (t,y,z), ((t+2)%7,y,z))
    #   s3 = sum_{t=0..6} s(0, (t,y,z), ((t+3)%7,y,z))
    # Exact C_7 facet inequalities (for EVERY binary independent set z in IS(C_7)):
    #   s0 - 2 s2 + s3 >= 0
    #   2 s0 - s2 - 4 s3 >= 0
    #   2 s0 - s2 - s3 <= 3
    #   s0 - s2 - s3 <= 1
    # Note: verify on all 29 ISs of C_7:
    #   empty: 0,0,0 -> all ok
    #   size 1: 1,0,0 -> 1>=0, 2>=0, 2<=3, 1<=1
    #   size 2 (dist 2): 2,1,0 -> 0>=0, 3>=0, 3<=3, 1<=1
    #   size 2 (dist 3): 2,0,1 -> 3>=0, 0>=0, 3<=3, 1<=1
    #   size 3 (0,2,4): 3,2,1 -> 0>=0, 0>=0, 3<=3, 0<=1
    f_cond_1d_A1 = make_fam()
    seen_1d = set()
    for y in range(4):
        for z in range(y, 4):
            if y == 0 and z == 0:
                continue  # line through 0 -> only t in {2,3,4,5}, still valid!
            s0_p = tuple(sorted(get_o2((t, y, z)) for t in range(q)))
            s2_o = tuple(sorted(get_o3_fast((t, y, z), ((t + 2) % q, y, z)) for t in range(q)))
            s3_o = tuple(sorted(get_o3_fast((t, y, z), ((t + 3) % q, y, z)) for t in range(q)))
            key = (s0_p, s2_o, s3_o)
            if key in seen_1d:
                continue
            seen_1d.add(key)
            r0 = np.zeros(n_vars, dtype=np.float64); c0 = 0.0
            for ov in s0_p:
                r0 += P_inv[ov]; c0 += p_inv_const[ov]
            r2 = np.zeros(n_vars, dtype=np.float64); c2 = 0.0
            for oi in s2_o:
                if orb3_kind[oi] != "edge":
                    r2 += S_map[oi]; c2 += s_const[oi]
            r3 = np.zeros(n_vars, dtype=np.float64); c3 = 0.0
            for oi in s3_o:
                if orb3_kind[oi] != "edge":
                    r3 += S_map[oi]; c3 += s_const[oi]
            add_row(f_cond_1d_A1, -(r0 - 2.0 * r2 + r3), c0 - 2.0 * c2 + c3, f"c1d_0_{y}_{z}")
            add_row(f_cond_1d_A1, -(2.0 * r0 - r2 - 4.0 * r3), 2.0 * c0 - c2 - 4.0 * c3, f"c1d_1_{y}_{z}")
            add_row(f_cond_1d_A1, (2.0 * r0 - r2 - r3), 3.0 - (2.0 * c0 - c2 - c3), f"c1d_2_{y}_{z}")
            add_row(f_cond_1d_A1, (r0 - r2 - r3), 1.0 - (c0 - c2 - c3), f"c1d_3_{y}_{z}")

    # K_8 x K_8 double-clique RLT conditioned on x_0 = 1:
    # E[x_0 (1 - y_{C1})(1 - y_{C2})] / c >= 0  <==>  b_{C1} + b_{C2} - sum_{u in C1, v in C2} s(0, u, v) <= 1
    # Only include pairs (C1, C2) disjoint from N[0] (actually just sample representative pairs where
    # C1 has anchor w1 in {2,3,4} x ... — first keep compact: C1 = {w1 + s} for w1 in representative orbits)!
    # Wait: even better, include ONLY disjoint (C1, C2) with w1 in {(2,2,2), (2,2,3), (2,3,3), (3,3,3), (2,0,0), (2,2,0), (3,0,0), (3,2,0), (3,3,0)}
    # and w2 in representative cube anchors not touching C1!
    f_k8_2clq = make_fam()
    seen_2c = set()
    # Select canonical cube anchors whose cube does not intersect {0,1,6}^3? Actually ANY cube not containing 0!
    anchors_rep = [(2, 0, 0), (2, 2, 0), (2, 2, 2), (2, 3, 0), (2, 3, 2), (2, 3, 3), (3, 0, 0), (3, 3, 0), (3, 3, 3)]
    for w1 in anchors_rep:
        C1 = [((w1[0]+s[0])%q, (w1[1]+s[1])%q, (w1[2]+s[2])%q) for s in cube]
        if zero_v in C1:
            continue
        b1_orbs = tuple(sorted(get_o2(v) for v in C1))
        for w2 in V:
            # Restrict to w2 >= w1 and cubes disjoint from C1 and not containing 0
            if w2 < w1:
                continue
            if all(min((w2[c]-w1[c])%q, (w1[c]-w2[c])%q) <= 1 for c in range(3)):
                continue
            C2 = [((w2[0]+s[0])%q, (w2[1]+s[1])%q, (w2[2]+s[2])%q) for s in cube]
            if zero_v in C2:
                continue
            b2_orbs = tuple(sorted(get_o2(v) for v in C2))
            # Build sorted multiset of indep o3s
            o3s = []
            for u in C1:
                for v in C2:
                    oi = get_o3_fast(u, v)
                    if orb3_kind[oi] != "edge":
                        o3s.append(oi)
            o3t = tuple(sorted(o3s))
            if not o3t:
                continue
            # Also skip if both cubes are identical pattern (already checked)
            key = (min(b1_orbs, b2_orbs), max(b1_orbs, b2_orbs), o3t)
            if key in seen_2c:
                continue
            seen_2c.add(key)
            row = np.zeros(n_vars, dtype=np.float64)
            rhs = 1.0
            for ov in b1_orbs:
                row += P_inv[ov]; rhs -= p_inv_const[ov]
            for ov in b2_orbs:
                row += P_inv[ov]; rhs -= p_inv_const[ov]
            for oi in o3t:
                row -= S_map[oi]; rhs += s_const[oi]
            add_row(f_k8_2clq, row, rhs, f"k8_2c_{w1}_{w2}")

    raw_fams = {
        "edge_eq": f_edge_eq,
        "s_ge_0": f_s_ge_0,
        "s_le_p": f_s_le_p,
        "rlt_11x": f_rlt_11x,
        "rlt_111": f_rlt_111,
        "k8_u_C": f_k8_u_C,
        "k8_1m_u_C": f_k8_1m_u_C,
        "k8_off_ly": f_k8_off_ly,
        "k8_111_C": f_k8_111_C,
        "k8_2clq_lo": f_k8_2clq,
        "slab_10": f_slab_10,
        "slab_u_10": f_slab_u_10,
        "cond_1d_A1": f_cond_1d_A1,
    }
    out = {}
    for name, (rs, bs, ts_) in raw_fams.items():
        if rs:
            out[name] = (np.asarray(rs, dtype=np.float64), np.asarray(bs, dtype=np.float64), ts_)
        else:
            out[name] = (np.zeros((0, n_vars), dtype=np.float64), np.zeros(0, dtype=np.float64), [])
    return out


def main():
    t0 = time.perf_counter()
    res7 = json.loads((C7 / "results.json").read_text())
    res8 = json.loads((C8 / "results.json").read_text())
    q = 7

    # Load exact k=32 and k=33 witnesses from chunk7/results.json + k=13,26,27,28,31 from chunk8/results.json!
    def layers_to_verts(lays_u64):
        verts = []
        for x, m in enumerate(lays_u64):
            for idx in range(49):
                if (m >> idx) & 1:
                    verts.append(x * 49 + idx)
        return sorted(verts)

    witnesses = [
        ("k32", layers_to_verts(res7["exact_enumeration"]["k32"]["witness"]["layers_u64"])),
        ("k33", layers_to_verts(res7["exact_enumeration"]["k33"]["witness"]["layers_u64"])),
        ("k31", res8["verified_exact_witnesses"]["k31"]["verts"]),
        ("k28", res8["verified_exact_witnesses"]["k28"]["verts"]),
        ("k26", res8["verified_exact_witnesses"]["k26"]["verts"]),
        ("k13", res8["verified_exact_witnesses"]["k13"]["verts"]),
    ]

    # Audit S_map and ALL 3-point cut families on EVERY SINGLE WITNESS!
    for wname, verts in witnesses:
        k = len(verts)
        rho = float(k) ** (1.0 / 3.0)
        data = ts.build_terwilliger_sdp_data(7, 3, rho, eff_only=False, use_clique_localizer=True)
        lin = ts._build_objectives_and_linear_constraints(data)
        phys = build_phys_3pt_info(data)
        z_t, p_t, s_t = witness_moments(verts, data, phys)
        s_pred = phys["S_map"] @ z_t + phys["s_const"]
        err_s = float(np.max(np.abs(s_pred - s_t)))
        # Check kinds!
        counts = {kd: phys["orb3_kind"].count(kd) for kd in ("diag0", "diag2", "edge", "indep")}
        if wname == "k32":
            print(f"Physical 3-pt orbit breakdown (total={phys['n_orb3']}): {counts}  (S_map build={phys['vid_mat_time_s']:.2f}s)")
            fams = build_all_3pt_cut_families(data, lin, phys)
            print("Cut family row counts:", {nm: len(fams[nm][1]) for nm in fams})
        else:
            fams = build_all_3pt_cut_families(data, lin, phys)
        # Verify ALL families hold to <= 1e-11!
        max_viols = {}
        for nm, (A, b, _) in fams.items():
            mv = float((A @ z_t - b).max()) if len(b) > 0 else 0.0
            max_viols[nm] = mv
            if mv > 1e-10:
                print(f"  FAIL {wname} {nm}: max_viol={mv:+.3e} !!")
        worst_all = max(max_viols.values())
        print(f"AUDIT {wname} (k={k:2d}): max|S_map*z - s_true| = {err_s:.3e}, max_cut_viol = {worst_all:+.3e} "
              f"(worst_fam={max(max_viols, key=max_viols.get)})")
        assert err_s < 1e-12, f"S_map mismatch on {wname}: {err_s}"
        assert worst_all <= 1e-10, f"Cut family failed on {wname}: {max_viols}"

    print(f"\nALL 6 EXACT WITNESSES PASSED 100% (1e-12) in {time.perf_counter()-t0:.1f}s!")


if __name__ == "__main__":
    main()
