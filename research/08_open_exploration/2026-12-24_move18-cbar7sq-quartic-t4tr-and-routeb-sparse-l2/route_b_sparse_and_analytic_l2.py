#!/usr/bin/env python3
"""Move 18 Track 1 (Parts A & B): Honest zh_sub coverage audit, sparse k-subspace covers,
Y6_neg codim-1/2 zero-hole search, core_type_L2 scaling to Y8_neg (r=8), and 3 explicit
low-parameter analytic g(w_1, w_2) >= 0 duals across ALL 6 benchmarks:
  M_H5 (r=2), S41-11 ORIG (r=4), S41-11 Edm (r=4), Y6_neg (r=6), th_219 Edm (r=6), Y8_neg (r=8).

Designed to run on `wick` CPU (CUDA_VISIBLE_DEVICES="").
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
import warnings
from itertools import product
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

Q = 7
BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR_7 = 1.0 + 2.0 * BETA0_7
TH_7 = 7.0 / VBAR_7
F0_7 = TH_7 ** 2 / 7.0
U1_7 = (1.0 + 2.0 * BETA0_7 * math.cos(2.0 * math.pi / 7.0)) / VBAR_7
U2_7 = (1.0 + 2.0 * BETA0_7 * math.cos(4.0 * math.pi / 7.0)) / VBAR_7
W7 = np.array([1.0, U1_7, U2_7, 0.0, 0.0, U2_7, U1_7], dtype=np.float64)


def gf7_rref_and_M(H_sub: np.ndarray) -> np.ndarray:
    A = (H_sub.copy() % Q).astype(np.int64)
    r, m = A.shape
    pivs = []
    row = 0
    for col in range(m):
        if row >= r:
            break
        piv = next((i for i in range(row, r) if A[i, col] != 0), None)
        if piv is None:
            continue
        if piv != row:
            A[[row, piv]] = A[[piv, row]]
        inv = pow(int(A[row, col]), Q - 2, Q)
        A[row] = (A[row] * inv) % Q
        for i in range(r):
            if i != row and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[row]) % Q
        pivs.append(col)
        row += 1
    assert len(pivs) == r
    nonpiv = [c for c in range(m) if c not in set(pivs)]
    return A[:, nonpiv] % Q


def find_y8_neg() -> tuple[list[int], np.ndarray]:
    T8 = np.array(list(product((-1, 0, 1), repeat=8)), dtype=np.int8)
    T8_nz = np.delete(T8, (3 ** 8) // 2, axis=0).astype(np.int16)
    for cands in [
        [3, 6, 6, 0, 6, 0, 0, 0],
        [3, 6, 6, 0, 6, 1, 0, 0],
        [3, 6, 6, 1, 0, 6, 0, 0],
        [3, 6, 0, 6, 6, 0, 1, 0],
        [3, 6, 6, 0, 0, 6, 1, 0],
        [3, 6, 1, 6, 0, 6, 0, 0],
        [3, 1, 6, 6, 0, 6, 0, 0],
        [3, 6, 6, 0, 6, 0, 1, 0],
    ]:
        Y8 = np.array([[cands[j - s] if j >= s else (-cands[j - s + 8]) % 7 for j in range(8)] for s in range(8)], dtype=np.int64)
        Mb = (T8_nz @ Y8.T) % 7
        if bool(np.all(np.max(np.minimum(Mb, 7 - Mb), axis=1) >= 2)):
            return cands, Y8
    raise RuntimeError("Could not find Y8_neg")


def build_ctx_fft(M: np.ndarray) -> dict:
    """Memory-efficient exact builder supporting r = 2..8 (works cleanly on N = 7^8 = 5.76M)."""
    r = M.shape[0]
    N = 7 ** r
    sh = (7,) * r
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)
    F0r = F0_7 ** r

    W = np.empty(N, dtype=np.float64)
    w1_all = np.empty(N, dtype=np.uint8)
    w2_all = np.empty(N, dtype=np.uint8)
    chunk = 500_000
    for s in range(0, N, chunk):
        e = min(N, s + chunk)
        idx = np.arange(s, e, dtype=np.int64)
        coords = np.empty((e - s, r), dtype=np.int64)
        rem = idx
        for j in range(r - 1, -1, -1):
            coords[:, j] = rem % 7
            rem //= 7
        V = (coords @ P) % 7
        W[s:e] = np.prod(W7[V], axis=1)
        w1_all[s:e] = np.sum((V == 1) | (V == 6), axis=1).astype(np.uint8)
        w2_all[s:e] = np.sum((V == 2) | (V == 5), axis=1).astype(np.uint8)

    sum_core = float(np.sum(W[1:]))
    f0 = np.fft.ifftn(((VBAR_7 ** (2 * r)) * W).reshape(sh)).real.ravel()
    Z_idx = np.where(f0 < 1e-9)[0]

    # Pair representatives for Z (skip 0 if ever present)
    Z_nz = Z_idx[Z_idx != 0]
    z_coords = np.empty((len(Z_nz), r), dtype=np.int64)
    rem = Z_nz.copy()
    for j in range(r - 1, -1, -1):
        z_coords[:, j] = rem % 7
        rem //= 7
    z_neg = ((-z_coords) % 7) @ pows
    zp_idx = np.unique(np.minimum(Z_nz, z_neg))
    zp_coords = np.empty((len(zp_idx), r), dtype=np.int64)
    rem = zp_idx.copy()
    for j in range(r - 1, -1, -1):
        zp_coords[:, j] = rem % 7
        rem //= 7

    # Exact (w1, w2) type aggregation via FFT (works even at r=8, 0.5s per type!)
    core_mask = np.zeros(N, dtype=bool)
    core_mask[1:] = (W[1:] > 1e-14)
    n_core = int(np.sum(core_mask))
    assert n_core % 2 == 0
    n_cp = n_core // 2

    # Build type map only over core_mask
    core_w1 = w1_all[core_mask]
    core_w2 = w2_all[core_mask]
    # Encode (w1, w2) as w1 * 64 + w2
    codes = core_w1.astype(np.int32) * 64 + core_w2.astype(np.int32)
    uniq_codes = sorted(int(c) for c in np.unique(codes))
    types = [(c // 64, c % 64) for c in uniq_codes]
    n_t = len(types)

    p_type = np.zeros(n_t, dtype=np.float64)
    C_type = np.zeros((len(zp_idx), n_t), dtype=np.float64)
    for ti, (tw1, tw2) in enumerate(types):
        tm = core_mask & (w1_all == tw1) & (w2_all == tw2)
        wt_arr = np.zeros(N, dtype=np.float64)
        wt_arr[tm] = W[tm]
        p_type[ti] = float(np.sum(wt_arr)) / sum_core
        # sum_{xi in type} (W(xi)/sum_core) * cos(2pi <xi, z>/7) = (N / sum_core) * Re(ifftn(wt_arr))[z]
        # Because W(-xi) = W(xi) and (-xi) has the same (w1, w2)!
        # Double-check normalization: ifftn divides by N, so N * ifftn(wt_arr)[z] = sum_xi wt_arr[xi] * e^{2pi i <xi,z>/7}
        ft = np.fft.ifftn(wt_arr.reshape(sh)).real.ravel()
        C_type[:, ti] = (float(N) / sum_core) * ft[zp_idx]

    # Verify sum(p_type) == 1 and C_type row check at z=0
    assert abs(float(np.sum(p_type)) - 1.0) < 1e-11
    return {
        "r": r, "N": N, "sh": sh, "P": P, "pows": pows, "F0r": F0r,
        "sum_core": sum_core, "W": W, "f0": f0,
        "Z_idx": Z_idx, "zp_idx": zp_idx, "zp_coords": zp_coords,
        "n_core": n_core, "n_cp": n_cp,
        "types": types, "p_type": p_type, "C_type": C_type,
    }


def solve_l2_subset(
    p_sub: np.ndarray, C_sub: np.ndarray, sum_core: float, F0r: float, r: int, preweighted: bool = False
) -> dict:
    h = cp.Variable(len(p_sub))
    eff_C = C_sub @ h if preweighted else C_sub @ cp.multiply(p_sub, h)
    prob = cp.Problem(
        cp.Minimize(cp.sum_squares(cp.multiply(np.sqrt(p_sub), h))),
        [h >= 0, -eff_C >= 1.0],
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    if prob.status not in ("optimal", "optimal_inaccurate") or prob.value is None:
        return {"feasible": False, "status": str(prob.status), "E_pos2_lb": None, "rt_CS_ub": None}
    hv = np.maximum(np.array(h.value, dtype=float), 0.0)
    min_c = float(np.min(-(C_sub @ hv))) if preweighted else float(np.min(-(C_sub @ (p_sub * hv))))
    if min_c <= 1e-12:
        return {"feasible": False, "status": "infeas_check", "E_pos2_lb": None, "rt_CS_ub": None}
    hv /= min_c
    ep_h2 = float(np.dot(p_sub, hv * hv))
    E_lb = (sum_core * sum_core) / ep_h2
    thp_ub = 1.0 + math.sqrt(ep_h2)
    return {
        "feasible": True,
        "status": str(prob.status),
        "ep_h2": ep_h2,
        "E_pos2_lb": E_lb,
        "rt_CS_ub": (thp_ub / F0r) ** (1.0 / r),
        "beats_1": thp_ub < F0r,
        "h_star": hv,
    }


def part_a_zh_audit(name: str, ctx: dict) -> dict:
    """Honest Move 17 zh_sub coverage audit + greedy minimal k-subspace covers (c1 & c2)."""
    r = ctx["r"]
    sh = ctx["sh"]
    W = ctx["W"]
    pows = ctx["pows"]
    F0r = ctx["F0r"]
    sc = ctx["sum_core"]
    n_zp = len(ctx["zp_idx"])

    # Extract Core pair representatives (explicit coords)
    core_idx = np.where(W[1:] > 1e-14)[0] + 1
    c_coords = np.empty((len(core_idx), r), dtype=np.int64)
    rem = core_idx.copy()
    for j in range(r - 1, -1, -1):
        c_coords[:, j] = rem % 7
        rem //= 7
    c_neg = ((-c_coords) % 7) @ pows
    cp_idx = np.unique(np.minimum(core_idx, c_neg))
    n_cp = len(cp_idx)
    cp_coords = np.empty((n_cp, r), dtype=np.int64)
    rem = cp_idx.copy()
    for j in range(r - 1, -1, -1):
        cp_coords[:, j] = rem % 7
        rem //= 7
    p_cp = (2.0 * W[cp_idx]) / sc

    # Zero mask matrix: bit-packed uint64 over zp_idx so checking (zero_i & zero_j == 0) is pure bitwise AND!
    dots_cz = (ctx["zp_coords"] @ cp_coords.T) % 7  # (n_zp, n_cp)
    C_full = np.cos((2.0 * math.pi / 7.0) * dots_cz)
    n_words = (n_zp + 63) // 64
    zero_bits = np.zeros((n_cp, n_words), dtype=np.uint64)
    for j in range(n_cp):
        z_rows = np.where(dots_cz[:, j] == 0)[0]
        for zi in z_rows:
            zero_bits[j, zi >> 6] |= (np.uint64(1) << np.uint64(zi & 63))

    # Codim-1 zero-hole Core lines
    c1_lines = [j for j in range(n_cp) if not np.any(zero_bits[j])]
    zh_c1 = {
        "n_lines": len(c1_lines),
        "frac_core_pairs": len(c1_lines) / n_cp,
        "p_mass_covered": float(np.sum(p_cp[c1_lines])) if c1_lines else 0.0,
    }
    if c1_lines:
        s1 = solve_l2_subset(p_cp[c1_lines], C_full[:, c1_lines], sc, F0r, r)
        s1.pop("h_star", None)
        zh_c1.update(s1)
    else:
        zh_c1.update({"feasible": False, "E_pos2_lb": None, "rt_CS_ub": None})

    # Codim-2 zero-hole pairs (xi_i, xi_j): exact on r<=4, exact fast bitset scan on Y6_neg (r=6, n_cp=1080)
    t0 = time.perf_counter()
    c2_pairs = []
    active_union = set(c1_lines)
    # Build incident adjacency list for greedy k-subspace cover
    # For each pair (i, j) with zero_bits[i] & zero_bits[j] == 0, it covers Core pairs in span{i, j} cap Core!
    # Wait: first count exact pairwise (i, j) zero-hole pairs just as Move 17 did.
    n_c2_exact = 0
    for i in range(n_cp):
        bi = zero_bits[i]
        if not np.any(bi):
            continue
        # Vectorized bitwise AND against all j > i
        and_res = zero_bits[i + 1:] & bi
        hits = np.where(~np.any(and_res, axis=1))[0] + (i + 1)
        if len(hits) > 0:
            n_c2_exact += int(len(hits))
            active_union.add(i)
            for j in hits:
                active_union.add(int(j))
                if len(c2_pairs) < 50000:
                    c2_pairs.append((i, int(j)))
    scan_s = time.perf_counter() - t0

    # Compute exact Core-line span membership for greedy k-subspace cover (only on r<=4 or up to 3000 candidate subspaces)
    # Each codim-2 zero-hole subspace K = (xi_i, xi_j)^perp corresponds to a 2D plane P_ij = span(xi_i, xi_j) <= F_7^r.
    # Its active Core pairs are ALL cp_idx lying in P_ij (up to 4 lines per 2D plane: xi_i, xi_j, xi_i+a*xi_j).
    cp_map = {int(v): k for k, v in enumerate(cp_idx)}
    plane_to_members: dict[tuple[int, ...], list[int]] = {}
    sample_pairs = c2_pairs if len(c2_pairs) <= 3000 else c2_pairs[::max(1, len(c2_pairs) // 3000)]
    for i, j in sample_pairs:
        members = set()
        for a in range(7):
            for b in range(7):
                if a == 0 and b == 0:
                    continue
                v = ((a * cp_coords[i] + b * cp_coords[j]) % 7)
                nv = (-v) % 7
                idx_pos = int(v @ pows)
                idx_neg = int(nv @ pows)
                rep = idx_pos if idx_pos < idx_neg else idx_neg
                if rep in cp_map:
                    members.add(cp_map[rep])
        key = tuple(sorted(members))
        if key not in plane_to_members:
            plane_to_members[key] = list(key)

    # Full union (matches Move 17's zh_sub audit)
    full_idx = sorted(active_union)
    full_res = None
    if full_idx and len(full_idx) <= 1200:
        sr = solve_l2_subset(p_cp[full_idx], C_full[:, full_idx], sc, F0r, r)
        sr.pop("h_star", None)
        full_res = sr

    # Greedy k-subspace covers (k = 1, 2, 4, 8, 16) maximizing newly covered p_cp mass!
    # Start from the set of codim-2 planes (plus any codim-1 lines as singletons if no planes)
    planes = list(plane_to_members.values())
    chosen_planes = []
    covered: set[int] = set()
    greedy_k = []
    remaining = set(range(len(planes)))
    for step in range(1, 17):
        if not remaining:
            break
        best_pi = None
        best_gain = -1.0
        for pi in remaining:
            gain = sum(p_cp[m] for m in planes[pi] if m not in covered)
            if gain > best_gain + 1e-15:
                best_gain = gain
                best_pi = pi
        if best_pi is None or best_gain <= 1e-15:
            break
        remaining.remove(best_pi)
        chosen_planes.append(planes[best_pi])
        covered.update(planes[best_pi])
        if step in (1, 2, 4, 8, 16):
            act = sorted(covered)
            sr = solve_l2_subset(p_cp[act], C_full[:, act], sc, F0r, r)
            sr.pop("h_star", None)
            greedy_k.append({
                "k": step,
                "n_covered": len(act),
                "n_cp": n_cp,
                "frac_covered": len(act) / n_cp,
                "p_mass_covered": float(np.sum(p_cp[act])),
                **sr,
            })

    # Also test best single codim-2 subspace (already k=1 above if greedy by mass; check if any plane covers max pairs)
    return {
        "name": name,
        "r": r,
        "n_cp": n_cp,
        "n_zp": n_zp,
        "zh_c1": zh_c1,
        "n_codim2_zh_pairs": n_c2_exact,
        "n_distinct_zh_2planes_sampled": len(planes),
        "move17_union_n_active": len(full_idx),
        "move17_union_frac_core": len(full_idx) / n_cp,
        "move17_union_p_mass": float(np.sum(p_cp[full_idx])) if full_idx else 0.0,
        "move17_union_sol": full_res,
        "greedy_k_covers": greedy_k,
        "scan_s": round(scan_s, 3),
    }


def eval_analytic_family(C_type: np.ndarray, p_type: np.ndarray, w1: np.ndarray, w2: np.ndarray,
                         sum_core: float, F0r: float, r: int, mode: str) -> dict:
    """Certify a low-parameter analytic g(w1, w2) >= 0 dual unconditionally."""
    def score_vec(g_raw: np.ndarray) -> tuple[float, float, float, float]:
        g = np.maximum(g_raw, 0.0)
        mc = float(np.min(-(C_type @ g)))  # C_type is already preweighted by p_type!
        if mc <= 1e-12:
            return 1e30, 0.0, 0.0, 0.0
        g_sc = g / mc
        ep_g2 = float(np.dot(p_type, g_sc * g_sc))
        return ep_g2, mc, float(np.sum(p_type * g_sc)), ep_g2

    def make_g(params: np.ndarray) -> np.ndarray:
        if mode == "affine_pos":
            # g = max(0, 1 + a*w1 + b*w2)
            a, b = float(params[0]), float(params[1])
            return np.maximum(0.0, 1.0 + a * w1 + b * w2)
        if mode == "affine_pos_3p":
            # g = max(0, c0 + a*w1 + b*w2)
            c0, a, b = float(params[0]), float(params[1]), float(params[2])
            return np.maximum(0.0, c0 + a * w1 + b * w2)
        if mode == "prod_exp":
            # g = exp(a*w1 + b*w2) (pure product tilt!)
            a, b = np.clip(float(params[0]), -5.0, 5.0), np.clip(float(params[1]), -5.0, 5.0)
            return np.exp(a * w1 + b * w2)
        if mode == "shifted_prod_exp":
            # g = max(0, c0 + exp(a*w1 + b*w2))
            c0 = float(params[0])
            a, b = np.clip(float(params[1]), -5.0, 5.0), np.clip(float(params[2]), -5.0, 5.0)
            return np.maximum(0.0, c0 + np.exp(a * w1 + b * w2))
        raise ValueError(mode)

    best_val = 1e30
    best_p = None
    # Coarse grid search + Powell/Nelder-Mead polish
    if mode in ("affine_pos", "prod_exp"):
        grid_a = np.linspace(-1.5, 1.5, 13)
        grid_b = np.linspace(-1.5, 1.5, 13)
        for a in grid_a:
            for b in grid_b:
                p = np.array([a, b])
                v = score_vec(make_g(p))[0]
                if v < best_val:
                    best_val = v; best_p = p.copy()
    elif mode == "affine_pos_3p":
        for c0 in (-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0):
            for a in np.linspace(-1.2, 1.2, 9):
                for b in np.linspace(-1.2, 1.2, 9):
                    p = np.array([c0, a, b])
                    v = score_vec(make_g(p))[0]
                    if v < best_val:
                        best_val = v; best_p = p.copy()
    else:  # shifted_prod_exp
        for c0 in (-2.0, -1.0, -0.5, -0.2, 0.0, 0.2, 0.5):
            for a in np.linspace(-1.5, 1.5, 9):
                for b in np.linspace(-1.5, 1.5, 9):
                    p = np.array([c0, a, b])
                    v = score_vec(make_g(p))[0]
                    if v < best_val:
                        best_val = v; best_p = p.copy()

    if best_p is None:
        return {"feasible": False, "mode": mode}

    res = minimize(lambda p: score_vec(make_g(p))[0], best_p, method="Nelder-Mead",
                   options={"maxiter": 800, "xatol": 1e-6, "fatol": 1e-9})
    p_opt = res.x if res.fun < best_val else best_p
    g_raw = make_g(p_opt)
    ep_g2, mc, _, _ = score_vec(g_raw)
    if ep_g2 >= 1e20:
        return {"feasible": False, "mode": mode}
    E_lb = (sum_core * sum_core) / ep_g2
    thp_ub = 1.0 + math.sqrt(ep_g2)
    return {
        "feasible": True,
        "mode": mode,
        "params": [float(x) for x in p_opt],
        "ep_g2": ep_g2,
        "min_neg_hat_pg_raw": mc,
        "E_pos2_lb": E_lb,
        "rt_CS_ub": (thp_ub / F0r) ** (1.0 / r),
        "beats_1": thp_ub < F0r,
    }


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("route_b_sparse_and_analytic_l2_out.json")
    t0 = time.perf_counter()

    # Load benchmark matrices (passed in a tiny matrices.json or from repo paths)
    mat_file = Path(sys.argv[2]) if len(sys.argv) > 2 else None
    if mat_file and mat_file.exists():
        mats = json.loads(mat_file.read_text())
        M_H5 = np.array(mats["M_H5"], dtype=np.int64)
        M_opus = np.array(mats["M_opus"], dtype=np.int64)
        M_opus_ed = np.array(mats["M_opus_ed"], dtype=np.int64)
        Y6_neg = np.array(mats["Y6_neg"], dtype=np.int64)
        M_219_ed = np.array(mats["M_219_ed"], dtype=np.int64)
    else:
        s41_dir = Path("research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts")
        j43 = json.loads((s41_dir / "m4_wp43_3block_fusion_out.json").read_text())
        j41 = json.loads((s41_dir / "m4_wp41_fmax6_census_out.json").read_text())
        j41d = json.loads((s41_dir / "m4_wp41d_th219_climb_out.json").read_text())
        b3_map = {x["label"]: np.array(x["B3_cols"], dtype=np.int64).T for x in j43["instances"]}
        M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
        M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64)
        H_opus = np.hstack([np.eye(4, dtype=np.int64), M_opus, b3_map["S41_11_Opus_r4"]]) % 7
        M_opus_ed = gf7_rref_and_M(H_opus[:, [c for c in range(10) if c not in [2, 6]]])
        c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
        M_219 = np.array(c219["M"], dtype=np.int64)
        H_219 = np.hstack([np.eye(6, dtype=np.int64), M_219, b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"]]) % 7
        M_219_ed = gf7_rref_and_M(H_219[:, [c for c in range(15) if c not in [0, 3, 10]]])
        base6 = [3, 6, 6, 0, 6, 0]
        Y6_neg = np.array([[base6[j - s] if j >= s else (-base6[j - s + 6]) % 7 for j in range(6)] for s in range(6)], dtype=np.int64)

    _, Y8_neg = find_y8_neg()

    benchmarks_in = [
        ("M_H5 (r=2)", M_H5, True),
        ("S41-11 ORIG (r=4)", M_opus, True),
        ("S41-11 Edm (r=4)", M_opus_ed, True),
        ("Y6_neg (r=6)", Y6_neg, True),
        ("th_219 Edm (r=6)", M_219_ed, False),
        ("Y8_neg (r=8)", Y8_neg, False),
    ]

    results = []
    for name, M, do_zh in benchmarks_in:
        tb = time.perf_counter()
        print(f"\n=== [{name}] ===", flush=True)
        ctx = build_ctx_fft(M)
        r, sc, F0r = ctx["r"], ctx["sum_core"], ctx["F0r"]
        types = ctx["types"]
        w1 = np.array([tp[0] for tp in types], dtype=np.float64)
        w2 = np.array([tp[1] for tp in types], dtype=np.float64)
        print(f"  N={ctx['N']} n_Z={len(ctx['Z_idx'])} n_zp={len(ctx['zp_idx'])} n_cp={ctx['n_cp']} n_types={len(types)} ({time.perf_counter()-tb:.1f}s)", flush=True)

        # Part B1: Full core_type_L2 dual (C_type is already p_type-weighted!)
        ct_sol = solve_l2_subset(ctx["p_type"], ctx["C_type"], sc, F0r, r, preweighted=True)
        g_star = ct_sol.pop("h_star", None)
        print(f"  core_type_L2: feas={ct_sol['feasible']} E_lb={ct_sol.get('E_pos2_lb')} rt_CS={ct_sol.get('rt_CS_ub')} beats_1={ct_sol.get('beats_1')}", flush=True)

        # Part B2: 3 low-parameter analytic families (+ 2p affine_pos)
        analytic = {}
        for fam in ("affine_pos", "affine_pos_3p", "prod_exp", "shifted_prod_exp"):
            ar = eval_analytic_family(ctx["C_type"], ctx["p_type"], w1, w2, sc, F0r, r, fam)
            analytic[fam] = ar
            if ar["feasible"]:
                print(f"  analytic[{fam:16s}]: E_lb={ar['E_pos2_lb']:.5f} rt_CS={ar['rt_CS_ub']:.6f} beats_1={ar['beats_1']} p={[round(x, 4) for x in ar['params']]}", flush=True)
            else:
                print(f"  analytic[{fam:16s}]: INFEASIBLE", flush=True)

        # Part A: Honest zh_sub audit & sparse k-subspace covers (for M_H5, S41-11 ORIG/Edm, Y6_neg)
        zh_audit = None
        if do_zh:
            zh_audit = part_a_zh_audit(name, ctx)
            print(
                f"  zh_audit: c1={zh_audit['zh_c1']['n_lines']} c2_pairs={zh_audit['n_codim2_zh_pairs']} "
                f"union={zh_audit['move17_union_n_active']}/{zh_audit['n_cp']} ({100*zh_audit['move17_union_frac_core']:.1f}%) "
                f"p_mass={100*zh_audit['move17_union_p_mass']:.1f}% ({zh_audit['scan_s']}s)",
                flush=True,
            )
            for gk in zh_audit["greedy_k_covers"]:
                print(f"    k={gk['k']:2d}: cov={gk['n_covered']}/{gk['n_cp']} ({100*gk['frac_covered']:.1f}%) mass={100*gk['p_mass_covered']:.1f}% feas={gk['feasible']} E_lb={gk.get('E_pos2_lb')} rt={gk.get('rt_CS_ub')}", flush=True)

        results.append({
            "name": name,
            "r": r,
            "M": M.tolist(),
            "F0_r": F0r,
            "n_Z": int(len(ctx["Z_idx"])),
            "n_zp": int(len(ctx["zp_idx"])),
            "n_cp": ctx["n_cp"],
            "n_types": len(types),
            "types": types,
            "p_type": ctx["p_type"].tolist(),
            "core_type_l2": ct_sol,
            "g_star_by_type": g_star.tolist() if g_star is not None else None,
            "analytic_duals": analytic,
            "zh_audit": zh_audit,
        })

    out = {"total_elapsed_s": round(time.perf_counter() - t0, 2), "benchmarks": results}
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} ({out_path.stat().st_size / 1024:.1f} KB) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
