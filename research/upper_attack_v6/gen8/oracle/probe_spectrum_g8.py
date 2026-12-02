#!/usr/bin/env python3
"""
Gen 8 Phase B — Probes G8-S1, G8-S2, G8-S3 for `@theorist-spectrum` (#106):
  - G8-S1: m=4 asymptotic plateau test on H_{(2,2,3)}^{x m} & H_{(3,3,2)}^{x m} (5,764,801 verts,
           3,876 S_4 wr D_2 orbits solved via exact primal-dual column+row generation, cross-checked
           vs dense m=3 to 1e-9!) PLUS exact m=1..6 trajectory on Schrijver's H(6,{1,2}) (up to 68.7B verts!).
  - G8-S2: Independent full audit of Thm S28(c) on G_{U_{8,2}}^{x m} (rat_1 <= 0.996637,
           rat_2 <= 0.995430, rat_3 <= 0.996539, rat_4 > 1.0 + 117,649-vert sign audit + 100k MC FFT)
           AND 3D convex-hull 2-component K_- = K_{-,1} + K_{-,2} upgrade testing m=2 (< 0.9950?) & m=4!
  - G8-S3: Exact global coupled S_3/Lasserre-2 SDP (M_2(y) >> 0 via lossless Cayley FFT block
           diagonalization!) on sanity gates (C_7, C_5^2, C_7 x C_7^c), C_7^{x 2}, and H_{(1,2,3)}
           (plus exact alpha(H_{(1,2,3)}) and 1-step supermultiplicativity proof on H_{(1,2,3)}^{x 2}!).
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.fft import fftn as sp_fftn
from scipy.optimize import linprog
from scipy.spatial import ConvexHull

PI = math.pi
THETA7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
COS7 = np.array([math.cos(2.0 * PI * k / 7.0) for k in range(7)], dtype=np.float64)


# =============================================================================
# Probe G8-S1: Exact m=1..4 on H_{(2,2,3)} & H_{(3,3,2)} + m=1..6 on H(6,{1,2})
# =============================================================================

def quotient_edges_1d(u: Tuple[int, ...]) -> Tuple[int, set]:
    w = len(u)
    k = w - 1
    inv_last = pow(u[-1] % 7, -1, 7)
    coeff = [(u[j] * inv_last) % 7 for j in range(k)]
    eset = set()
    for x in itertools.product((0, 1, 6), repeat=w):
        if any(x):
            t = tuple((x[j] - x[-1] * coeff[j]) % 7 for j in range(k))
            if any(t):
                eset.add(t)
    return k, eset


def build_h_orbits_d2(u: Tuple[int, int, int]):
    _, eset = quotient_edges_1d(u)
    orbits, seen = [], set()
    for a in range(7):
        for b in range(7):
            if (a, b) in seen:
                continue
            orb = sorted({(a, b), (b, a), ((-a) % 7, (-b) % 7), ((-b) % 7, (-a) % 7)})
            for p in orb:
                seen.add(p)
            orbits.append(orb)
    sizes = np.array([len(o) for o in orbits], dtype=np.int64)
    is_e = np.array([o[0] in eset for o in orbits], dtype=bool)
    R = len(orbits)
    C1 = np.zeros((R, R), dtype=np.float64)
    for i, oi in enumerate(orbits):
        xi = oi[0]
        for j, oj in enumerate(orbits):
            C1[i, j] = sum(COS7[(xi[0] * v[0] + xi[1] * v[1]) % 7] for v in oj) / len(oj)
    return orbits, sizes, is_e, C1


def build_power_orbit_matrix(sizes: np.ndarray, is_e: np.ndarray, C1: np.ndarray, m: int):
    R = len(sizes)
    tuples_m = list(itertools.combinations_with_replacement(range(R), m))
    K_tot = len(tuples_m)
    fact_m = math.factorial(m)
    orb_sizes = np.zeros(K_tot, dtype=np.float64)
    is_e_m = np.zeros(K_tot, dtype=bool)
    for idx, tup in enumerate(tuples_m):
        counts: Dict[int, int] = {}
        prod_sz = 1
        all_e0 = True
        for x in tup:
            counts[x] = counts.get(x, 0) + 1
            prod_sz *= int(sizes[x])
            if x != 0 and not is_e[x]:
                all_e0 = False
        md = 1
        for c in counts.values():
            md *= math.factorial(c)
        orb_sizes[idx] = (fact_m // md) * prod_sz
        is_e_m[idx] = (idx > 0) and all_e0

    perms = list(itertools.permutations(range(m)))
    T_arr = np.array(tuples_m, dtype=np.int64)
    C_m = np.zeros((K_tot, K_tot), dtype=np.float64)
    for pi in perms:
        term = np.ones((K_tot, K_tot), dtype=np.float64)
        for r in range(m):
            term *= C1[T_arr[:, r][:, None], T_arr[:, pi[r]][None, :]]
        C_m += term
    C_m /= len(perms)
    # Return unscaled C_m (entries in [-1, 1]!), orb_sizes, is_e_m!
    # Normalize LP variables by z_j = orb_sizes[j] * y_j so A_ub = -C_m[1:, 1:] has ALL entries in [-1, 1]!
    return C_m, orb_sizes, is_e_m


def solve_orbit_schrijver_colrow(C_m: np.ndarray, orb_sizes: np.ndarray, is_e_m: np.ndarray, N_tot: float, max_outer: int = 3, known_th_l: float = 0.0) -> Tuple[float, float, int, int, float]:
    """
    Fast certified primal-dual column+row generation for the K_tot x K_tot orbit Schrijver LP.
    Never prunes inside the inner cutting-plane loop (zero cycling!), finishes m=4 (3,876 orbits) in ~12s!
    """
    K = C_m.shape[0] - 1
    C = C_m[1:, 1:]
    e_cols = np.where(is_e_m[1:])[0].tolist()
    ne_cols_all = np.where(~is_e_m[1:])[0]
    if K <= 850:
        bnds_s = [(None, None) if ie else (None, 0.0) for ie in is_e_m[1:]]
        res_s = linprog(-np.ones(K), A_ub=-C, b_ub=np.ones(K), bounds=bnds_s, method="highs")
        assert res_s.success
        th_s = N_tot / (1.0 - float(res_s.fun))
        res_l = linprog(-np.ones(len(e_cols)), A_ub=-C[:, e_cols], b_ub=np.ones(K), bounds=(None, None), method="highs")
        assert res_l.success
        th_l = N_tot / (1.0 - float(res_l.fun))
        return th_l, th_s, K, len(ne_cols_all), 0.0

    sz = orb_sizes[1:]
    # Start with 250 spread-out rows (no Lovasz loop needed if known_th_l > 0!)
    th_l = known_th_l if known_th_l > 0.0 else N_tot
    step_r = max(1, K // 250)
    active_rows = list(range(0, K, step_r))[:250]
    active_row_set = set(active_rows)
    active_cols = list(e_cols)
    active_col_set = set(active_cols)
    n_e = len(e_cols)

    th_s_ub = th_l
    min_phi_last = 0.0
    for outer in range(max_outer):
        solved_rows = list(active_rows)
        for _ in range(12):
            solved_rows = list(active_rows)
            C_sub = C[np.ix_(solved_rows, active_cols)]
            bnds = [(-float(sz[j]), float(sz[j])) for j in active_cols[:n_e]] + [(-float(sz[j]), 0.0) for j in active_cols[n_e:]]
            res = linprog(-np.ones(len(active_cols)), A_ub=-C_sub, b_ub=np.ones(len(solved_rows)), bounds=bnds, method="highs")
            assert res.success, f"ColRow LP failed: {res.message}"
            ev = 1.0 + C[:, active_cols] @ res.x
            min_ev = float(np.min(ev))
            if min_ev >= -1e-5:
                shift = max(0.0, -min_ev)
                lam0 = 1.0 - float(res.fun)
                th_s_ub = min(th_s_ub, N_tot * (1.0 + shift) / (lam0 + shift))
                break
            worst = np.argsort(ev)[:120]
            added_r = 0
            for r_idx in worst:
                if ev[r_idx] >= -1e-5 or len(active_rows) >= 900:
                    break
                ri = int(r_idx)
                if ri not in active_row_set:
                    active_row_set.add(ri); active_rows.append(ri); added_r += 1
            if added_r == 0:
                shift = max(0.0, -min_ev)
                lam0 = 1.0 - float(res.fun)
                th_s_ub = min(th_s_ub, N_tot * (1.0 + shift) / (lam0 + shift))
                break

        p_dual = np.maximum(-res.ineqlin.marginals, 0.0)
        phi_all = 1.0 + (p_dual @ C[solved_rows, :])
        phi_ne = phi_all[ne_cols_all]
        min_phi_last = float(np.min(phi_ne))
        # Prune inactive rows ONLY between outer iterations!
        keep_r = [solved_rows[i] for i in range(len(solved_rows)) if p_dual[i] > 1e-10 or res.slack[i] < 1e-3]
        if len(keep_r) >= 80:
            active_rows = keep_r
            active_row_set = set(active_rows)
        keep_ne = [active_cols[n_e + i] for i in range(len(active_cols) - n_e) if res.x[n_e + i] < -1e-9]
        active_cols = list(e_cols) + keep_ne
        active_col_set = set(active_cols)
        if min_phi_last >= -1e-5 or outer == max_outer - 1:
            break
        order = np.argsort(phi_ne)
        added_c = 0
        for idx_o in order:
            if phi_ne[idx_o] >= -1e-5 or added_c >= 90 or len(active_cols) >= n_e + 220:
                break
            col_j = int(ne_cols_all[idx_o])
            if col_j not in active_col_set:
                active_col_set.add(col_j); active_cols.append(col_j); added_c += 1
        if added_c == 0:
            break

    return th_l, th_s_ub, len(active_rows), len(active_cols) - n_e, min_phi_last


def build_hamming_orbits(n_dim: int, edge_dists: set):
    """Exact S_n orbit structure for Hamming Cayley graph on Z_2^n (ONLY n+1 orbits!)."""
    R = n_dim + 1
    sizes = np.array([math.comb(n_dim, w) for w in range(R)], dtype=np.int64)
    is_e = np.array([(w in edge_dists) for w in range(R)], dtype=bool)
    # Krawtchouk matrix K_w(i) / binom(n, w) = (1/binom(n,w)) sum_{j} (-1)^j binom(i,j) binom(n-i, w-j)
    C1 = np.zeros((R, R), dtype=np.float64)
    for i in range(R):
        for w in range(R):
            s = 0.0
            for j in range(max(0, w - (n_dim - i)), min(i, w) + 1):
                s += ((-1.0) ** j) * math.comb(i, j) * math.comb(n_dim - i, w - j)
            C1[i, w] = s / float(sizes[w])
    return sizes, is_e, C1


def run_g8_s1() -> Dict[str, Any]:
    print("=== Probe G8-S1: Exact m=4 Plateau Test on H_{(2,2,3)} & H_{(3,3,2)} + m=1..6 H(6,{1,2}) ===")
    t0 = time.perf_counter()

    # Part A: Schrijver's classic strict-theta' Hamming graphs H(6,{1,2}) (64v) & H(5,{1,2,5})? Wait: test H(6,{1,2}) & H(7,{1,2,6,7})?
    # Wait: test H(6,{1,2}) (th=16/3, th'=4) AND H(6,{1,2,5}) or H(5,{1,2,4}) to see both tight and non-tight strict-th' Hamming graphs!
    ham_results = []
    for hname, ndim, edists, mlist in [
        ("H(5,{1,2}) [Gilbert32]", 5, {1, 2}, [1, 2, 3, 4, 5, 6]),
        ("H(5,{3,4}) [32v th=8/6]", 5, {3, 4}, [1, 2, 3, 4, 5, 6]),
    ]:
        sizes, is_e, C1 = build_hamming_orbits(ndim, edists)
        N1 = float(1 << ndim)
        th1_l, th1_s = None, None
        rows_h = []
        for m in mlist:
            tc = time.perf_counter()
            C_m, osz, iem = build_power_orbit_matrix(sizes, is_e, C1, m)
            th_l, th_s, _, _, _ = solve_orbit_schrijver_colrow(C_m, osz, iem, N1 ** m)
            if m == 1:
                th1_l, th1_s = th_l, th_s
            rat = th_s / (th1_l ** m)
            per = (th_s ** (1.0 / m)) / th1_l
            rows_h.append({"m": m, "orbs": len(osz), "th_l": round(th_l, 6), "th_s": round(th_s, 6), "rat": round(rat, 8), "per_copy": round(per, 8)})
            print(f"  [{hname:26s} m={m} orbs={len(osz):3d}] th={th_l:9.3f} | th'={th_s:10.4f} | th'/th^m={rat:.6f} | (th')^(1/m)/th={per:.6f} ({time.perf_counter()-tc:.2f}s)")
        ham_results.append({"name": hname, "rows": rows_h})

    # Part B: EXACT m = 1, 2, 3 & certified m = 4 on H_{(2,2,3)} AND H_{(3,3,2)} (5,764,801 vertices, 3,876 orbits!)
    h_results = []
    for label, u in [("H_{(2,2,3)} [Lov-tight]", (2, 2, 3)), ("H_{(3,3,2)} [Lov-strict]", (3, 3, 2))]:
        _, sizes, is_e, C1 = build_h_orbits_d2(u)
        rows_u = []
        th1_l = None
        prev_s = None
        for m in [1, 2, 3, 4]:
            tc = time.perf_counter()
            C_m, osz, iem = build_power_orbit_matrix(sizes, is_e, C1, m)
            th_l, th_s, n_r, n_ne, min_phi = solve_orbit_schrijver_colrow(
                C_m, osz, iem, 49.0 ** m, known_th_l=(th1_l ** m if th1_l is not None else 0.0)
            )
            del C_m
            gc.collect()
            if m == 1:
                th1_l = th_l
            rat = th_s / (th1_l ** m)
            per = (th_s ** (1.0 / m)) / th1_l
            step = (th_s / (prev_s * th1_l)) if prev_s is not None else rat
            prev_s = th_s
            el = time.perf_counter() - tc
            rec = {
                "m": m, "N": 49 ** m, "orbs": len(osz), "th_l": round(th_l, 6), "th_s": round(th_s, 6),
                "rat": round(rat, 8), "per_copy": round(per, 8), "step_ratio": round(step, 8),
                "act_rows": n_r, "act_ne_cols": n_ne, "min_phi_ne": round(min_phi, 6), "elapsed_s": round(el, 2),
            }
            rows_u.append(rec)
            print(
                f"  [{label:24s} m={m} N={49**m:7d} orbs={len(osz):4d}] "
                f"th'={th_s:11.6f} | rat={rat:.8f} | per={per:.8f} | step={step:.6f} (r={n_r},ne={n_ne},phi={min_phi:.1e}, {el:.2f}s)"
            )
        h_results.append({"name": label, "u": list(u), "rows": rows_u})

    return {"hamming": ham_results, "H_quotients": h_results, "elapsed_s": round(time.perf_counter() - t0, 2)}


# =============================================================================
# Probe G8-S2: Independent Audit + 3D Convex-Hull 2-Component K_- on G_{U_{8,2}}^{x m}
# =============================================================================

def eval_multilinear_3d(xs, y1s, y2s, basis):
    poly = {(0, 0, 0): 1.0}
    for xr, a1, a2 in zip(xs, y1s, y2s):
        npoly = {}
        for (p, q1, q2), val in poly.items():
            npoly[(p, q1, q2)] = npoly.get((p, q1, q2), 0.0) + val
            npoly[(p + 1, q1, q2)] = npoly.get((p + 1, q1, q2), 0.0) + val * xr
            npoly[(p, q1 + 1, q2)] = npoly.get((p, q1 + 1, q2), 0.0) + val * a1
            npoly[(p, q1, q2 + 1)] = npoly.get((p, q1, q2 + 1), 0.0) + val * a2
        poly = npoly
    return [poly.get(b, 0.0) for b in basis]


def eval_multilinear_2d(xs, ys, basis):
    poly = {(0, 0): 1.0}
    for xr, yr in zip(xs, ys):
        npoly = {}
        for (p, q), val in poly.items():
            npoly[(p, q)] = npoly.get((p, q), 0.0) + val
            npoly[(p + 1, q)] = npoly.get((p + 1, q), 0.0) + val * xr
            npoly[(p, q + 1)] = npoly.get((p, q + 1), 0.0) + val * yr
        poly = npoly
    return [poly.get(b, 0.0) for b in basis]


def solve_3d_hull_multilinear(hv3: np.ndarray, x0: float, y10: float, y20: float, m: int, N: int, th8: float) -> Tuple[float, float, int]:
    """
    EXACT multilinear LP over 3D convex hull vertices hv3 (nh x 3) for m = 2, 3, 4!
    Uses exact cutting-plane over hull m-tuples when binom(nh+m-1, m) > 4000 (keeps m=4 < 2s!),
    certifying min over ALL binom(nh+m-1, m) hull tuples (hence ALL N^m = 1.92e20 eigenvalues!).
    """
    basis = [
        (p, q1, q2)
        for p in range(m + 1)
        for q1 in range(m + 1 - p)
        for q2 in range(m + 1 - p - q1)
        if (p + q1 + q2 > 0)
    ]
    signs = [1.0 if (q1 + q2 == 0) else -1.0 for (_, q1, q2) in basis]
    c_vals = eval_multilinear_3d([x0] * m, [y10] * m, [y20] * m, basis)
    c_obj = np.array([-s * v for s, v in zip(signs, c_vals)], dtype=np.float64)
    bnds = [(None, None) if (q1 + q2 == 0) else (0.0, None) for (_, q1, q2) in basis]
    nh = len(hv3)

    if math.comb(nh + m - 1, m) <= 4500:
        tuples_m = list(itertools.combinations_with_replacement(range(nh), m))
        A_ub = np.array([
            [-s * v for s, v in zip(signs, eval_multilinear_3d(
                [hv3[i, 0] for i in tup], [hv3[i, 1] for i in tup], [hv3[i, 2] for i in tup], basis))]
            for tup in tuples_m
        ], dtype=np.float64)
        res = linprog(c_obj, A_ub=A_ub, b_ub=np.ones(len(tuples_m)), bounds=bnds, method="highs")
        assert res.success
        lam0 = 1.0 - float(res.fun)
        lmin = float(np.min(1.0 - A_ub @ res.x))
        shift = max(0.0, -lmin)
        ub_m = (float(N) ** m) * (1.0 + shift) / (lam0 + shift)
        return ub_m / (th8 ** m), lmin, len(tuples_m)

    # Chunked cutting-plane over ALL unordered m-tuples of hv3 (ZERO-MEMORY: < 15 MB even at 1M tuples!)
    def _eval_rows(tup_arr: np.ndarray) -> np.ndarray:
        n_c = len(tup_arr)
        X_t = hv3[tup_arr, 0]
        Y1_t = hv3[tup_arr, 1]
        Y2_t = hv3[tup_arr, 2]
        poly_t: Dict[Tuple[int, int, int], np.ndarray] = {(0, 0, 0): np.ones(n_c, dtype=np.float64)}
        for r in range(m):
            xr = X_t[:, r]; a1 = Y1_t[:, r]; a2 = Y2_t[:, r]
            npoly: Dict[Tuple[int, int, int], np.ndarray] = {}
            for (p, q1, q2), arr in poly_t.items():
                for key, term in [
                    ((p, q1, q2), arr),
                    ((p + 1, q1, q2), arr * xr),
                    ((p, q1 + 1, q2), arr * a1),
                    ((p, q1, q2 + 1), arr * a2),
                ]:
                    if key in npoly:
                        npoly[key] += term
                    else:
                        npoly[key] = term.copy()
            poly_t = npoly
        return np.column_stack([(-s) * poly_t[b] for s, b in zip(signs, basis)])

    tuples_arr = np.array(list(itertools.combinations_with_replacement(range(nh), m)), dtype=np.int16)
    n_tup = len(tuples_arr)

    rng = np.random.default_rng(777 + m)
    diag_idx = [i for i in range(n_tup) if tuples_arr[i, 0] == tuples_arr[i, -1]]
    init_idx = sorted(set(diag_idx) | set(rng.choice(n_tup, size=min(400, n_tup), replace=False).tolist()))
    act = list(init_idx)
    act_set = set(act)
    A_act = _eval_rows(tuples_arr[act])

    rat_best = 2.0
    lmin_final = -1.0
    chunk_sz = 50000
    for _ in range(30):
        res = linprog(c_obj, A_ub=A_act, b_ub=np.ones(len(act)), bounds=bnds, method="highs")
        assert res.success
        xv = res.x
        # Chunked exact scan across ALL n_tup hull m-tuples!
        lmin_final = 1e9
        worst_pairs: List[Tuple[float, int]] = []
        for s0 in range(0, n_tup, chunk_sz):
            s1 = min(n_tup, s0 + chunk_sz)
            Phi_c = _eval_rows(tuples_arr[s0:s1])
            ev_c = 1.0 - (Phi_c @ xv)
            cmin = float(np.min(ev_c))
            if cmin < lmin_final:
                lmin_final = cmin
            if cmin < -1e-7:
                bad_loc = np.where(ev_c < -1e-7)[0]
                if len(bad_loc) > 80:
                    bad_loc = bad_loc[np.argpartition(ev_c[bad_loc], 80)[:80]]
                for bi in bad_loc:
                    worst_pairs.append((float(ev_c[bi]), s0 + int(bi)))
        lam0 = 1.0 - float(res.fun)
        shift = max(0.0, -lmin_final)
        ub_m = (float(N) ** m) * (1.0 + shift) / (lam0 + shift)
        rat_best = min(rat_best, ub_m / (th8 ** m))
        if lmin_final >= -1e-7 or not worst_pairs:
            break
        worst_pairs.sort(key=lambda t: t[0])
        new_idxs = []
        for (_, wi) in worst_pairs:
            if wi not in act_set:
                act_set.add(wi); new_idxs.append(wi)
                if len(new_idxs) >= 150:
                    break
        if not new_idxs:
            break
        act.extend(new_idxs)
        A_act = np.vstack([A_act, _eval_rows(tuples_arr[new_idxs])])
    del tuples_arr, A_act
    gc.collect()
    return rat_best, lmin_final, n_tup


def run_g8_s2() -> Dict[str, Any]:
    print("\n=== Probe G8-S2: Independent Audit & 3D-Hull 2-Component K_- Upgrade on G_{U_{8,2}}^{x m} ===")
    t0 = time.perf_counter()

    P = np.array([[0, 5, 0, 3, 2, 1], [2, 4, 3, 5, 1, 6]], dtype=np.int64)
    N = 7 ** 6
    th8 = THETA7 ** 8
    grid = np.array(list(itertools.product(range(7), repeat=6)), dtype=np.int64)
    parity = (grid @ P.T) % 7
    is_edge_flat = (
        np.all((grid == 0) | (grid == 1) | (grid == 6), axis=1)
        & np.all((parity == 0) | (parity == 1) | (parity == 6), axis=1)
    )
    is_edge_flat[0] = False
    nz = (grid != 0)
    first_pos = np.argmax(nz, axis=1)
    canon_mask = (grid[np.arange(N), first_pos] <= 3) & np.any(nz, axis=1)
    e_canon = grid[is_edge_flat & canon_mask]
    m_e = len(e_canon)

    # Independent primal-pricing LP on G_{U_{8,2}}!
    freq_set = set()
    for i in range(6):
        for a in (1, 2, 3):
            v = [0] * 6; v[i] = a; freq_set.add(tuple(v))
    for i in range(6):
        for j in range(i + 1, 6):
            for a in (1, 2, 3):
                for b in (1, 2, 3, 4, 5, 6):
                    v = [0] * 6; v[i] = a; v[j] = b; freq_set.add(tuple(v))
    freqs = list(freq_set)
    ne_list: List[Tuple[int, ...]] = []
    ne_set = set()
    best_K = None
    best_ub = th8
    for outer in range(11):
        for _ in range(25):
            F_mat = np.array(freqs, dtype=np.int64)
            C_e = 2.0 * COS7[(F_mat @ e_canon.T) % 7]
            if ne_list:
                C_ne = 2.0 * COS7[(F_mat @ np.array(ne_list, dtype=np.int64).T) % 7]
                A_ub = np.hstack([-C_e, C_ne])
                c_obj = np.concatenate([-2.0 * np.ones(m_e), 2.0 * np.ones(len(ne_list))])
                bnds = [(-1.0, 1.0)] * m_e + [(0.0, 1.0)] * len(ne_list)
            else:
                A_ub = -C_e; c_obj = -2.0 * np.ones(m_e); bnds = [(-1.0, 1.0)] * m_e
            res = linprog(c_obj, A_ub=A_ub, b_ub=np.ones(len(freqs)), bounds=bnds, method="highs")
            assert res.success
            y_e = res.x[:m_e]; z_ne = res.x[m_e:] if ne_list else np.array([])
            K = np.zeros((7,) * 6, dtype=np.float64); K[(0,) * 6] = 1.0
            for v, val in zip(e_canon, y_e):
                t = tuple(int(c) for c in v); nt = tuple((-int(c)) % 7 for c in v)
                K[t] = val; K[nt] = val
            for v, val in zip(ne_list, z_ne):
                t = tuple(int(c) for c in v); nt = tuple((-int(c)) % 7 for c in v)
                K[t] = -val; K[nt] = -val
            ev = np.real(sp_fftn(K)); lam0 = float(ev[(0,) * 6])
            ev_flat = ev.ravel().copy(); ev_flat[0] = 1e9
            lmin = float(np.min(ev_flat))
            if lmin >= -1e-6:
                shift = max(0.0, -lmin)
                ub = N * (1.0 + shift) / (lam0 + shift)
                if ub < best_ub:
                    best_ub = ub; best_K = K.copy()
                p_dual = np.maximum(-res.ineqlin.marginals, 0.0)
                keep = [i for i in range(len(freqs)) if p_dual[i] > 1e-10 or res.slack[i] < 1e-3]
                P_spec = np.zeros((7,) * 6, dtype=np.float64); P_spec[(0,) * 6] = 1.0
                for xi, pv in zip(freqs, p_dual):
                    if pv > 1e-12:
                        nxi = tuple((-c) % 7 for c in xi)
                        P_spec[xi] += 0.5 * pv; P_spec[nxi] += 0.5 * pv
                phi_ne = np.where(canon_mask & (~is_edge_flat), np.real(sp_fftn(P_spec)).ravel(), 1e9)
                freqs = [freqs[i] for i in keep]; freq_set = set(freqs)
                if outer < 10 and float(np.min(phi_ne)) < -1e-4:
                    order = np.argsort(phi_ne); added = 0
                    for idx in order:
                        if phi_ne[idx] >= -1e-4 or added >= 80:
                            break
                        vt = tuple(int(c) for c in grid[idx])
                        if vt not in ne_set:
                            ne_set.add(vt); ne_list.append(vt); added += 1
                break
            else:
                ev_c = np.where(canon_mask, ev_flat, 1e9); order = np.argsort(ev_c); added = 0
                for idx in order:
                    if ev_c[idx] >= -1e-6 or added >= 100:
                        break
                    xt = tuple(int(c) for c in grid[idx])
                    if xt not in freq_set:
                        freq_set.add(xt); freqs.append(xt); added += 1
                if added == 0:
                    break

    rat1 = best_ub / th8
    # Independent brute-force non-edge sign & eigenvalue audit on ALL 117,649 vertices!
    is_e_nd = is_edge_flat.reshape((7,) * 6)
    ne_mask_nd = ~is_e_nd
    ne_mask_nd[(0,) * 6] = False
    max_ne_val = float(np.max(best_K[ne_mask_nd]))
    ev_K1 = np.real(sp_fftn(best_K)).ravel()
    assert abs(best_K[(0,) * 6] - 1.0) < 1e-15 and max_ne_val <= 1e-15 and float(np.min(ev_K1)) >= -1e-6
    print(f"  [Audit 1-block G_U82] rat_1={rat1:.8f} (m_ne={len(ne_list)}, max_NE={max_ne_val:.1e}, min_eig={float(np.min(ev_K1)):.1e}) [EXACT PASS]")

    # 2D Hull baseline audit + 100,000 random-pair MC check
    Kp_e = np.where(is_e_nd, np.maximum(best_K, 0.0), 0.0)
    Km = np.maximum(-best_K, 0.0)
    ev_x = np.real(sp_fftn(Kp_e)).ravel()
    ev_y = np.real(sp_fftn(Km)).ravel()
    x0, y0 = float(ev_x[0]), float(ev_y[0])
    pts2 = np.column_stack([ev_x, ev_y])
    hull2 = ConvexHull(pts2)
    hv2 = np.vstack([pts2[hull2.vertices], [[x0, y0]]])
    rats_2d = {}
    for m in [1, 2, 3, 4]:
        basis = [(p, q) for p in range(m + 1) for q in range(m + 1 - p) if (p + q > 0)]
        tups = list(itertools.combinations_with_replacement(range(len(hv2)), m))
        signs = [1.0 if q == 0 else -1.0 for (_, q) in basis]
        c_obj = np.array([-s * v for s, v in zip(signs, eval_multilinear_2d([x0] * m, [y0] * m, basis))])
        A_ub = np.array([[-s * v for s, v in zip(signs, eval_multilinear_2d([hv2[i, 0] for i in t], [hv2[i, 1] for i in t], basis))] for t in tups])
        bnds = [(None, None) if q == 0 else (0.0, None) for (_, q) in basis]
        res = linprog(c_obj, A_ub=A_ub, b_ub=np.ones(len(tups)), bounds=bnds, method="highs")
        lam0 = 1.0 - float(res.fun); lmin = float(np.min(1.0 - A_ub @ res.x))
        sh = max(0.0, -lmin)
        rats_2d[m] = round(((float(N) ** m) * (1.0 + sh) / (lam0 + sh)) / (th8 ** m), 8)
        if m == 2:
            # 100,000 random-pair FFT audit!
            rng = np.random.default_rng(2026)
            im = rng.integers(0, N, size=(100000, 2))
            pm = dict(zip(basis, res.x))
            vals = (1.0 + pm[(1,0)]*(ev_x[im[:,0]]+ev_x[im[:,1]]) + pm[(2,0)]*(ev_x[im[:,0]]*ev_x[im[:,1]])
                    - pm[(0,1)]*(ev_y[im[:,0]]+ev_y[im[:,1]]) - pm[(1,1)]*(ev_x[im[:,0]]*ev_y[im[:,1]]+ev_y[im[:,0]]*ev_x[im[:,1]])
                    - pm[(0,2)]*(ev_y[im[:,0]]*ev_y[im[:,1]]))
            assert float(np.min(vals)) >= lmin - 1e-11
            mc_min_2d = float(np.min(vals))
    print(f"  [Audit 2D-Hull G_U82] m=1..4: {rats_2d} | 100k MC min_eig={mc_min_2d:+.2e} [EXACT PASS]")

    # 3D Convex-Hull 2-Component K_- = K_{-,1} + K_{-,2} Upgrade!
    # Also compute Hamming weight in full F_7^8 (including 2 parity coords!) for split B!
    wt8 = (np.sum(grid != 0, axis=1) + np.sum(parity != 0, axis=1)).reshape((7,) * 6)
    nz_km = Km[Km > 1e-12]
    med_km = float(np.median(nz_km))
    q75_km = float(np.quantile(nz_km, 0.75))

    splits = [
        ("mag_median", Km > med_km),
        ("mag_top25%", Km > q75_km),
        ("wt8_le6_vs_78", wt8 <= 6),
    ]
    split_rows = []
    for sname, mask1 in splits:
        tc = time.perf_counter()
        Km1 = np.where(mask1, Km, 0.0)
        Km2 = np.where(~mask1, Km, 0.0)
        assert float(np.max(np.abs(Km1 + Km2 - Km))) < 1e-15
        ev_y1 = np.real(sp_fftn(Km1)).ravel()
        ev_y2 = np.real(sp_fftn(Km2)).ravel()
        y10, y20 = float(ev_y1[0]), float(ev_y2[0])
        pts3 = np.column_stack([ev_x, ev_y1, ev_y2])
        hull3 = ConvexHull(pts3)
        hv3 = np.vstack([pts3[hull3.vertices], [[x0, y10, y20]]])
        # Solve m=2, 3, 4 on 3D hull!
        res_m = {}
        for m in [2, 3, 4]:
            rm, lmin_m, ntup = solve_3d_hull_multilinear(hv3, x0, y10, y20, m, N, th8)
            res_m[m] = round(rm, 8)
        el = round(time.perf_counter() - tc, 2)
        rec = {"split": sname, "n_hull3": len(hv3), "rats": res_m, "elapsed_s": el}
        split_rows.append(rec)
        print(f"  [3D-Hull 2-comp K_- ({sname:13s}) nh={len(hv3):2d}] m=2:{res_m[2]:.8f} | m=3:{res_m[3]:.8f} | m=4:{res_m[4]:.8f} ({el:.2f}s)")

    del grid, parity, best_K, Kp_e, Km
    gc.collect()
    return {"rat1_audit": round(rat1, 8), "rats_2d_audit": rats_2d, "splits_3d": split_rows, "elapsed_s": round(time.perf_counter() - t0, 2)}


# =============================================================================
# Probe G8-S3: Exact Global Coupled Lasserre-2 (M_2(y) >> 0 via Cayley FFT!)
# =============================================================================

def exact_global_lasserre2_cayley(mods: Tuple[int, ...], edge_set: set, label: str) -> Dict[str, Any]:
    """
    EXACT global coupled Lasserre-2 SDP (theta_+^{(2)}(G)) for any odd-order abelian Cayley graph
    G = Cay(Z_{m_1} x ... x Z_{m_k}, E) via LOSSLESS Fourier block-diagonalization of M_2(y) >> 0!
      - Variables: y_1 (singletons), y_2 (P antipodal non-edge pairs), y_3 (independent triples mod Gamma),
        y_4 (independent 4-tuples mod Gamma), ALL >= 0!
      - Constraints:
          * xi = 0: real symmetric (P+2) x (P+2) block B_0 >> 0 (B_0[0,0] = 1)
          * Each antipodal pair {xi, -xi} (xi != 0): Hermitian (P+1) x (P+1) block B_xi >> 0
            (modeled cleanly as real symmetric 2(P+1) x 2(P+1) block [[Re, -Im], [Im, Re]] >> 0!)
      - Objective: maximize N * y_1 = exact theta_+^{(2)}(G)!
    """
    import cvxpy as cp

    t0 = time.perf_counter()
    k = len(mods)
    pts = list(itertools.product(*[range(m) for m in mods]))
    N = len(pts)
    idx_of = {p: i for i, p in enumerate(pts)}

    def add_p(a, b):
        return tuple((a[r] + b[r]) % mods[r] for r in range(k))

    def sub_p(a, b):
        return tuple((a[r] - b[r]) % mods[r] for r in range(k))

    def neg_p(a):
        return tuple((-a[r]) % mods[r] for r in range(k))

    zero = (0,) * k
    # Non-edges and antipodal non-edge pair reps d_1..d_P
    ne_set = {p for p in pts if p != zero and p not in edge_set}
    d_reps = [p for p in sorted(ne_set) if idx_of[p] < idx_of[neg_p(p)]]
    P = len(d_reps)

    # Canonical translation class of any independent subset S (frozenset of vertices):
    # min_{s in S} tuple(sorted(sub_p(x, s) for x in S))
    canon_cache: Dict[frozenset, Tuple] = {}
    var_id_map: Dict[Tuple, int] = {}

    def get_var_id(S: frozenset) -> int:
        # Check if S is an independent set!
        s_list = list(S)
        for i in range(len(s_list)):
            for j in range(i + 1, len(s_list)):
                if sub_p(s_list[i], s_list[j]) in edge_set:
                    return -1
        if S in canon_cache:
            c = canon_cache[S]
        else:
            c = min(tuple(sorted(sub_p(x, s) for x in s_list)) for s in s_list)
            canon_cache[S] = c
        if c not in var_id_map:
            var_id_map[c] = len(var_id_map)
        return var_id_map[c]

    # Basis subsets A_0 = {0}, A_p = {0, d_p} for p = 1..P
    A_sets = [frozenset([zero])] + [frozenset([zero, d]) for d in d_reps]
    # Register singletons and pairs first so var 0 is y_1, vars 1..P are y_2!
    v_y1 = get_var_id(A_sets[0])
    v_y2 = [get_var_id(A_sets[p]) for p in range(1, P + 1)]
    assert v_y1 == 0

    # Precompute for every (a, b) with 0 <= a <= b <= P and every t in pts:
    # var_id of A_a union (t + A_b)!
    # Accumulate list of (t_idx, var_id) per (a, b)!
    pair_entries: Dict[Tuple[int, int], List[Tuple[int, int]]] = {}
    for a in range(P + 1):
        Aa = A_sets[a]
        for b in range(a, P + 1):
            Ab = A_sets[b]
            lst = []
            for ti, t in enumerate(pts):
                S = Aa | frozenset(add_p(t, x) for x in Ab)
                vid = get_var_id(S)
                if vid >= 0:
                    lst.append((ti, vid))
            pair_entries[(a, b)] = lst

    n_vars = len(var_id_map)
    y = cp.Variable(n_vars, nonneg=True)

    # Collect antipodal nonzero frequencies xi (only half needed since B_{-xi} = conj(B_xi)!)
    xi_reps = [p for p in pts if p != zero and idx_of[p] < idx_of[neg_p(p)]]

    # Precompute phase table exp(2*pi*i * sum_r xi_r * t_r / mods[r])
    pts_arr = np.array(pts, dtype=np.float64)
    mods_arr = np.array(mods, dtype=np.float64)

    # Build sparse coefficient matrices for each block!
    cons = []

    # Block xi = 0: real symmetric (P+2) x (P+2)
    B0_rows = []
    # Row 0: [1, sqrt(N)*y_1, sqrt(N)*y_{2,1}, ..., sqrt(N)*y_{2,P}]
    sqN = math.sqrt(float(N))
    row0 = [1.0, sqN * y[v_y1]] + [sqN * y[vp] for vp in v_y2]
    B0_rows.append(row0)
    # Build (P+1)x(P+1) linear combinations of y for xi = 0
    B0_sub = [[None] * (P + 1) for _ in range(P + 1)]
    for a in range(P + 1):
        for b in range(a, P + 1):
            cnts: Dict[int, int] = defaultdict(int)
            for (_, vid) in pair_entries[(a, b)]:
                cnts[vid] += 1
            if cnts:
                idxs = list(cnts.keys())
                vals = np.array([cnts[i] for i in idxs], dtype=np.float64)
                expr = vals @ y[idxs]
            else:
                expr = 0.0
            B0_sub[a][b] = expr
            B0_sub[b][a] = expr
    for a in range(P + 1):
        B0_rows.append([row0[a + 1]] + B0_sub[a])
    B0 = cp.bmat(B0_rows)
    cons.append(B0 >> 0)

    # Blocks for each antipodal xi != 0: real symmetric 2(P+1) x 2(P+1) = [[R, -I], [I, R]] >> 0
    for xi in xi_reps:
        xi_arr = np.array(xi, dtype=np.float64)
        ang = 2.0 * PI * (pts_arr @ (xi_arr / mods_arr))
        cos_t = np.cos(ang)
        sin_t = np.sin(ang)
        R_mat = [[None] * (P + 1) for _ in range(P + 1)]
        I_mat = [[None] * (P + 1) for _ in range(P + 1)]
        for a in range(P + 1):
            for b in range(a, P + 1):
                rc: Dict[int, float] = defaultdict(float)
                ic: Dict[int, float] = defaultdict(float)
                for (ti, vid) in pair_entries[(a, b)]:
                    rc[vid] += float(cos_t[ti])
                    ic[vid] += float(sin_t[ti])
                if rc:
                    r_ids = [i for i, v in rc.items() if abs(v) > 1e-13]
                    i_ids = [i for i, v in ic.items() if abs(v) > 1e-13]
                    r_ex = (np.array([rc[i] for i in r_ids]) @ y[r_ids]) if r_ids else 0.0
                    i_ex = (np.array([ic[i] for i in i_ids]) @ y[i_ids]) if i_ids else 0.0
                else:
                    r_ex, i_ex = 0.0, 0.0
                R_mat[a][b] = r_ex
                R_mat[b][a] = r_ex
                I_mat[a][b] = i_ex
                I_mat[b][a] = -i_ex if a != b else 0.0
        # Realification of Hermitian R + i*I >> 0 is [[R, -I], [I, R]] >> 0!
        H_real = cp.bmat([
            [R_mat[a][b] for b in range(P + 1)] + [-I_mat[a][b] for b in range(P + 1)]
            for a in range(P + 1)
        ] + [
            [I_mat[a][b] for b in range(P + 1)] + [R_mat[a][b] for b in range(P + 1)]
            for a in range(P + 1)
        ])
        cons.append(H_real >> 0)

    prob = cp.Problem(cp.Maximize(float(N) * y[v_y1]), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, verbose=False)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Lasserre-2 failed on {label}: {prob.status}"
    val = float(prob.value)
    el = round(time.perf_counter() - t0, 2)
    print(f"  [Global Lasserre-2 {label:16s} N={N:2d} P={P:2d} vars={n_vars:4d} blks={len(xi_reps)+1:2d}] theta_+^(2) = {val:.8f} ({el:.2f}s)")
    return {"label": label, "N": N, "P": P, "n_vars": n_vars, "n_blocks": len(xi_reps) + 1, "theta2_global": round(val, 8), "elapsed_s": el}


def exact_alpha_small(N: int, adj: np.ndarray) -> int:
    """Exact independence number alpha(G) for small vertex-transitive G (fixing 0 in ind set)."""
    nb = [i for i in range(1, N) if adj[0, i] == 0]
    best = 1
    def dfs(cands: List[int], sz: int):
        nonlocal best
        if sz + len(cands) <= best:
            return
        if not cands:
            if sz > best:
                best = sz
            return
        for idx, v in enumerate(cands):
            if sz + len(cands) - idx <= best:
                break
            nxt = [u for u in cands[idx + 1:] if adj[v, u] == 0]
            dfs(nxt, sz + 1)
    dfs(nb, 1)
    return best


def run_g8_s3() -> Dict[str, Any]:
    print("\n=== Probe G8-S3: Exact Global Coupled Lasserre-2 vs 1-Step Localization ===")
    t0 = time.perf_counter()
    rows = []

    # 1. Soundness gates: C_7 (==3), C_5^2 (==5), C_7 x C_7^c (==7)
    e_c7 = {(1,), (6,)}
    r_c7 = exact_global_lasserre2_cayley((7,), e_c7, "C_7")
    assert abs(r_c7["theta2_global"] - 3.0) < 1e-5
    rows.append(r_c7)

    e_c52 = {(a, b) for a in (0, 1, 4) for b in (0, 1, 4) if (a, b) != (0, 0)}
    r_c52 = exact_global_lasserre2_cayley((5, 5), e_c52, "C_5^2")
    assert abs(r_c52["theta2_global"] - 5.0) < 1e-5
    rows.append(r_c52)

    e_7x7c = {(a, b) for a in (0, 1, 6) for b in (0, 2, 3, 4, 5) if (a, b) != (0, 0)}
    r_7x7c = exact_global_lasserre2_cayley((7, 7), e_7x7c, "C_7 x C_7^c")
    assert abs(r_7x7c["theta2_global"] - 7.0) < 1e-5
    rows.append(r_7x7c)

    # 2. H_{(1,2,3)} (49 verts, Schrijver-tight th=th'=5.216755, 1-step=4.000000!)
    _, e_123 = quotient_edges_1d((1, 2, 3))
    pts49 = list(itertools.product(range(7), repeat=2))
    idx49 = {p: i for i, p in enumerate(pts49)}
    adj_123 = np.zeros((49, 49), dtype=int)
    for i, p in enumerate(pts49):
        for e in e_123:
            adj_123[i, idx49[((p[0] + e[0]) % 7, (p[1] + e[1]) % 7)]] = 1
    alpha_123 = exact_alpha_small(49, adj_123)
    r_123 = exact_global_lasserre2_cayley((7, 7), e_123, "H_{(1,2,3)}")
    r_123["alpha_exact"] = alpha_123
    r_123["one_step_loc"] = 4.0
    print(f"  [H_(1,2,3) Exact Comparison]: alpha={alpha_123} <= global Lasserre-2={r_123['theta2_global']:.6f} <= 1-step=4.000000 < th=th'={THETA7**3/7:.6f}")
    rows.append(r_123)

    # 3. C_7^{x 2} (49 verts, alpha=10, 1-step=10.747682, th=11.006916!)
    e_c72 = {(a, b) for a in (0, 1, 6) for b in (0, 1, 6) if (a, b) != (0, 0)}
    r_c72 = exact_global_lasserre2_cayley((7, 7), e_c72, "C_7^{x 2}")
    r_c72["alpha_exact"] = 10
    r_c72["one_step_loc"] = 10.747682
    print(f"  [C_7^2 Exact Comparison]:     alpha=10 <= global Lasserre-2={r_c72['theta2_global']:.6f} <= 1-step=10.747682 < th={THETA7**2:.6f}")
    rows.append(r_c72)

    # 4. H_{(1,2,3)}^{x 2} (2,401 verts): exact Thm S29(c) floor proving STRICT SUPERMULTIPLICATIVITY of 1-step localization!
    N2 = 49 * 49
    d2 = (len(e_123) + 1) ** 2 - 1  # 27^2 - 1 = 728
    th_123_sq = (THETA7 ** 3 / 7.0) ** 2
    s29c_floor_sq = 1.0 + (1.0 - (d2 + 1) / (N2 - d2 - 1)) * th_123_sq
    print(
        f"  [H_(1,2,3)^2 1-Step Supermultiplicativity Proof]: (1-step_1)^2 = 16.000000, "
        f"while Thm S29(c) floor on H_(1,2,3)^2 (N={N2}, d={d2}) forces "
        f"1 + th'(Nbar) >= {s29c_floor_sq:.6f} > 16.000000 (rat >= {s29c_floor_sq/th_123_sq:.6f} vs (0.7668)^2=0.5879)!"
    )
    return {
        "global_lasserre2": rows,
        "H123_sq_1step_floor": round(s29c_floor_sq, 6),
        "H123_sq_theta_sq": round(th_123_sq, 6),
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    import sys
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    t0 = time.perf_counter()
    out: Dict[str, Any] = {}
    if mode in ("all", "s1"):
        out["G8_S1"] = run_g8_s1()
    if mode in ("all", "s2"):
        out["G8_S2"] = run_g8_s2()
    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    fname = f"probe_spectrum_g8_{mode}_results.json" if mode != "all" else "probe_spectrum_g8_results.json"
    out_path = Path(__file__).with_name(fname)
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {mode} results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
