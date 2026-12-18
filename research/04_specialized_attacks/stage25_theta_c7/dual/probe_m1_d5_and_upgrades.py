#!/usr/bin/env python3
"""
Stage 25 Cycle 1 — Mechanism 1 Deep Diagnostics & Pre-Flight Gate at d = 5:
1. Run exact FCLP_3d column-generation pre-flight gate on C_7^5 (P_3^5, V=243, vartheta^5 = 401.9427)!
2. Inspect exact dual structure of FCLP_3d at d=1..4 and test TWO upgrades on C_7^{1..3}:
   - Upgrade A: FCLP_3d + 3-point shift invariance inside P_3^d (all 3-subsets A, A+s in P_3^d)
   - Upgrade B: FCLP_4d on P_4^d = {0,1,2,3}^d (ZERO unobserved Lee distances in Z_7^d!)
   Comparing decay rates across d = 1, 2, 3, 4, 5 tells us IMMEDIATELY whether the gap is
   asymptotic (rate < vartheta) or finite-d decaying (~0.165^d)!
"""

import itertools
import json
import math
import time
from collections import defaultdict
from typing import Dict, List, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog

from probe_m1_fclp_d4_gate import (
    build_p3_structure,
    build_zn_fourier_orbit_matrix,
    check_fclp_feasibility_colgen,
    iset_signature,
    lee_orbit_key,
    seed_initial_isets,
)


def build_p4_exact_fclp(n: int, d: int) -> Dict:
    """
    Exact FCLP_4d on P_4^d = {0, 1, 2, 3}^d for d = 1, 2 (V = 4, 16; |I(P_4^2)| is small!).
    Notice: in P_4^d, differences u - v span {-3, -2, -1, 0, 1, 2, 3}^d = ALL of Z_7^d!
    Zero unobserved pair correlations!
    """
    t0 = time.time()
    verts = list(itertools.product((0, 1, 2, 3), repeat=d))
    V = len(verts)
    adj = [0] * V
    for i in range(V):
        vi = verts[i]
        m = 0
        for j in range(V):
            if i != j and all(abs(vi[t] - verts[j][t]) <= 1 for t in range(d)):
                m |= (1 << j)
        adj[i] = m

    # Enumerate ALL independent sets of P_4^d (d=1: 8; d=2: 247!)
    isets = []

    def dfs(idx, cur, forb):
        isets.append(cur)
        for v in range(idx, V):
            if not (forb & (1 << v)):
                dfs(v + 1, cur | (1 << v), forb | adj[v] | (1 << v))

    dfs(0, 0, 0)

    # Symmetry group of P_4^d: coordinate permutations + per-coord reflection x -> 3 - x (B_d!)
    def v_key(u):
        return tuple(sorted(min(c, 3 - c) for c in u))

    def p_key(u, v):
        def norm_ord(p):
            return tuple(sorted(min((a, b), (3 - a, 3 - b)) for a, b in p))
        return min(norm_ord(list(zip(u, v))), norm_ord(list(zip(v, u))))

    v_orb_map, v_orbs, v_to_orb = {}, [], []
    for u in verts:
        k = v_key(u)
        if k not in v_orb_map:
            v_orb_map[k] = len(v_orbs)
            v_orbs.append(k)
        v_to_orb.append(v_orb_map[k])
    v_orb_sizes = [0] * len(v_orbs)
    for o in v_to_orb:
        v_orb_sizes[o] += 1

    p_orb_map, p_orbs, p_orb_delta, p_orb_sizes = {}, [], [], []
    pair_po = {}
    for i in range(V):
        for j in range(i + 1, V):
            if adj[i] & (1 << j):
                continue
            pk = p_key(verts[i], verts[j])
            if pk not in p_orb_map:
                p_orb_map[pk] = len(p_orbs)
                p_orbs.append(pk)
                p_orb_delta.append(tuple(sorted(abs(verts[i][t] - verts[j][t]) for t in range(d))))
                p_orb_sizes.append(0)
            po = p_orb_map[pk]
            p_orb_sizes[po] += 1
            pair_po[(i, j)] = po

    n_vo, n_po = len(v_orbs), len(p_orbs)
    sig_set = {}
    for mask in isets:
        vc = [0] * n_vo
        pc = [0] * n_po
        elems = []
        m = mask
        while m:
            lsb = m & -m
            idx = lsb.bit_length() - 1
            elems.append(idx)
            vc[v_to_orb[idx]] += 1
            m ^= lsb
        for a in range(len(elems)):
            for b in range(a + 1, len(elems)):
                pc[pair_po[(elems[a], elems[b])]] += 1
        sig = (tuple(vc), tuple(pc))
        sig_set[sig] = mask
    sigs = list(sig_set.keys())
    n_sig = len(sigs)

    orbits, orb_sizes, M_cos, orb_to_idx = build_zn_fourier_orbit_matrix(n, d)
    n_orb = len(orbits)
    edge_orbs = [di for di, o in enumerate(orbits) if max(o) == 1]
    p_to_zorb = [orb_to_idx[lee_orbit_key(delta, n)] for delta in p_orb_delta]

    n_vars = n_sig + n_orb
    row_base = 1 + n_vo
    row_z0 = row_base + n_po
    row_eb = row_z0 + 1
    row_k0 = row_eb + len(edge_orbs)
    n_eq = row_k0 + 1

    A_eq = np.zeros((n_eq, n_vars), dtype=np.float64)
    A_eq[0, :n_sig] = 1.0
    vc_mat = np.array([s[0] for s in sigs], dtype=np.float64).T
    pc_mat = np.array([s[1] for s in sigs], dtype=np.float64).T
    for o in range(n_vo):
        A_eq[1 + o, :n_sig] = vc_mat[o] / v_orb_sizes[o]
    for p in range(n_po):
        A_eq[row_base + p, :n_sig] = pc_mat[p] / p_orb_sizes[p]
        A_eq[row_base + p, n_sig + p_to_zorb[p]] = -1.0
    A_eq[row_z0, n_sig + 0] = 1.0
    for idx_e, eo in enumerate(edge_orbs):
        A_eq[row_eb + idx_e, n_sig + eo] = 1.0
    A_eq[row_k0, n_sig:] = np.array(orb_sizes, dtype=np.float64)

    A_ub = np.zeros((n_orb - 1, n_vars), dtype=np.float64)
    A_ub[:, n_sig:] = -M_cos[1:, :]
    b_ub = np.zeros(n_orb - 1, dtype=np.float64)
    c_zero = np.zeros(n_vars, dtype=np.float64)
    bounds = [(0.0, None)] * n_vars

    nd = float(n ** d)
    th1 = (n * math.cos(math.pi / n)) / (1.0 + math.cos(math.pi / n))
    thd = th1 ** d

    def check_M(M_val):
        rho = M_val / nd
        b_eq = np.zeros(n_eq, dtype=np.float64)
        b_eq[0] = 1.0
        b_eq[1:1 + n_vo] = rho
        b_eq[row_z0] = rho
        b_eq[row_k0] = nd * rho * rho
        return linprog(c_zero, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs").success

    lo, hi = 1.0, thd * 1.02
    for _ in range(42):
        mid = 0.5 * (lo + hi)
        if check_M(mid):
            lo = mid
        else:
            hi = mid

    out = {
        "n": n, "d": d, "patch": f"P_4^{d}", "V": V, "n_isets": len(isets), "n_sigs": n_sig,
        "vartheta_d": thd, "fclp_4d_M": lo, "rate": lo ** (1.0 / d),
        "ratio": lo / thd, "gap_pct": 100.0 * (1.0 - lo / thd), "elapsed_sec": time.time() - t0,
    }
    print(
        f"[P_4^{d}] C_{n}^{d}: |I|={len(isets):,} (sigs={n_sig}) | M={lo:.6f} vs th^d={thd:.6f} "
        f"(rate={out['rate']:.6f}, gap={out['gap_pct']:.4f}%) [{out['elapsed_sec']:.2f}s]",
        flush=True,
    )
    return out


def test_p3_full_shift_invariance(n: int, d: int) -> Dict:
    """
    Test Upgrade A on P_3^d (d = 2, 3): enforce EXACT shift-invariance of ALL 3-point subsets
    A subset {-1,0,1}^d with A + s subset {-1,0,1}^d (in addition to 1-pt, 2-pt, and global Fourier PSD)!
    """
    t0 = time.time()
    verts = list(itertools.product((-1, 0, 1), repeat=d))
    V = len(verts)
    v_to_idx = {v: i for i, v in enumerate(verts)}
    adj = [0] * V
    for i in range(V):
        m = 0
        for j in range(V):
            if i != j and all(abs(verts[i][t] - verts[j][t]) <= 1 for t in range(d)):
                m |= (1 << j)
        adj[i] = m

    isets = []
    def dfs(idx, cur, forb):
        isets.append(cur)
        for v in range(idx, V):
            if not (forb & (1 << v)):
                dfs(v + 1, cur | (1 << v), forb | adj[v] | (1 << v))
    dfs(0, 0, 0)

    # Canonical B_d-orbit of an independent k-subset A (k=1,2,3) up to shift!
    # Two subsets A, B are shift-equivalent if B = A + s for some s in Z^d!
    # Even simpler: normalize A by translating so min coordinate in each axis is 0 -> shape_key(A) in {0,1,2}^d!
    # Then canonicalize shape_key(A) under B_d (permutations + reflection x_t -> span_t - x_t)!
    def shift_canon_subset(idxs: Tuple[int, ...]) -> Tuple:
        pts = [verts[i] for i in idxs]
        mins = [min(p[t] for p in pts) for t in range(d)]
        shifted = [tuple(p[t] - mins[t] for t in range(d)) for p in pts]
        spans = [max(p[t] for p in shifted) for t in range(d)]
        # Canonicalize under all coordinate permutations (d! <= 6) and reflections (2^d <= 8)
        best = None
        for perm in itertools.permutations(range(d)):
            for flips in itertools.product((0, 1), repeat=d):
                cand = tuple(sorted(
                    tuple((spans[perm[t]] - p[perm[t]]) if flips[t] else p[perm[t]] for t in range(d))
                    for p in shifted
                ))
                if best is None or cand < best:
                    best = cand
        return best

    # Also need the B_d-orbit of A INSIDE P_3^d (without shifting!) so we can equate all positions of the same shape!
    def pos_canon_subset(idxs: Tuple[int, ...]) -> Tuple:
        pts = [verts[i] for i in idxs]
        best = None
        for perm in itertools.permutations(range(d)):
            for flips in itertools.product((1, -1), repeat=d):
                cand = tuple(sorted(
                    tuple(flips[t] * p[perm[t]] for t in range(d))
                    for p in pts
                ))
                if best is None or cand < best:
                    best = cand
        return best

    # Enumerate all independent triples (i < j < k) in P_3^d and group by (pos_orb, shift_shape)
    # Only shapes that appear in >= 2 distinct pos_orbs yield new shift-invariance equations!
    pos_to_shape = {}
    pos_orbs_3 = {}
    pos_sizes_3 = []
    triple_to_pos = {}
    for i in range(V):
        for j in range(i + 1, V):
            if adj[i] & (1 << j):
                continue
            for k in range(j + 1, V):
                if (adj[i] & (1 << k)) or (adj[j] & (1 << k)):
                    continue
                pk = pos_canon_subset((i, j, k))
                if pk not in pos_orbs_3:
                    pid = len(pos_sizes_3)
                    pos_orbs_3[pk] = pid
                    pos_sizes_3.append(0)
                    pos_to_shape[pid] = shift_canon_subset((i, j, k))
                pid = pos_orbs_3[pk]
                pos_sizes_3[pid] += 1
                triple_to_pos[(i, j, k)] = pid

    shape_groups = defaultdict(list)
    for pid, sh in pos_to_shape.items():
        shape_groups[sh].append(pid)
    active_3_groups = [pids for pids in shape_groups.values() if len(pids) >= 2]
    active_pids = sorted(set(pid for grp in active_3_groups for pid in grp))
    pid_to_col = {pid: idx for idx, pid in enumerate(active_pids)}
    n_p3_eqs = sum(len(grp) - 1 for grp in active_3_groups)

    # Also get standard 1-pt & 2-pt structures
    struct = build_p3_structure(d)
    v_to_orb = struct["v_to_orb"]
    v_orb_sizes = struct["v_orb_sizes"]
    p_orb_sizes = struct["p_orb_sizes"]
    p_orb_delta = struct["p_orb_delta"]
    n_vo, n_po = len(v_orb_sizes), len(p_orb_sizes)
    pair_po = {(i, j): po for i, j, po in struct["non_edges"]}

    # Compress isets by (vc, pc, tc_active)
    sig_set = {}
    n_ap = len(active_pids)
    for mask in isets:
        vc = [0] * n_vo
        pc = [0] * n_po
        tc = [0] * n_ap
        elems = []
        m = mask
        while m:
            lsb = m & -m
            idx = lsb.bit_length() - 1
            elems.append(idx)
            vc[v_to_orb[idx]] += 1
            m ^= lsb
        L = len(elems)
        for a in range(L):
            for b in range(a + 1, L):
                pc[pair_po[(elems[a], elems[b])]] += 1
                for c in range(b + 1, L):
                    pid = triple_to_pos[(elems[a], elems[b], elems[c])]
                    col = pid_to_col.get(pid)
                    if col is not None:
                        tc[col] += 1
        sig_set[(tuple(vc), tuple(pc), tuple(tc))] = mask

    sigs = list(sig_set.keys())
    n_sig = len(sigs)
    orbits, orb_sizes, M_cos, orb_to_idx = build_zn_fourier_orbit_matrix(n, d)
    n_orb = len(orbits)
    edge_orbs = [di for di, o in enumerate(orbits) if max(o) == 1]
    p_to_zorb = [orb_to_idx[lee_orbit_key(delta, n)] for delta in p_orb_delta]

    n_vars = n_sig + n_orb
    row_base = 1 + n_vo
    row_3pt = row_base + n_po
    row_z0 = row_3pt + n_p3_eqs
    row_eb = row_z0 + 1
    row_k0 = row_eb + len(edge_orbs)
    n_eq = row_k0 + 1

    A_eq = np.zeros((n_eq, n_vars), dtype=np.float64)
    A_eq[0, :n_sig] = 1.0
    vc_mat = np.array([s[0] for s in sigs], dtype=np.float64).T
    pc_mat = np.array([s[1] for s in sigs], dtype=np.float64).T
    tc_mat = np.array([s[2] for s in sigs], dtype=np.float64).T
    for o in range(n_vo):
        A_eq[1 + o, :n_sig] = vc_mat[o] / v_orb_sizes[o]
    for p in range(n_po):
        A_eq[row_base + p, :n_sig] = pc_mat[p] / p_orb_sizes[p]
        A_eq[row_base + p, n_sig + p_to_zorb[p]] = -1.0
    r = row_3pt
    for grp in active_3_groups:
        p0 = grp[0]
        c0 = pid_to_col[p0]
        for p1 in grp[1:]:
            c1 = pid_to_col[p1]
            A_eq[r, :n_sig] = tc_mat[c0] / pos_sizes_3[p0] - tc_mat[c1] / pos_sizes_3[p1]
            r += 1
    A_eq[row_z0, n_sig + 0] = 1.0
    for idx_e, eo in enumerate(edge_orbs):
        A_eq[row_eb + idx_e, n_sig + eo] = 1.0
    A_eq[row_k0, n_sig:] = np.array(orb_sizes, dtype=np.float64)

    A_ub = np.zeros((n_orb - 1, n_vars), dtype=np.float64)
    A_ub[:, n_sig:] = -M_cos[1:, :]
    b_ub = np.zeros(n_orb - 1, dtype=np.float64)
    c_zero = np.zeros(n_vars, dtype=np.float64)
    bounds = [(0.0, None)] * n_vars

    nd = float(n ** d)
    th1 = (n * math.cos(math.pi / n)) / (1.0 + math.cos(math.pi / n))
    thd = th1 ** d

    def check_M(M_val):
        rho = M_val / nd
        b_eq = np.zeros(n_eq, dtype=np.float64)
        b_eq[0] = 1.0
        b_eq[1:1 + n_vo] = rho
        b_eq[row_z0] = rho
        b_eq[row_k0] = nd * rho * rho
        return linprog(c_zero, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs").success

    lo, hi = 1.0, thd * 1.02
    for _ in range(42):
        mid = 0.5 * (lo + hi)
        if check_M(mid):
            lo = mid
        else:
            hi = mid

    out = {
        "n": n, "d": d, "upgrade": "P_3^d + 3pt_shift_invariance", "n_3pt_eqs": n_p3_eqs,
        "n_sigs": n_sig, "vartheta_d": thd, "M_ub": lo, "rate": lo ** (1.0 / d),
        "gap_pct": 100.0 * (1.0 - lo / thd), "elapsed_sec": time.time() - t0,
    }
    print(
        f"[P_3^{d} + 3pt-shift] C_{n}^{d}: 3pt_eqs={n_p3_eqs}, sigs={n_sig} | M={lo:.6f} vs th^d={thd:.6f} "
        f"(rate={out['rate']:.6f}, gap={out['gap_pct']:.4f}%) [{out['elapsed_sec']:.2f}s]",
        flush=True,
    )
    return out


def main():
    th7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
    print("=== PART 1: Upgrade Comparison on C_7^{1..3} (P_4^d zero-unobserved & P_3^d + 3pt-shift) ===", flush=True)
    res_all = {"vartheta_C7": th7, "p4_exact": [], "p3_3pt_shift": []}

    for d in (1, 2):
        res_all["p4_exact"].append(build_p4_exact_fclp(7, d))
    res_all["p4_C5_check"] = [build_p4_exact_fclp(5, 1), build_p4_exact_fclp(5, 2)]

    for d in (2, 3):
        res_all["p3_3pt_shift"].append(test_p3_full_shift_invariance(7, d))

    print(f"\n=== PART 2: MANDATORY PRE-FLIGHT GATE AT d = 5 (FCLP_3d on C_7^5, vartheta^5 = {th7**5:.6f}) ===", flush=True)
    s5 = build_p3_structure(5)
    print(f"P_3^5: V={s5['V']}, v_orbs={len(s5['v_orb_sizes'])}, p_orbs={len(s5['p_orb_sizes'])}, edges={len(s5['edges'])}, non_edges={len(s5['non_edges'])}", flush=True)
    seeds5 = seed_initial_isets(s5)
    print(f"Seeded {len(seeds5)} initial signatures for P_3^5; running heuristic + CP-SAT column generation...", flush=True)
    r5 = check_fclp_feasibility_colgen(7, 5, s5, th7 ** 5, seeds5, max_iters=180, verbose=True)
    res_all["d5_at_vartheta5"] = {k: v for k, v in r5.items() if k not in ("sigs", "dual")}
    print(
        f">>> GATE RESULT C_7^5 at vartheta^5={th7**5:.6f}: feasible={r5['feasible']}, "
        f"certified={r5.get('certified')}, obj={r5.get('phase1_obj')}, gap={r5.get('certified_gap')}",
        flush=True,
    )

    out_path = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/fclp_3d_d5_and_upgrades_out.json"
    with open(out_path, "w") as f:
        json.dump(res_all, f, indent=2)
    print(f"\nSaved results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
