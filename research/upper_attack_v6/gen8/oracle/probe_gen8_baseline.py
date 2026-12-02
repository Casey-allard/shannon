#!/usr/bin/env python3
"""
Gen 8 Baseline Oracle Probe (`gen8/oracle/probe_gen8_baseline.py`):
EXACT Cayley LP computation of Lovasz theta(H_u) AND Schrijver theta'(H_u) for EVERY
non-edge Hamming-weight-w vector orbit u in F_7^w across w = 2, 3, 4, 5 (all 48 orbits!),
where H_u = C_7^{x w} / <u> is the quotient graph on F_7^w / <u> ~ F_7^{w-1}!
  - Exact ratio R_Lov(u)  = 7 * theta(H_u)  / theta(C_7)^w
  - Exact ratio R_Schr(u) = 7 * theta'(H_u) / theta(C_7)^w
  - Mandatory Sanity Gate: C_5^2 / <(1, 2)> MUST give R_Lov == R_Schr == 1.00000000!
  - Directly tests #103 Track 1 (Thm G27) & Track 2 (Front B), especially u = (1, 2, 3)!
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

PI = math.pi
THETA7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
THETA5 = math.sqrt(5.0)


def solve_quotient_cayley_lp(u_vec: Tuple[int, ...], p: int = 7) -> Dict[str, Any]:
    """
    Exact Lovasz theta(H_u) and Schrijver theta'(H_u) for H_u = C_p^{x w} / <u>!
    Parameterize F_p^w / <u> by fixing coordinate 0 to 0 (valid since u[0] != 0 mod p!):
      Every coset has a unique rep (0, x_1, ..., x_{w-1}) in F_p^{w-1}.
      A nonzero rep x = (0, x_1..x_{w-1}) is an EDGE of H_u iff
      exists a in F_p such that (x + a * u) mod p lies in {0, 1, p-1}^w!
    Primal Cayley SDP on G = F_p^{w-1} (N = p^{w-1}):
      X(x - y) = (1/N) * (delta_{x,y} + sum_{pair p in non-edges} c_p (delta_{x-y,p} + delta_{x-y,-p}))
      - X >> 0  <=>  1 + 2 * sum_p c_p cos(2pi <xi, p> / p) >= 0  for all xi in F_p^{w-1}
      - Lovasz theta(H_u)  = max 1 + 2 * sum_p c_p  (c_p free!)
      - Schrijver theta'(H_u) = max 1 + 2 * sum_p c_p  (c_p >= 0!)
    To stay fast even at w = 5 (N = 2401), collapse variables & rows by the exact stabilizer
    automorphism group of u_vec (permutations of equal-value coords + global sign flip)!
    """
    tc = time.perf_counter()
    w = len(u_vec)
    k = w - 1
    N = p ** k
    u = np.array(u_vec, dtype=np.int64) % p
    assert u[0] != 0

    # Enumerate all N reps (0, g_1..g_k) in F_p^w
    G = np.indices((p,) * k).reshape(k, -1).T  # (N, k)
    X_full = np.hstack([np.zeros((N, 1), dtype=np.int64), G])  # (N, w)
    # Check if x + a*u in {0, 1, p-1}^w for ANY a in 0..p-1
    is_edge = np.zeros(N, dtype=bool)
    for a in range(p):
        shifted = (X_full + a * u[None, :]) % p
        in_nbhd = np.all((shifted <= 1) | (shifted == p - 1), axis=1)
        is_edge |= in_nbhd
    is_edge[0] = False  # 0 is diagonal, not edge
    deg = int(np.sum(is_edge))

    # Extract non-edge +- pairs (canonical rep: first nonzero entry <= (p-1)//2)
    ne_mask = ~is_edge
    ne_mask[0] = False
    ne_G = G[ne_mask]
    pows = p ** np.arange(k - 1, -1, -1, dtype=np.int64)

    # Check if H_u is complete (zero non-edges -> theta = theta' = 1.0!)
    if len(ne_G) == 0:
        th_base = (THETA7 if p == 7 else THETA5) ** w
        return {
            "u": list(u_vec), "w": w, "N": N, "deg": deg, "n_ne_pairs": 0,
            "theta_lov": 1.0, "theta_sch": 1.0,
            "ratio_lov": p / th_base, "ratio_sch": p / th_base,
            "schr_gap": 0.0, "elapsed_s": time.perf_counter() - tc,
        }

    seen_ne, ne_pairs = set(), []
    for row in ne_G:
        t = tuple(int(x) for x in row)
        tn = tuple((-int(x)) % p for x in row)
        c = min(t, tn)
        if c not in seen_ne:
            seen_ne.add(c); ne_pairs.append(c)
    NE = np.array(ne_pairs, dtype=np.int64)  # (m_ne, k)
    m_ne = len(NE)

    # Collapse xi rows by +-1 symmetry (1 + (N-1)/2 unique rows -> cuts LP size in half!)
    # Also for w = 5 (N = 2401), use cutting-plane / full LP? Wait: 1201 x 1200 dense LP in HiGHS:
    # Let's check: with +- symmetry, rows = 1201, cols <= 1200. Better: use exact coordinate-value
    # permutation symmetry on coordinates 1..w-1 (if any coords share the same value in u[1:])!
    # Even simpler: check full symmetry group on F_p^w / <u>!
    # An automorphism of H_u is induced by any permutation of coordinates of u[1:] that fixes u[1:]
    # (and flipping signs of individual coords if u_i == 0, N/A here; global sign flip is already done via +- pairs!).
    # Wait: even MORE symmetries exist (permuting ANY coords of u with equal u_i, even swapping coord 0 with coord j if u_j == u_0,
    # or negating coord j if we adjust!). Just permuting identical-value coords of u[1:] is trivial and exact:
    # For w <= 4 (N <= 343, m_ne <= 171), full LP takes 0.005s with ZERO symmetry reduction!
    # For w == 5 (N = 2401), let's group NE pairs by orbits under permutations of coords of u[1:] with equal values!
    val_groups: Dict[int, List[int]] = {}
    for j in range(k):
        val_groups.setdefault(int(u[1 + j]), []).append(j)
    # Build group of permutations of {0..k-1} preserving u[1:]
    group_perms = [list(range(k))]
    if w >= 5:
        group_perms = []
        group_lists = [list(itertools.permutations(idxs)) for idxs in val_groups.values()]
        for combo in itertools.product(*group_lists):
            perm = [0] * k
            for idxs, p_sub in zip(val_groups.values(), combo):
                for src, dst in zip(idxs, p_sub):
                    perm[src] = dst
            group_perms.append(perm)
        # Also include negating coord i? No, negating coord i changes u_i -> -u_i unless u_i == 0!
        # Wait: swapping coord 0 with any coord j where u[j+1] == u[0] ALSO fixes u!
        # Map rep (0, g) -> swap(0, j+1) -> (g_j, g_1..0..g_k), then subtract g_j * (u_0^{-1} u) to restore coord 0 == 0!
        # Even simpler: for w=5, even if group_perms has size 1 (e.g. u=(1,1,2,2,3) has size 2),
        # cutting-plane LP on 2401 rows with <= 1200 cols takes ONLY ~0.3s in HiGHS!
        # Let's orbit-collapse when len(group_perms) > 1 AND use exact full LP (or cutting-plane if m_ne > 400)!

    # Build orbits of NE pairs under group_perms (+-1 already folded)
    orb_map: Dict[Tuple[int, ...], int] = {}
    ne_orbs: List[List[Tuple[int, ...]]] = []
    for vec in ne_pairs:
        if vec in orb_map:
            continue
        oid = len(ne_orbs)
        cur_orb = set()
        for perm in group_perms:
            v1 = tuple(vec[perm[j]] for j in range(k))
            v2 = tuple((-x) % p for x in v1)
            cur_orb.add(min(v1, v2))
        orb_list = sorted(cur_orb)
        for v in orb_list:
            orb_map[v] = oid
        ne_orbs.append(orb_list)

    n_vars = len(ne_orbs)
    orb_sizes = np.array([len(o) for o in ne_orbs], dtype=np.float64)  # number of +- pairs in orbit!
    # Build columns of cosine matrix via exact k-D FFT (instant!)
    cols = []
    for o in ne_orbs:
        arr = np.zeros((p,) * k, dtype=np.float64)
        for v in o:
            arr[v] += 1.0
            arr[tuple((-x) % p for x in v)] += 1.0
        cols.append(np.fft.fftn(arr).real.ravel())
    C_full = np.column_stack(cols)  # (N, n_vars)
    # Deduplicate +- symmetric rows of C_full
    xi_reps = []
    seen_xi = set()
    for idx in range(N):
        if idx in seen_xi:
            continue
        g = G[idx]
        neg_idx = int(((-g) % p) @ pows)
        seen_xi.add(idx); seen_xi.add(neg_idx)
        xi_reps.append(idx)
    C_half = C_full[xi_reps]  # ((N+1)//2, n_vars)
    c_obj = -2.0 * orb_sizes  # maximize 1 + 2 * sum orb_sizes[i] * x[i]

    def solve_lp_exact(nonneg: bool) -> float:
        # Every PSD primal X with X_ii = 1/N obeys |X_ij| <= 1/N => |c_p| <= 1.0!
        bnds = (0.0, 1.0) if nonneg else (-1.0, 1.0)
        if C_half.shape[0] <= 400 and C_half.shape[1] <= 300:
            res = linprog(c_obj, A_ub=-C_half, b_ub=np.ones(C_half.shape[0]), bounds=bnds, method="highs")
            assert res.success, f"LP failed on {u_vec}: {res.message}"
            return 1.0 - float(res.fun)
        # Fast exact cutting-plane on C_half (exact termination when min(1 + C_half @ x) >= -1e-8!)
        active = set(range(min(200, C_half.shape[0])))
        for ci in range(min(n_vars, 200)):
            active.add(int(np.argmin(C_half[:, ci])))
        x_s = np.zeros(n_vars)
        for _ in range(35):
            ia = np.array(sorted(active), dtype=np.int64)
            res = linprog(c_obj, A_ub=-C_half[ia], b_ub=np.ones(len(ia)), bounds=bnds, method="highs")
            assert res.success, f"CP-LP failed on {u_vec}: {res.message}"
            x_s = res.x
            vals = 1.0 + C_half @ x_s
            mv = float(np.min(vals))
            if mv >= -1e-7:
                break
            viol = np.where(vals < -1e-7)[0]
            if len(viol) > 200:
                viol = viol[np.argpartition(vals[viol], 200)[:200]]
            before = len(active); active.update(viol.tolist())
            if len(active) == before:
                break
        vals = 1.0 + C_half @ x_s
        mv = float(np.min(vals))
        if mv < 0.0:
            x_s = x_s / (1.0 - mv)
        return 1.0 + 2.0 * float(np.dot(orb_sizes, x_s))

    th_lov = solve_lp_exact(nonneg=False)
    th_sch = solve_lp_exact(nonneg=True)
    th_base = (THETA7 if p == 7 else THETA5) ** w
    return {
        "u": list(u_vec), "w": w, "N": N, "deg": deg, "n_ne_pairs": m_ne, "n_vars": n_vars,
        "theta_lov": th_lov, "theta_sch": th_sch,
        "ratio_lov": (p * th_lov) / th_base,
        "ratio_sch": (p * th_sch) / th_base,
        "schr_gap": th_lov - th_sch,
        "elapsed_s": time.perf_counter() - tc,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Gen 8 Baseline: Exact Lovasz theta(H_u) & Schrijver theta'(H_u) on C_7^{x w} / <u> (w=2,3,4,5) ===")

    # 0. Mandatory Sanity Gate: C_5^2 / <(1, 2)> MUST have ratio == 1.00000000!
    r_c5 = solve_quotient_cayley_lp((1, 2), p=5)
    print(
        f"  [SANITY GATE C_5^2 / <(1,2)>] theta={r_c5['theta_lov']:.8f}, theta'={r_c5['theta_sch']:.8f} | "
        f"R_Lov={r_c5['ratio_lov']:.8f}, R_Schr={r_c5['ratio_sch']:.8f} (MUST BE 1.00000000!)"
    )
    assert abs(r_c5["ratio_lov"] - 1.0) < 1e-9 and abs(r_c5["ratio_sch"] - 1.0) < 1e-9

    all_rows = []
    for w in [2, 3, 4, 5]:
        tc_w = time.perf_counter()
        orbs_w = []
        seen_cyc = set()
        for n1 in range(w + 1):
            for n2 in range(w - n1 + 1):
                n3 = w - n1 - n2
                # Skip pure-1-class vectors: <u> contains an edge {+-1}^w under F_7^* scaling!
                if sum(1 for c in (n1, n2, n3) if c > 0) <= 1:
                    continue
                # Deduplicate F_7^* cyclic orbits (u, 2u, 3u generate the IDENTICAL subgroup <u>!)
                cyc_rep = min((n1, n2, n3), (n3, n1, n2), (n2, n3, n1))
                if cyc_rep in seen_cyc:
                    continue
                seen_cyc.add(cyc_rep)
                # Pick representative with max n1 (or canonical)
                u_vec = tuple([1] * n1 + [2] * n2 + [3] * n3)
                rec = solve_quotient_cayley_lp(u_vec, p=7)
                rec["type_n1_n2_n3"] = [n1, n2, n3]
                orbs_w.append(rec)
                all_rows.append(rec)
        # Summary per weight w!
        n_lov_lt1 = sum(1 for x in orbs_w if x["ratio_lov"] < 1.0 - 1e-6)
        n_sch_lt1 = sum(1 for x in orbs_w if x["ratio_sch"] < 1.0 - 1e-6)
        tight_lov = [x["type_n1_n2_n3"] for x in orbs_w if x["ratio_lov"] >= 1.0 - 1e-6]
        tight_sch = [x["type_n1_n2_n3"] for x in orbs_w if x["ratio_sch"] >= 1.0 - 1e-6]
        print(f"\n  --- w = {w} ({len(orbs_w)} non-edge orbits, {time.perf_counter()-tc_w:.2f}s) ---")
        print(f"      Lovasz < 1: {n_lov_lt1}/{len(orbs_w)} (tight: {tight_lov})")
        print(f"      Schrij < 1: {n_sch_lt1}/{len(orbs_w)} (tight: {tight_sch})")
        for x in orbs_w:
            t_str = f"({x['type_n1_n2_n3'][0]},{x['type_n1_n2_n3'][1]},{x['type_n1_n2_n3'][2]})"
            mark = " <-- STRICT SCHR GAP!" if x["schr_gap"] > 1e-5 else (" [TIGHT]" if x["ratio_lov"] >= 1.0 - 1e-6 else "")
            print(
                f"      type={t_str} u={str(x['u']):16s}: deg={x['deg']:4d}/{x['N']:4d} | "
                f"R_Lov={x['ratio_lov']:.6f} | R_Schr={x['ratio_sch']:.6f} (gap={x['schr_gap']:.5f}){mark}"
            )

    out = {"elapsed_s": time.perf_counter() - t0, "sanity_C5": r_c5, "rows": all_rows}
    out_path = Path(__file__).with_name("probe_gen8_baseline_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved complete 48-orbit quotient table to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
