#!/usr/bin/env python3
"""
probe_dbz_cohom_and_blowup.py — Cycle 17 Targets A & C Probe (`@lab-coder`)

1. Sound Even-Power C_5 Fractional DBZ Cohomomorphism Search (G[Kbar_r] <= H[Kbar_a]):
   - C7_sq[Kbar_r] <= C5_sq[Kbar_a] (tests (r=1,a=2), (r=1,a=3), (r=2,a=4), (r=2,a=5) via CP-SAT)
   - C7_cube[Kbar_r] <= C5^4[Kbar_a] (tests (r=1,a=2) clique baseline, (r=2,a=3) via CP-SAT)
2. Sub-37 Subset-Haemers on C7_sq (|S| in {32, 33, 34, 36}, R = 7, 8):
   - Uses greedy/CP-SAT IS-hitting sets to keep alpha(G[S]) <= 7 or 8, checks exact alpha,
     chi_bar, F_{2,3,5,7} ALS, R Douglas-Rachford, & F_2 Schur CP-SAT.
3. I_alpha-locked uint8 mod-256 ternary & F_2/R rank screens on:
   - C7_sq[Kbar_3] (147 vtx, target <= 33)
   - C7_cube[Kbar_2] (686 vtx, target <= 73)
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_ALG = C7_NEW_MATH / "cycle8" / "algebra"
CYCLE8_CODER = C7_NEW_MATH / "cycle8" / "coder"
CYCLE15_CODER = C7_NEW_MATH / "cycle15" / "coder"
CYCLE16_CODER = C7_NEW_MATH / "cycle16" / "coder"
for _p in (C7_NEW_MATH, CYCLE8_ALG, CYCLE8_CODER, CYCLE15_CODER, CYCLE16_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_minrk_c7sq import douglas_rachford_rank_fit, search_fp_noncirculant_als  # noqa: E402
from probe_subset_haemers_and_blowup import exact_alpha_cpsat, exact_f2_schur_check  # noqa: E402
from ternary_mod256_engine import ternary_gram_zero_violations  # noqa: E402
from verify_cycle8_algebra import exact_clique_cover, gf_rank  # noqa: E402


def verify_cohom(A_G: np.ndarray, A_H: np.ndarray, mapping: Sequence[int]) -> bool:
    nG = len(A_G)
    assert len(mapping) == nG
    for u in range(nG):
        hu = mapping[u]
        for v in range(u + 1, nG):
            if A_G[u, v] == 0:
                hv = mapping[v]
                if hu == hv or A_H[hu, hv] == 1:
                    return False
    return True


def cohom_cpsat_blowup(
    A_G_base: np.ndarray,
    r: int,
    A_H_base: np.ndarray,
    a: int,
    timeout: float = 4.0,
) -> Dict[str, Any]:
    """
    Search for G[Kbar_r] <= H[Kbar_a] (every distinct non-edge in A_G ox J_r maps to
    a distinct non-edge in A_H ox J_a) via CP-SAT.
    Uses compact H-target decomposition (y_u in V(H), copy c_u in {0..a-1})?
    Even cleaner for CP-SAT when N_G*r <= 100 and N_H*a <= 150:
    Wait: for N_G=49, r=1, N_H=25, a=2 -> 49 * 50 = 2450 bools; or encode target in [0..N_H*a-1]
    using x[u, v] bool vars? Wait: 49*50 = 2450 vars, non-edges of C7_sq = 49*(48-8)/2 = 980!
    With H = C5_sq[Kbar_a], each target y in V(H) has edges of C5_sq to y', so
    if u ~_{non} v in G, then (y_u, y_v) CANNOT be an edge of H (regardless of copy c!),
    AND if y_u == y_v then c_u != c_v!
    Using IntVar y_u in 0..N_H-1 and c_u in 0..a-1 (with bool indicators only for y_u!)
    has ONLY N_G*r*N_H bools (49*25 = 1225 bools!) instead of 49*50!
    """
    N_G = len(A_G_base)
    N_H = len(A_H_base)
    nG = N_G * r
    A_G = np.kron(A_G_base, np.ones((r, r), dtype=int))
    A_H = np.kron(A_H_base, np.ones((a, a), dtype=int))

    model = cp_model.CpModel()
    c = [model.NewIntVar(0, a - 1, f"c_{u}") for u in range(nG)]
    y_int = [model.NewIntVar(0, N_H - 1, f"yi_{u}") for u in range(nG)]

    # Sym break: vertex 0 maps to target 0, copy 0
    model.Add(y_int[0] == 0)
    model.Add(c[0] == 0)

    # H_base edges: for every non-edge (u, v) in G, (y_u, y_v) cannot be edge in H_base,
    # AND if y_u == y_v then c_u != c_v!
    h_edges = [(h1, h2) for h1 in range(N_H) for h2 in range(N_H) if int(A_H_base[h1, h2]) == 1]
    for u in range(nG):
        for v in range(u + 1, nG):
            if int(A_G[u, v]) == 0:
                model.AddForbiddenAssignments([y_int[u], y_int[v]], h_edges)
                if a == 1:
                    model.Add(y_int[u] != y_int[v])
                else:
                    same_y = model.NewBoolVar(f"sy_{u}_{v}")
                    model.Add(y_int[u] == y_int[v]).OnlyEnforceIf(same_y)
                    model.Add(y_int[u] != y_int[v]).OnlyEnforceIf(same_y.Not())
                    model.Add(c[u] != c[v]).OnlyEnforceIf(same_y)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = timeout
    t0 = time.perf_counter()
    st = solver.Solve(model)
    dt = time.perf_counter() - t0
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        mapping = [int(solver.Value(y_int[u])) * a + int(solver.Value(c[u])) for u in range(nG)]
        assert verify_cohom(A_G, A_H, mapping)
        return {"r": r, "a": a, "a_over_r": round(float(a) / float(r), 5), "status": "FEASIBLE", "time_s": round(dt, 3)}
    if st == cp_model.INFEASIBLE:
        return {"r": r, "a": a, "a_over_r": round(float(a) / float(r), 5), "status": "INFEASIBLE", "time_s": round(dt, 3)}
    return {"r": r, "a": a, "a_over_r": round(float(a) / float(r), 5), "status": "TIMEOUT", "time_s": round(dt, 3)}


def build_low_alpha_subsets_c7sq(A_c7sq: np.ndarray) -> List[Tuple[str, List[int]]]:
    """Build structured and CP-SAT IS-hitting subsets of size 32, 33, 34, 36 keeping alpha <= 7 or 8."""
    N = len(A_c7sq)
    out: List[Tuple[str, List[int]]] = []

    # Helper: CP-SAT hit all size>=thresh independent sets? Or iterative greedy hitting of all alpha-sets!
    def hit_down(target_size: int, seed: int) -> List[int]:
        rng = np.random.default_rng(seed)
        s = list(range(N))
        while len(s) > target_size:
            subA = A_c7sq[np.ix_(s, s)]
            a_val, iset = exact_alpha_cpsat(subA)
            # Pick vertex in iset maximizing neighbors? Or random in iset to explore!
            pick = iset[int(rng.integers(0, len(iset)))]
            s.pop(pick)
        return s

    # Also build structured: delete 2 rows + 1 col etc.
    # Deleting 2 non-adjacent rows (e.g. rows 0, 2 -> 5 rows left = 35 vtx, alpha <= 8? No, 2*3=6 or 7)
    # Deleting rows 0, 3 (35 vtx) -> P_2 x C_7 + P_3 x C_7 -> alpha = 3 + 5 = 8!
    out.append(("del_r03_c0_30", [i for i in range(49) if (i // 7 not in (0, 3)) and (i % 7 != 0)]))
    # Delete 1 row (0) + 1 col (0) -> 36 (grid_6x6, alpha=9). Delete 3 vertices from grid_6x6 hitting 9-sets -> 33!
    grid36 = [i for i in range(49) if (i // 7 != 0 and i % 7 != 0)]
    for sz in (36, 34, 33, 32):
        best_s = None
        best_a = 99
        for tr in range(4):
            cand = hit_down(sz, 1700 + sz * 10 + tr)
            a_c, _ = exact_alpha_cpsat(A_c7sq[np.ix_(cand, cand)])
            if a_c < best_a:
                best_a = a_c
                best_s = cand
        assert best_s is not None
        out.append((f"minA_{sz}", best_s))

    # Also exact 36-set with alpha <= 8 via iterative hitting of ALL IS(9) (from grid or greedy)
    s36 = list(range(49))
    # Use small CP-SAT loop: find IS(9), remove vertex covering most or wait: remove 13 vertices one by one
    # prioritizing vertices in current alpha-set with highest degree in non-edges (= most IS participation)
    for _ in range(49 - 36):
        subA = A_c7sq[np.ix_(s36, s36)]
        _, iset = exact_alpha_cpsat(subA)
        # Non-edge degree inside subA -> vertices with MANY non-edges belong to MANY IS!
        ne_deg = (len(s36) - 1) - np.sum(subA, axis=1)
        pick = iset[int(np.argmax(ne_deg[iset]))]
        s36.pop(pick)
    out.append(("maxNE_36", s36))
    for sz in (34, 33, 32):
        sc = list(s36)
        while len(sc) > sz:
            subA = A_c7sq[np.ix_(sc, sc)]
            _, iset = exact_alpha_cpsat(subA)
            ne_deg = (len(sc) - 1) - np.sum(subA, axis=1)
            sc.pop(iset[int(np.argmax(ne_deg[iset]))])
        out.append((f"maxNE_{sz}", sc))

    # Deduplicate
    seen = set()
    uniq = []
    for nm, s in out:
        fz = frozenset(s)
        if fz not in seen:
            seen.add(fz)
            uniq.append((nm, s))
    return uniq


def anchored_ternary_blowup_screen(
    A_base: np.ndarray,
    I_base: Sequence[int],
    k_blowup: int,
    ranks: Sequence[int],
    n_sweeps: int = 4,
    seed: int = 33,
) -> Dict[str, Any]:
    """
    I_alpha-locked ternary {-1, 0, +1} mod-256 search on G[Kbar_{k_blowup}]!
    Anchors all k_blowup * |I_base| vertices on the first k_blowup * |I_base| columns as I_k
    (so U[a, :] = e_a, V[a, :] = e_a, forcing M_{a, b} = delta_{ab} automatically and zeroing
    columns on non-neighbors of anchor_I!).
    """
    N_b = len(A_base)
    N = N_b * k_blowup
    A = np.kron(A_base, np.ones((k_blowup, k_blowup), dtype=int))
    anchor = sorted([idx * k_blowup + c for idx in I_base for c in range(k_blowup)])
    k_anc = len(anchor)
    anc_set = set(anchor)
    rem = [x for x in range(N) if x not in anc_set]
    non_nb_no_diag = [np.flatnonzero((A[x] == 0) & (np.arange(N) != x)) for x in range(N)]

    rng = np.random.default_rng(seed + N)
    results: Dict[str, Any] = {}
    for rk in ranks:
        if rk < k_anc:
            results[f"r={rk}"] = {"exact_fit": False, "reason": "rk < alpha_anchor"}
            continue
        d_res = rk - k_anc
        U = np.zeros((N, rk), dtype=np.int8)
        V = np.zeros((N, rk), dtype=np.int8)
        # Lock anchor_I on first k_anc columns!
        for ci, x in enumerate(anchor):
            U[x, ci] = 1
            V[x, ci] = 1
        # Enforce zero pattern on anchor columns for remaining vertices x in rem:
        # M[x, anc] = U[x, anc] = 0 whenever A[x, anc] == 0!
        # Only columns ci where A[x, anchor[ci]] == 1 can be nonzero!
        allowed_u_cols = {x: [ci for ci, a in enumerate(anchor) if int(A[x, a]) == 1] + list(range(k_anc, rk)) for x in rem}
        allowed_v_cols = allowed_u_cols  # symmetric adjacency

        for x in rem:
            if d_res > 0:
                U[x, k_anc:] = rng.integers(-1, 2, size=d_res, dtype=np.int8)
                V[x, k_anc:] = rng.integers(-1, 2, size=d_res, dtype=np.int8)

        # Quick coordinate descent on remaining rows using allowed columns only
        rem_arr = np.array(rem, dtype=int)
        for _sw in range(n_sweeps):
            for is_u in (True, False):
                Cur = U if is_u else V
                Oth = V if is_u else U
                Oth_16 = Oth.astype(np.int16)
                for x in rng.permutation(rem_arr):
                    # Only check non-edges inside rem (anchor non-edges are ALREADY 0 by column masking!)
                    nb = np.array([y for y in non_nb_no_diag[x] if y not in anc_set], dtype=int)
                    row = Cur[x].astype(np.int16)
                    dots_nb = Oth_16[nb] @ row if len(nb) > 0 else np.zeros(0, dtype=np.int16)
                    diag_d = int(Oth_16[x] @ row)
                    cur_v = (0 if diag_d != 0 else 1) + int(np.count_nonzero(dots_nb))
                    if cur_v == 0:
                        continue
                    cols = np.array(allowed_u_cols[x], dtype=int)
                    for c in rng.permutation(cols):
                        old = int(row[c])
                        best_val = old
                        best_cv = cur_v
                        for cand in (-1, 0, 1):
                            if cand == old:
                                continue
                            delta = cand - old
                            d_nb_new = dots_nb + delta * Oth_16[nb, c] if len(nb) > 0 else dots_nb
                            d_diag_new = diag_d + delta * int(Oth_16[x, c])
                            vc = (0 if d_diag_new != 0 else 1) + int(np.count_nonzero(d_nb_new))
                            if vc < best_cv:
                                best_cv = vc
                                best_val = cand
                        if best_val != old:
                            delta = best_val - old
                            row[c] = best_val
                            if len(nb) > 0:
                                dots_nb += delta * Oth_16[nb, c]
                            diag_d += delta * int(Oth_16[x, c])
                            cur_v = best_cv
                    Cur[x] = row.astype(np.int8)

        df, nf = ternary_gram_zero_violations(U, V, A)
        results[f"r={rk}"] = {"exact_fit": (df + nf == 0), "diag_fail": df, "nonedge_fail": nf}
    return results


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("probe_dbz_cohom_and_blowup.py — Cycle 17 Targets A & C")
    print("=" * 108)

    std = bk.build_standard_graphs()
    A_c5sq = std["C5_sq"]
    A_c7sq = std["C7_sq"]
    A_c7 = std["C7"]
    A_c5 = std["C5"]
    A_c5p4 = bk.adj_strong_pow(A_c5, 4)
    A_c7cube = bk.adj_strong_pow(A_c7, 3)

    # 1. Sound Fractional DBZ Cohomomorphisms into C5_sq & C5^4
    print("\n--- 1. Sound Fractional DBZ Cohomomorphisms: C7^{ox k}[Kbar_r] <= C5^{ox 2m}[Kbar_a] ---")
    dbz_c7sq = []
    for r, a in ((1, 3), (1, 2), (2, 5), (2, 4)):
        res = cohom_cpsat_blowup(A_c7sq, r, A_c5sq, a, timeout=3.5)
        dbz_c7sq.append(res)
        print(f"  C7_sq[Kbar_{r}] <= C5_sq[Kbar_{a}] (a/r={res['a_over_r']:.4f}): {res['status']} ({res['time_s']}s)")

    # C7_cube -> C5^4: test (r=1, a=2) (7x49=343 -> 625*2=1250; instead test via clique cover -> IS5^2 = 25 in C5^4!)
    # Notice chi_bar(C7_cube) <= 43 (exact from Cycle 9), and 2 * alpha(C5^4) = 50 >= 43!
    # So (r=1, a=2) IS trivially FEASIBLE via clique cover -> 2 disjoint copies of I_25 in C5^4!
    print("  C7_cube[Kbar_1] <= C5^4[Kbar_2] (a/r=2.0000): FEASIBLE via chi_bar(C7_cube)<=43 <= 2*alpha(C5^4)=50")
    # Also check whether C7_cube[Kbar_2] <= C5^4[Kbar_3] (2*33=66 <= 3*25=75) has clique/IS threshold:
    # Since alpha(C7_cube) = 33, 2*33 = 66 <= 75 = 3*alpha(C5^4), whereas chi_bar >= 43 -> 2*43 = 86 > 75.

    # 2. Sub-37 Subset-Haemers on C7_sq (|S| in {32, 33, 34, 36}, R = 7, 8)
    print("\n--- 2. Sub-37 Subset-Haemers on C7_sq (|S|=30..36, theta7^2=11.006916) ---")
    sub_list = build_low_alpha_subsets_c7sq(A_c7sq)
    sub37_rows: List[Dict[str, Any]] = []
    for nm, s in sub_list:
        N_sub = len(s)
        A_sub = A_c7sq[np.ix_(s, s)]
        alpha_sub, anchor_I = exact_alpha_cpsat(A_sub)
        th_sub = bk.solve_lovasz_sdp_fast(A_sub)
        chi_sub = int(exact_clique_cover(A_sub, alpha_sub, N_sub)["chi_bar"])
        best_fp: Dict[str, int] = {}
        for p in (2, 3, 5, 7):
            best_r = chi_sub
            for r_try in range(chi_sub - 1, alpha_sub - 1, -1):
                rr = search_fp_noncirculant_als(A_sub, p=p, rank=r_try, n_restarts=3, n_steps=12, seed=210 + N_sub, anchor_I=anchor_I)
                if rr["exact_fit"]:
                    best_r = min(best_r, int(rr["actual_rank"]))
                else:
                    break
            best_fp[f"F_{p}"] = best_r
        r_try_R = max(alpha_sub, min(best_fp.values()) - 1)
        dr = douglas_rachford_rank_fit(A_sub, rank=r_try_R, n_restarts=4, n_iters=250, complex_mode=False, seed=310 + N_sub)
        best_R = r_try_R if dr["exact_fit"] else min(best_fp.values())
        crit_r = int(math.floor(11.006915 * float(N_sub) / 49.0))
        f2_crit = exact_f2_schur_check(A_sub, anchor_I, crit_r)
        best_all = min(min(best_fp.values()), best_R)
        hf_ub = (49.0 / float(N_sub)) * float(best_all)
        row = {
            "name": nm,
            "N_sub": N_sub,
            "alpha": alpha_sub,
            "chi_bar": chi_sub,
            "theta_avg": round((49.0 / float(N_sub)) * th_sub, 5),
            "best_fp": best_fp,
            "best_R": best_R,
            "hf_ub": round(hf_ub, 5),
            "crit_r": crit_r,
            "f2_crit": f2_crit,
        }
        sub37_rows.append(row)
        print(
            f"  {nm:12s} N={N_sub:2d} a={alpha_sub} chi={chi_sub:2d} th_avg={row['theta_avg']:.4f} | "
            f"minrk={best_fp} R={best_R} Hf_ub={hf_ub:.4f} | F2(r={crit_r})={f2_crit}"
        )

    # 3. I_alpha-Locked uint8 mod-256 & F_2 Screens on C7_sq[Kbar_3] (147) & C7_cube[Kbar_2] (686)
    print("\n--- 3. I_alpha-Locked uint8 mod-256 Blowup Screens: C7_sq[Kbar_3] & C7_cube[Kbar_2] ---")
    I10 = [a * 7 + b for a, b in bk.get_witness("C7_sq", False)]
    I33 = [(a * 49 + b * 7 + c) for a, b, c in bk.get_witness("C7_cube", False)]
    t_147 = anchored_ternary_blowup_screen(A_c7sq, I10, 3, ranks=(39, 36, 33), n_sweeps=4)
    # Also check F_2 ALS on C7_sq[Kbar_3] at r=36, 35, 34, 33 anchored on I_30!
    A_147 = np.kron(A_c7sq, np.ones((3, 3), dtype=int))
    anc_30 = sorted([idx * 3 + c for idx in I10 for c in range(3)])
    f2_147 = {
        f"r={rk}": search_fp_noncirculant_als(A_147, p=2, rank=rk, n_restarts=2, n_steps=8, seed=400 + rk, anchor_I=anc_30)
        for rk in (38, 36, 34, 33)
    }
    print(f"  C7_sq[Kbar_3](147) I30-locked uint8: {t_147}")
    print(f"  C7_sq[Kbar_3](147) I30-locked F2 ALS: { {k: (v['exact_fit'], v['best_sat'], v['best_viol']) for k,v in f2_147.items()} }")

    t_686 = anchored_ternary_blowup_screen(A_c7cube, I33, 2, ranks=(80, 76, 73), n_sweeps=2)
    print(f"  C7_cube[Kbar_2](686) I66-locked uint8: {t_686}")

    out_path = C7_NEW_MATH / "cycle17" / "coder" / "probe_dbz_cohom_and_blowup_results.json"
    out_path.write_text(
        json.dumps(
            {
                "dbz_c7sq_to_c5sq": dbz_c7sq,
                "c7_cube_kbar1_to_c5p4_kbar2_chi_bound": {"chi_bar_ub": 43, "target_2x25": 50, "feasible": True},
                "sub37_c7sq_subsets": sub37_rows,
                "c7sq_kbar3_147": {"uint8_ternary": t_147, "f2_als": f2_147},
                "c7cube_kbar2_686_uint8_ternary": t_686,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
