#!/usr/bin/env python3
"""
probe_qbar_decay_and_vrana.py — Cycle 8 Frontiers B, C, D Probe (`@lab-coder`)

Part (a) — Frontiers C & D: R_k -> theta_7 Smearing Decay & Conditional e_lam_P Across Stages
  Measures exact Qbar_k(I), R_k(I), log(th_m / R_k), Lam_k / Qbar_k, weight spectrum p_w,
  and subset-averaged conditional e_lam_P / |I| across s = 0..n-1 conditioned coordinates on:
    - Controls: C5_sq(5), C5_p4(25)
    - Optimal non-product C7^n: C7_sq(10), C7_cube(#0, #91, #419, #928), C7_p4(108), C7_p5(367)
    - Product controls: C7_sq^2(100), C7_cube*C7(99), C7_sq*C7_cube(330)

Part (b) — Frontier B: Vrana (2021) / Korner Convex-Corner Entropy Profiles H_A(G, P)
  Computes H_A(G, P) = -max_{a in A} sum P_x log(a_x) comparing QSTAB(G), TH(G), and VP(G)
  across uniform, independent-set-mixed, neighborhood-skewed, and gap-maximizing distributions P
  on C5, C7, C7_compl, C5_sq, C7_sq.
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

import gc
import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
CYCLE7_PACK = C7_NEW_MATH / "cycle7" / "packing"
for _p in (C7_NEW_MATH, CYCLE6_CODER, CYCLE7_PACK):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_idempotent_conv import build_c5_p4_25  # noqa: E402
from verify_cycle7_packing import e_lam_P_for_sub, lovasz_M_dual  # noqa: E402


# ---------------------------------------------------------------------------
# Part (a): Qbar_k Smearing Decay & Subset-Averaged Conditional e_lam_P
# ---------------------------------------------------------------------------

def prod_pts(A_pts: Sequence[Sequence[int]], B_pts: Sequence[Sequence[int]]) -> List[Tuple[int, ...]]:
    return [tuple(a) + tuple(b) for a in A_pts for b in B_pts]


def analyze_qbar_and_cond_elam(
    name: str,
    pts_seq: Sequence[Sequence[int]],
    m: int,
) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    M_dual = lovasz_M_dual(m)
    lam1_d = np.fft.fft(M_dual[0]).real
    lam1_d[np.abs(lam1_d) < 1e-13] = 0.0
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT

    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    W = np.abs(np.fft.fftn(ind)) ** 2
    Ld = lam1_d
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, lam1_d)
    p_dist = (W / float(m ** n) * Ld) / float(N)
    assert abs(float(np.sum(p_dist)) - 1.0) < 1e-7

    # Exact weight histogram wh[0..n]
    wh = np.zeros(n + 1, dtype=float)
    for idx, val in np.ndenumerate(p_dist):
        if val > 1e-16:
            wh[sum(1 for c in idx if c != 0)] += float(val)

    Q = [
        float(N) * (th ** k) * sum(wh[w] * math.comb(n - w, k) / math.comb(n, k) for w in range(n - k + 1))
        for k in range(n + 1)
    ]
    Lam_k = [Q[k] - float(N * N) / (th ** (n - k)) for k in range(n + 1)]
    Lam_over_Q = [Lam_k[k] / Q[k] for k in range(n + 1)]
    R = [Q[k] / Q[k - 1] for k in range(1, n + 1)]
    log_gaps = [math.log(th / r) for r in R]
    assert abs(float(np.prod(R)) - float(N)) < 1e-5

    # Subset-averaged conditional e_lam_P / |I| and lam_gap / |I| across s = 0 .. n-1 conditioned coords
    cond_stages: List[Dict[str, Any]] = []
    for s in range(n):
        rem_dim = n - s
        subsets = list(itertools.combinations(range(n), s))
        el_vals: List[float] = []
        lg_vals: List[float] = []
        hp_vals: List[float] = []
        n_groups: List[int] = []
        for S in subsets:
            rem_cols = [j for j in range(n) if j not in S]
            if s == 0:
                el, lg, hp = e_lam_P_for_sub(pts, m, lam1_d, th)
                el_vals.append(el)
                lg_vals.append(lg)
                hp_vals.append(hp)
                n_groups.append(1)
            else:
                pref_arr = pts[:, S]
                uniq, inv = np.unique(pref_arr, axis=0, return_inverse=True)
                el_acc, lg_acc, hp_acc = 0.0, 0.0, 0.0
                for gi in range(len(uniq)):
                    sub = pts[inv == gi][:, rem_cols]
                    wt_g = float(len(sub)) / float(N)
                    el, lg, hp = e_lam_P_for_sub(sub, m, lam1_d, th)
                    el_acc += wt_g * el
                    lg_acc += wt_g * lg
                    hp_acc += wt_g * hp
                el_vals.append(el_acc)
                lg_vals.append(lg_acc)
                hp_vals.append(hp_acc)
                n_groups.append(len(uniq))
        cond_stages.append({
            "cond_s": s,
            "rem_dim": rem_dim,
            "avg_groups": float(np.mean(n_groups)),
            "cond_e_lam_P_N": float(np.mean(el_vals)),
            "cond_lam_gap_N": float(np.mean(lg_vals)),
            "cond_hp_I4_N": float(np.mean(hp_vals)),
        })

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "theta_m": th,
        "wh": [float(round(x, 6)) for x in wh],
        "R_k": [float(round(x, 6)) for x in R],
        "log_gaps": [float(round(x, 6)) for x in log_gaps],
        "total_log_gap": float(sum(log_gaps)),
        "geom_R": float(N ** (1.0 / n)),
        "Lam_over_Q": [float(round(x, 6)) for x in Lam_over_Q],
        "Lam_over_N": [float(round(x / N, 6)) for x in Lam_k],
        "cond_stages": cond_stages,
    }


# ---------------------------------------------------------------------------
# Part (b): Vrana (2021) / Korner Convex-Corner Entropy Profiles H_A(G, P)
# ---------------------------------------------------------------------------

def enumerate_max_cliques(A: np.ndarray, limit: int = 5000) -> Tuple[List[Tuple[int, ...]], bool]:
    """Bron-Kerbosch maximal clique enumeration on adjacency matrix A. Returns (cliques, complete)."""
    N = len(A)
    nbrs = [set(int(j) for j in np.flatnonzero(A[i])) for i in range(N)]
    out: List[Tuple[int, ...]] = []

    def bk_rec(R: List[int], P: set[int], X: set[int]) -> None:
        if len(out) >= limit:
            return
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & nbrs[v]))
        for v in list(P - nbrs[u]):
            bk_rec(R + [v], P & nbrs[v], X & nbrs[v])
            P.remove(v)
            X.add(v)

    bk_rec([], set(range(N)), set())
    return out, len(out) < limit


def solve_HA_polytope(P: np.ndarray, sets: Sequence[Tuple[int, ...]], mode: str) -> Tuple[float, np.ndarray]:
    """
    Solve max sum_i P_i log(a_i) over:
      mode='QSTAB': a >= 0, sum_{i in C} a_i <= 1 for each clique C in `sets`
      mode='VP':    a <= sum_I lam_I 1_I, lam >= 0, sum lam = 1 for each MIS I in `sets`
    Returns (H_A = -opt_val, a_opt).
    """
    N = len(P)
    a = cp.Variable(N, pos=True)
    cons: List[Any] = []
    if mode == "QSTAB":
        M_c = np.zeros((len(sets), N), dtype=float)
        for r, C in enumerate(sets):
            M_c[r, list(C)] = 1.0
        cons.append(M_c @ a <= 1.0)
    elif mode == "VP":
        M_i = np.zeros((N, len(sets)), dtype=float)
        for c, I_set in enumerate(sets):
            M_i[list(I_set), c] = 1.0
        lam = cp.Variable(len(sets), nonneg=True)
        cons.extend([cp.sum(lam) == 1.0, a <= M_i @ lam])
    else:
        raise ValueError(mode)

    prob = cp.Problem(cp.Maximize(P @ cp.log(a)), cons)
    prob.solve(solver=cp.SCS, eps=1e-6, max_iters=30000)
    val = float(prob.value)
    a_val = np.array(a.value, dtype=float)
    del prob, a, cons
    gc.collect()
    return -val, a_val


def solve_HA_TH(P: np.ndarray, A: np.ndarray) -> Tuple[float, np.ndarray]:
    """
    Solve H_{TH(G)}(P) = -max_{a in TH(G)} sum_i P_i log(a_i)
    via exact (N+1)x(N+1) GLS SDP: X_{00}=1, X_{0i}=X_{ii}=a_i, X_{ij}=0 on edges of G.
    """
    N = len(A)
    edges = np.argwhere(np.triu(A, 1))
    X = cp.Variable((N + 1, N + 1), symmetric=True)
    a = cp.diag(X)[1:]
    cons = [
        X >> 0,
        X[0, 0] == 1.0,
        X[0, 1:] == a,
        a >= 1e-9,
    ]
    if len(edges) > 0:
        cons.append(X[edges[:, 0] + 1, edges[:, 1] + 1] == 0.0)
    prob = cp.Problem(cp.Maximize(P @ cp.log(a)), cons)
    prob.solve(solver=cp.SCS, eps=1e-6, max_iters=35000)
    val = float(prob.value)
    a_val = np.array(a.value, dtype=float)
    del prob, X, cons
    gc.collect()
    return -val, a_val


def c7_sq_aut_orbit(pts_2d: Sequence[Tuple[int, int]], m: int = 7) -> List[Tuple[int, ...]]:
    """Generate distinct sets in Aut(C_m^2) orbit of I."""
    seen = set()
    for sx in range(m):
        for sy in range(m):
            for rx in (1, -1):
                for ry in (1, -1):
                    for swap in (False, True):
                        s = set()
                        for x, y in pts_2d:
                            x1 = (rx * x + sx) % m
                            y1 = (ry * y + sy) % m
                            if swap:
                                x1, y1 = y1, x1
                            s.add(x1 * m + y1)
                        seen.add(tuple(sorted(s)))
    return sorted(seen)


def analyze_vrana_graph(gname: str, A: np.ndarray, I_opt: Sequence[int]) -> Dict[str, Any]:
    N = len(A)
    cliques, clq_ok = enumerate_max_cliques(A, limit=4000)
    A_comp = bk.adj_complement(A)
    mis_list, mis_ok = enumerate_max_cliques(A_comp, limit=2000)
    vp_exact = mis_ok
    if not mis_ok:
        # Use full Aut(C_7^2) orbit of optimal alpha-set (gives exact lower bound on a in VP -> upper on H_VP, or wait: subset of MIS gives >= H_VP!)
        m = 7 if N == 49 else 5
        pts2 = [(i // m, i % m) for i in I_opt]
        mis_list = c7_sq_aut_orbit(pts2, m=m)

    # Candidate distributions P in Delta(V):
    P_unif = np.full(N, 1.0 / N, dtype=float)
    P_I = np.zeros(N, dtype=float)
    P_I[list(I_opt)] = 1.0 / len(I_opt)
    P_mix50 = 0.5 * P_unif + 0.5 * P_I
    P_mix80 = 0.8 * P_unif + 0.2 * P_I

    # Skewed neighborhood distribution: weight closed neighborhood N[0] at 0.5, rest at 0.5
    nb0 = np.flatnonzero(A[0] == 1).tolist() + [0]
    P_nb = np.zeros(N, dtype=float)
    P_nb[nb0] = 0.5 / len(nb0)
    rest = [i for i in range(N) if i not in nb0]
    P_nb[rest] = 0.5 / len(rest)

    # Also test Dirichlet random samples + local ascent to find max H_VP - H_TH (for N <= 25)
    rng = np.random.default_rng(808 + N)
    dists: List[Tuple[str, np.ndarray]] = [
        ("unif", P_unif),
        ("mix80_I20", P_mix80),
        ("mix50_I50", P_mix50),
        ("nb_skew", P_nb),
    ]
    if N <= 25:
        best_gap = (-1.0, P_unif)
        for _ in range(12):
            Pr = rng.dirichlet(np.ones(N) * 1.5)
            h_th, _ = solve_HA_TH(Pr, A)
            h_vp, _ = solve_HA_polytope(Pr, mis_list, "VP")
            if h_vp - h_th > best_gap[0]:
                best_gap = (h_vp - h_th, Pr)
        dists.append(("rand_max_gap", best_gap[1]))

    records: List[Dict[str, Any]] = []
    for dname, P in dists:
        h_qs, _ = solve_HA_polytope(P, cliques, "QSTAB")
        h_th, _ = solve_HA_TH(P, A)
        h_vp, _ = solve_HA_polytope(P, mis_list, "VP")
        records.append({
            "dist": dname,
            "H_QSTAB": h_qs,
            "H_TH": h_th,
            "H_VP": h_vp,
            "exp_QSTAB": math.exp(h_qs),
            "exp_TH": math.exp(h_th),
            "exp_VP": math.exp(h_vp),
            "gap_TH_QSTAB": h_th - h_qs,
            "gap_VP_TH": h_vp - h_th,
        })

    return {
        "graph": gname,
        "N": N,
        "n_cliques": len(cliques),
        "n_mis_used": len(mis_list),
        "vp_exact": vp_exact,
        "profiles": records,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 92)
    print("probe_qbar_decay_and_vrana.py — Frontiers B, C, D: Qbar_k Decay + Vrana Convex Corners")
    print("=" * 92)

    # -----------------------------------------------------------------------
    # Part (a): Qbar_k -> th7 Smearing Decay & Conditional e_lam_P
    # -----------------------------------------------------------------------
    print("\n--- Part (a): Qbar_k(I), R_k(I), Lam_k/Qbar_k & Subset-Averaged Conditional e_lam_P ---")
    orbits = bk.load_c7_cube_all_33_orbits()
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = build_c5_p4_25()
    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)

    targets_a = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", c5_p4, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_cube_orb91(33)", orbits[91], 7),
        ("C7_cube_orb419(33)", orbits[419], 7),
        ("C7_cube_orb928(33)", orbits[928], 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("PROD_C7_cube*C7(99)", prod_pts(c7_cube, bk.get_witness("C7", False)), 7),
        ("PROD_C7_sq*C7_cube(330)", prod_pts(c7_sq, c7_cube), 7),
    ]

    part_a_res: Dict[str, Any] = {}
    for gname, wpts, m in targets_a:
        res = analyze_qbar_and_cond_elam(gname, wpts, m)
        part_a_res[gname] = res
        elam_list = [round(s["cond_e_lam_P_N"], 5) for s in res["cond_stages"]]
        lgap_list = [round(s["cond_lam_gap_N"], 5) for s in res["cond_stages"]]
        print(
            f"  [{gname:24s}] geom_R={res['geom_R']:.5f}, total_log_gap={res['total_log_gap']:.5f} | "
            f"wh={res['wh']}"
        )
        print(f"    R_k       = {res['R_k']}")
        print(f"    Lam_k/Q_k = {res['Lam_over_Q']}")
        print(f"    cond e_lam_P/|I| (s=0..n-1) = {elam_list}")
        print(f"    cond lam_gap/|I| (s=0..n-1) = {lgap_list}")

    # -----------------------------------------------------------------------
    # Part (b): Vrana / Korner Convex-Corner Entropy Profiles H_A(G, P)
    # -----------------------------------------------------------------------
    print("\n--- Part (b): Vrana / Korner Convex-Corner Entropy Profiles H_A(G, P) ---")
    graphs = bk.build_standard_graphs(include_harness_graphs=False)
    vrana_targets = [
        ("C5", graphs["C5"], [x[0] for x in bk.get_witness("C5", False)]),
        ("C7", graphs["C7"], [x[0] for x in bk.get_witness("C7", False)]),
        ("C7_compl", graphs["C7_compl"], [x[0] for x in bk.get_witness("C7_compl", False)]),
        ("C5_sq", graphs["C5_sq"], [x * 5 + y for x, y in c5_sq]),
        ("C7_sq", graphs["C7_sq"], [x * 7 + y for x, y in c7_sq]),
    ]
    part_b_res: Dict[str, Any] = {}
    for gname, A_g, I_idx in vrana_targets:
        vr = analyze_vrana_graph(gname, A_g, I_idx)
        part_b_res[gname] = vr
        print(f"  [{gname}] (N={vr['N']}, cliques={vr['n_cliques']}, MIS_used={vr['n_mis_used']}, vp_exact={vr['vp_exact']}):")
        for pr in vr["profiles"]:
            print(
                f"    P={pr['dist']:12s}: H_QSTAB={pr['H_QSTAB']:.5f} (e={pr['exp_QSTAB']:.4f}), "
                f"H_TH={pr['H_TH']:.5f} (e={pr['exp_TH']:.4f}), "
                f"H_VP={pr['H_VP']:.5f} (e={pr['exp_VP']:.4f}) | "
                f"gap(VP-TH)={pr['gap_VP_TH']:.5f}"
            )

    out_path = C7_NEW_MATH / "cycle8" / "coder" / "probe_qbar_decay_and_vrana_results.json"
    out_path.write_text(
        json.dumps(
            {
                "part_a_qbar_and_cond": part_a_res,
                "part_b_vrana_profiles": part_b_res,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
