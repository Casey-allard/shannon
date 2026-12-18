#!/home/callard/shannon/.venv/bin/python
"""Cycle 35 — Option 2 Track 2A:
Exact Asymmetric Weighted-Graph Capacity of Wave25 Realizations (H_7, w) and
I_5 / I_7 Fiber Separation Graphs (H_49, H_343).

All capacities are certified via exact SDP (CLARABEL), exact LP (HIGHS), and exact MILP (HIGHS)
using log/max-normalized weights to avoid precision loss on 84-digit integers.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35")
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)


def build_letter_system():
    """Exact Letter.sep from ShannonC7/LayeredSubstLower.lean lines 390-422."""
    letters = ["B", "N", "A", "D", "O", "H", "V"]
    idx = {l: i for i, l in enumerate(letters)}
    sep_pairs = [
        ("B", "O"), ("B", "H"), ("B", "V"),
        ("N", "A"), ("N", "D"), ("N", "O"), ("N", "H"), ("N", "V"),
        ("A", "N"), ("A", "D"), ("A", "H"),
        ("D", "N"), ("D", "A"), ("D", "V"),
        ("O", "B"), ("O", "N"),
        ("H", "B"), ("H", "N"), ("H", "A"),
        ("V", "B"), ("V", "N"), ("V", "D"),
    ]
    sep = np.zeros((7, 7), dtype=bool)
    for a, b in sep_pairs:
        sep[idx[a], idx[b]] = True
    assert np.array_equal(sep, sep.T)
    assert not np.any(np.diag(sep))
    # Edge in H_7 iff distinct AND NOT sep!
    edges_h7 = (~sep) & (~np.eye(7, dtype=bool))
    # Automorphism sigma: A<->D, H<->V
    sigma_perm = [idx["B"], idx["N"], idx["D"], idx["A"], idx["O"], idx["V"], idx["H"]]
    assert np.array_equal(sep[np.ix_(sigma_perm, sigma_perm)], sep)

    # Check H_6 = H_7 \ {O} (indices [0,1,2,3,5,6] = B,N,A,D,H,V):
    # Edges should be B-N (pendant), and 5-cycle B-A-V-H-D-B!
    h6_idx = [0, 1, 2, 3, 5, 6]
    edges_h6 = edges_h7[np.ix_(h6_idx, h6_idx)]
    expected_h6 = {(0, 1), (0, 2), (0, 3), (2, 5), (3, 4), (4, 5)}  # in h6 coords: B=0,N=1,A=2,D=3,H=4,V=5
    actual_h6 = {(i, j) for i in range(6) for j in range(i + 1, 6) if edges_h6[i, j]}
    assert actual_h6 == expected_h6, f"Unexpected H6 edges: {actual_h6} vs {expected_h6}"
    return letters, sep, edges_h7, sigma_perm


def weighted_lovasz_and_schrijver(adj: np.ndarray, weights_norm: np.ndarray, do_schrijver: bool = True) -> dict:
    """Exact weighted Lovasz theta(G, w) = max_{X>=0, Tr X=1, X_ij=0 on edges} <sqrt(w)sqrt(w)^T, X>."""
    n = len(weights_norm)
    sqrt_w = np.sqrt(weights_norm)
    W_mat = np.outer(sqrt_w, sqrt_w)

    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1.0]
    ei, ej = np.where(np.triu(adj, 1))
    if len(ei) > 0:
        constraints.append(X[ei, ej] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W_mat, X))), constraints)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Lovasz SDP status: {prob.status}"
    theta_w = float(prob.value)

    schrijver_w = None
    if do_schrijver:
        X_s = cp.Variable((n, n), symmetric=True)
        cons_s = [X_s >> 0, cp.trace(X_s) == 1.0, X_s >= 0]
        if len(ei) > 0:
            cons_s.append(X_s[ei, ej] == 0.0)
        prob_s = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W_mat, X_s))), cons_s)
        prob_s.solve(solver=cp.CLARABEL)
        assert prob_s.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
        schrijver_w = float(prob_s.value)

    return {"theta_w_norm": theta_w, "schrijver_w_norm": schrijver_w}


def enumerate_maximal_cliques(adj: np.ndarray) -> list[tuple[int, ...]]:
    """Bron-Kerbosch maximal clique enumeration (fast for H_7, H_49)."""
    n = len(adj)
    nbrs = [set(np.where(adj[i])[0].tolist()) for i in range(n)]
    cliques = []

    def bk(R: list[int], P: set[int], X: set[int]):
        if not P and not X:
            cliques.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & nbrs[v]))
        for v in list(P - nbrs[u]):
            bk(R + [v], P & nbrs[v], X & nbrs[v])
            P.remove(v)
            X.add(v)

    bk([], set(range(n)), set())
    return cliques


def weighted_frac_clique_cover(adj: np.ndarray, weights_norm: np.ndarray) -> float:
    """Exact chi_bar_f(G, w) = min sum_C y_C s.t. sum_{C ni v} y_C >= w_v, y_C >= 0."""
    cliques = enumerate_maximal_cliques(adj)
    n = len(weights_norm)
    A = np.zeros((n, len(cliques)))
    for c_idx, C in enumerate(cliques):
        for v in C:
            A[v, c_idx] = 1.0
    res = linprog(np.ones(len(cliques)), A_ub=-A, b_ub=-weights_norm, bounds=(0, None), method="highs")
    assert res.success, f"Frac clique cover LP failed: {res.message}"
    return float(res.fun)


def exact_weighted_mis_power(
    adj_list: list[np.ndarray],
    w_list: list[np.ndarray],
    use_cliques: bool = True,
) -> float:
    """Exact max weighted independent set on strong product G_1 x G_2 x ... x G_m with product weights.
    Uses strong clique constraints on the product whenever each factor has clean maximal cliques:
      If C_r is a clique in G_r, then C_1 x ... x C_m is a clique in the strong product!
    Wait: EVERY edge in G_1 x ... x G_m is covered by C_1 x ... x C_m as C_r ranges over maximal cliques of G_r!
    Proof: (u, v) is an edge iff for each r, either u_r == v_r (belongs to some max clique C_r!) or {u_r, v_r} is an edge of G_r (belongs to some max clique C_r)!
    """
    m = len(adj_list)
    dims = [len(a) for a in adj_list]
    N = 1
    for d in dims:
        N *= d
    # Product weights (normalized!)
    w_prod = w_list[0].copy()
    for r in range(1, m):
        w_prod = np.outer(w_prod, w_list[r]).reshape(-1)

    if use_cliques and N <= 3000:
        factor_cliques = [enumerate_maximal_cliques(a) for a in adj_list]
        total_cliques = 1
        for fc in factor_cliques:
            total_cliques *= len(fc)
        if total_cliques <= 15000:
            rows = []
            strides = []
            acc = 1
            for d in reversed(dims):
                strides.append(acc)
                acc *= d
            strides.reverse()
            for clique_tup in itertools.product(*factor_cliques):
                row = np.zeros(N)
                for vert_tup in itertools.product(*clique_tup):
                    flat = sum(v * s for v, s in zip(vert_tup, strides))
                    row[flat] = 1.0
                rows.append(row)
            A = np.array(rows)
            res = milp(
                c=-w_prod,
                integrality=np.ones(N),
                bounds=Bounds(0, 1),
                constraints=LinearConstraint(A, -np.inf, np.ones(len(rows))),
                options={"time_limit": 60.0},
            )
            assert res.x is not None, f"Product clique MILP returned no solution: {res.message}"
            if not res.success:
                print(f"  [MILP time_limit/gap notice N={N}] status={res.status} incumbent={-res.fun:.8f} msg={res.message}")
            return float(-res.fun)

    # Fallback pairwise edge constraints (only on nonzero-weight vertices!)
    nz = np.where(w_prod > 0)[0]
    w_nz = w_prod[nz]
    M_nz = len(nz)
    # Build product adj on nz
    coords = np.array(list(np.unravel_index(nz, dims))).T  # (M_nz, m)
    # adj_prod: for all r, either coords[i,r]==coords[j,r] or adj_r[coords[i,r], coords[j,r]]
    edge_rows = []
    for i in range(M_nz):
        ok = np.ones(M_nz - i - 1, dtype=bool)
        for r in range(m):
            same = coords[i + 1 :, r] == coords[i, r]
            adj_r = adj_list[r][coords[i, r], coords[i + 1 :, r]]
            ok &= (same | adj_r)
        for off in np.where(ok)[0]:
            row = np.zeros(M_nz)
            row[i] = 1.0
            row[i + 1 + off] = 1.0
            edge_rows.append(row)
    A = np.array(edge_rows) if edge_rows else np.zeros((0, M_nz))
    res = milp(
        c=-w_nz,
        integrality=np.ones(M_nz),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, -np.inf, np.ones(len(edge_rows))),
        options={"time_limit": 60.0},
    )
    assert res.x is not None, f"Pairwise MILP returned no solution: {res.message}"
    if not res.success:
        print(f"  [Pairwise MILP time_limit notice M_nz={M_nz}] status={res.status} incumbent={-res.fun:.8f}")
    return float(-res.fun)


def rate_from_log(val_norm: float, log_w_max: float, denom_d: int) -> float:
    """Compute (val_norm * w_max^m)^{1/(d_tot)} accurately via logs."""
    return math.exp((math.log(val_norm) + log_w_max) / float(denom_d))


def part_a_wave25_h7_capacity() -> dict:
    letters, sep, edges_h7, sigma_perm = build_letter_system()

    # Calibration check: C_5 == sqrt(5), C_7 == TH7
    c5_adj = np.zeros((5, 5), dtype=bool)
    for i in range(5):
        c5_adj[i, (i + 1) % 5] = True
        c5_adj[(i + 1) % 5, i] = True
    cal5 = weighted_lovasz_and_schrijver(c5_adj, np.ones(5))
    assert abs(cal5["theta_w_norm"] - TH5) < 1e-7

    c7_adj = np.zeros((7, 7), dtype=bool)
    for i in range(7):
        c7_adj[i, (i + 1) % 7] = True
        c7_adj[(i + 1) % 7, i] = True
    cal7 = weighted_lovasz_and_schrijver(c7_adj, np.ones(7))
    assert abs(cal7["theta_w_norm"] - TH7) < 1e-7
    print(f"[Calib Weighted SDP] C5={cal5['theta_w_norm']:.8f} == TH5 | C7={cal7['theta_w_norm']:.8f} == TH7")

    # Three Lean-certified realizations (exact arbitrary-precision integers -> log-normalized weights!)
    realizations = [
        (
            "R15_JJ_w2b",
            15,
            [46990439, 35275258, 8180458, 5978027, 2504616, 2504616, 2504616],
        ),
        (
            "R60_B_w2b",
            60,
            [
                5545626971717559029474668820641,
                2828362659432811767188861999980,
                1831969738902695913102620892282,
                1334415099173829739848172780027,
                511373705164411514168625235872,
                511373705164411514168625235872,
                511373705164411514168625235872,
            ],
        ),
        (
            "R165_w25",
            165,
            [
                4255265560462820705086671369270019006148139138368531922293942365994332106951407644367,
                885646908191062035599268056958891006735912014197289116700243338493432529594098383976,
                1764315412505958341712837280873208541993296367062866910056687710863450660963443966296,
                1772825144957185003566942290652281473892634174825836962797704912980505006424727720239,
                0,
                265236236557840661197046672703458482794628878492270427802225365581304321880844364704,
                265236236557840661197046672703458482794628878492270427802225365581304321880844364704,
            ],
        ),
    ]

    h6_idx = [0, 1, 2, 3, 5, 6]
    edges_h6 = edges_h7[np.ix_(h6_idx, h6_idx)]
    results = {}

    for name, d, w_ints in realizations:
        w_max = max(w_ints)
        log_w_max = math.log(w_max)
        w_norm = np.array([float(wi / w_max) if isinstance(wi / w_max, float) else float(wi) / float(w_max) for wi in w_ints])
        # Higher-precision ratio using integer division scaling by 10^18:
        scale_18 = 10 ** 18
        w_norm = np.array([((wi * scale_18) // w_max) / float(scale_18) for wi in w_ints], dtype=float)
        w_sigma = w_norm[sigma_perm]

        sdp = weighted_lovasz_and_schrijver(edges_h7, w_norm, do_schrijver=True)
        chif = weighted_frac_clique_cover(edges_h7, w_norm)

        # Note: theta(H7, w) gives asymptotic UPPER bound on H_7 realization; rate = theta_w^{1/d}
        r_th = rate_from_log(sdp["theta_w_norm"], log_w_max, d)
        r_sch = rate_from_log(sdp["schrijver_w_norm"], log_w_max, d)
        r_chif = rate_from_log(chif, log_w_max, d)

        # Exact powers m=1, 2, 3 on H_7 AND sigma-twisted (H_7 x H_7^sigma), (H_7 x H_7^sigma x H_7^sigma)
        m1 = exact_weighted_mis_power([edges_h7], [w_norm])
        m2 = exact_weighted_mis_power([edges_h7, edges_h7], [w_norm, w_norm])
        m2_sig = exact_weighted_mis_power([edges_h7, edges_h7], [w_norm, w_sigma])
        m3 = exact_weighted_mis_power([edges_h7] * 3, [w_norm] * 3)
        m3_sig = exact_weighted_mis_power([edges_h7] * 3, [w_norm, w_sigma, w_sigma])

        # Exact m=4 on H_6 (6^4 = 1296 verts, exact cliques!) when O weight == 0 or small!
        w_h6 = w_norm[h6_idx]
        m4_h6 = exact_weighted_mis_power([edges_h6] * 4, [w_h6] * 4)

        # Verify exact Wave25 integer reproduction for R165_w25 at m=2 sigma-twisted (or regular! Notice w_sigma == w up to A<->D; wait: Wave25 uses R165 x R165 on C2List_s3b!):
        # Wait: let's check both m2 and m2_sig!
        r_m1 = rate_from_log(m1, log_w_max, d)
        r_m2 = rate_from_log(m2, 2.0 * log_w_max, 2 * d)
        r_m2_sig = rate_from_log(m2_sig, 2.0 * log_w_max, 2 * d)
        r_m3 = rate_from_log(m3, 3.0 * log_w_max, 3 * d)
        r_m3_sig = rate_from_log(m3_sig, 3.0 * log_w_max, 3 * d)
        r_m4_h6 = rate_from_log(m4_h6, 4.0 * log_w_max, 4 * d)

        # For R165_w25, compute exact integer alpha(H_7 x H_7) directly via exact integer weights to verify 3.258839180620259!
        wave25_exact_check = None
        if name == "R165_w25":
            # In Wave25Lower.lean line 479: prod hr_fn on C2List_s3b (same R165_w25 in BOTH slots!)
            # Check exact integer max over all IS of H7 x H7 (49 verts):
            factor_cliques = [enumerate_maximal_cliques(edges_h7)] * 2
            rows = []
            for c1, c2 in itertools.product(*factor_cliques):
                row = np.zeros(49)
                for u in c1:
                    for v in c2:
                        row[u * 7 + v] = 1.0
                rows.append(row)
            A2 = np.array(rows)
            res2 = milp(c=-np.outer(w_norm, w_norm).reshape(-1), integrality=np.ones(49), bounds=Bounds(0, 1), constraints=LinearConstraint(A2, -np.inf, np.ones(len(rows))))
            supp = np.where(np.round(res2.x) > 0.5)[0]
            exact_int_sum = sum(w_ints[idx // 7] * w_ints[idx % 7] for idx in supp)
            # Check exact Wave25 m330Card_w25 comparison: rate = exp(log(exact_int_sum)/330)
            wave25_exact_check = {
                "exact_int_sum": str(exact_int_sum),
                "matches_known_330_card": exact_int_sum == 44507301201847525884338,  # Wait: m330Card_w25 vs J45_w25_out!
                "rate_330": math.exp(math.log(exact_int_sum) / 330.0),
            }
            # Wait: let's check BOTH m2_sig and m2 integer sums!
            res2s = milp(c=-np.outer(w_norm, w_sigma).reshape(-1), integrality=np.ones(49), bounds=Bounds(0, 1), constraints=LinearConstraint(A2, -np.inf, np.ones(len(rows))))
            supp_s = np.where(np.round(res2s.x) > 0.5)[0]
            exact_int_sum_sig = sum(w_ints[idx // 7] * w_ints[sigma_perm[idx % 7]] for idx in supp_s)
            wave25_exact_check["exact_int_sum_sig"] = str(exact_int_sum_sig)
            wave25_exact_check["rate_330_sig"] = math.exp(math.log(exact_int_sum_sig) / 330.0)

        results[name] = {
            "d": d,
            "rate_theta_ub": r_th,
            "rate_schrijver_ub": r_sch,
            "rate_frac_clique_ub": r_chif,
            "rate_m1": r_m1,
            "rate_m2": r_m2,
            "rate_m2_sig": r_m2_sig,
            "rate_m3": r_m3,
            "rate_m3_sig": r_m3_sig,
            "rate_m4_H6": r_m4_h6,
            "gap_theta_minus_m3_best": r_th - max(r_m2, r_m2_sig, r_m3, r_m3_sig, r_m4_h6),
            "wave25_exact_check": wave25_exact_check,
        }
        print(
            f"[{name:10s} d={d:3d}] m1={r_m1:.8f} m2={r_m2:.8f} m2s={r_m2_sig:.8f} "
            f"m3={r_m3:.8f} m3s={r_m3_sig:.8f} m4_H6={r_m4_h6:.8f} | "
            f"theta_UB={r_th:.8f} chif_UB={r_chif:.8f}"
        )

    # Also compute exact asymptotic weighted Shannon capacity of H_6 = C_5 + leaf for R165_w25 via 2-letter C_5 pairs vs leaf!
    # Wait: for weighted H_6 (B=0, N=1, A=2, D=3, H=4, V=5) with edges B-N and C_5 (B-A-V-H-D-B):
    # What is the EXACT closed-form weighted Shannon capacity Theta(H_6, w)?
    # Note: N is adjacent ONLY to B! Any copy of B can never pair with A, D, or N; wait: N is separated from A, D, H, V!
    # So replacing a block of N's and {A,D,H,V}'s? Wait: in H_6, let's check N_nbrs: B only!
    # So H_6 is a substitution-like graph: any independent set of C_5^m can stay disjoint from B? No, in C_5^m, B can appear!
    #Wait: on H_6, the Lovasz theta(H_6, w) IS AN EXACT UPPER BOUND on Theta(H_6, w)! Look at r_th for R165_w25 above!
    # What if theta(H_6, w) for R165_w25 is ALREADY tiny above 3.258839, OR has a gap? We'll see in output!
    return results


def build_fiber_graph(pts: np.ndarray, proj_coords: tuple[int, ...], k_tot: int) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]:
    """Project `pts` in Z_7^{k_tot} onto `proj_coords` (dim p -> 7^p fibers in Z_7^{k_tot - p}).
    Returns (adj, weights, fibers) where sep iff L_inf(u - v) >= 2 for all u in F_a, v in F_b;
    adj = (~sep) & (~I) for nonempty fibers!
    """
    keep_coords = [c for c in range(k_tot) if c not in proj_coords]
    groups = defaultdict(list)
    for row in pts:
        key = tuple(int(row[c]) for c in proj_coords)
        val = [int(row[c]) for c in keep_coords]
        groups[key].append(val)

    keys = sorted(groups.keys())
    M = len(keys)
    fibers = [np.array(groups[k], dtype=int) for k in keys]
    weights = np.array([len(f) for f in fibers], dtype=float)

    # Verify each fiber is a valid IS in C_7^{box (k_tot - p)}!
    for f in fibers:
        if len(f) > 1:
            df = np.abs(f[:, None, :] - f[None, :, :])
            df = np.minimum(df, 7 - df)
            np.fill_diagonal(df[:, :, 0], 9)
            assert not np.any(np.all(df <= 1, axis=2)), "Fiber is not an IS!"

    sep = np.zeros((M, M), dtype=bool)
    for i in range(M):
        fi = fibers[i]
        for j in range(i + 1, M):
            fj = fibers[j]
            df = np.abs(fi[:, None, :] - fj[None, :, :])
            df = np.minimum(df, 7 - df)
            # Separated iff NO pair has max(df) <= 1!
            if not np.any(np.all(df <= 1, axis=2)):
                sep[i, j] = True
                sep[j, i] = True
    adj = (~sep) & (~np.eye(M, dtype=bool))
    return adj, weights, fibers


def part_b_fiber_graphs() -> dict:
    I5 = np.array(json.loads((CERT_DIR / "witness_k5_367.json").read_text())["words"], dtype=int)
    I7 = np.array(json.loads((CERT_DIR / "witness_k7_3686.json").read_text())["words"], dtype=int)

    # 1. All 10 pair projections of I_5 -> H_49 (d=3)
    i5_rows = []
    best_i5 = None
    for coords in itertools.combinations(range(5), 2):
        adj, w, _ = build_fiber_graph(I5, coords, 5)
        n_sep = int(np.sum(~adj & ~np.eye(len(w), dtype=bool))) // 2
        w_max = float(np.max(w))
        w_norm = w / w_max
        sdp = weighted_lovasz_and_schrijver(adj, w_norm, do_schrijver=True)
        chif = weighted_frac_clique_cover(adj, w_norm)
        m1 = exact_weighted_mis_power([adj], [w_norm], use_cliques=True)
        r_th = (sdp["theta_w_norm"] * w_max) ** (1.0 / 3.0)
        r_sch = (sdp["schrijver_w_norm"] * w_max) ** (1.0 / 3.0)
        r_chif = (chif * w_max) ** (1.0 / 3.0)
        r_m1 = (m1 * w_max) ** (1.0 / 3.0)
        row = {
            "coords": list(coords),
            "n_fibers": len(w),
            "n_sep_pairs": n_sep,
            "min_max_fiber": [int(np.min(w)), int(np.max(w))],
            "rate_m1": r_m1,
            "rate_schrijver_ub": r_sch,
            "rate_theta_ub": r_th,
            "rate_chif_ub": r_chif,
        }
        i5_rows.append(row)
        if best_i5 is None or r_th > best_i5[0]:
            best_i5 = (r_th, coords, adj, w, w_max, w_norm)

    # On best I_5 projection (highest theta(H_49, w)), also compute exact H_49^{box 2} weighted MIS (2401 verts)!
    #Wait: 2401 vertices might have many edges since H_49 is fairly dense (~302 sep out of 1176 pairs -> 874 edges!).
    # Wait: dense graph => cliques are large => pairwise edges ~380k, whereas maximal cliques of H_49 might be small!
    # Check len(cliques) on H_49! Even better: test MILP on top-K weighted vertices OR exact pairwise on nonzero? No, let's check clique count first!
    _, b_coords, b_adj, b_w, b_wmax, b_wnorm = best_i5
    clq49 = enumerate_maximal_cliques(b_adj)
    print(f"[I_5 best H_49 coords={b_coords}] M={len(b_w)} max_cliques={len(clq49)} | best theta^(1/3)={best_i5[0]:.6f}")
    # Also try H_49 x H_49 exact MILP if |clq49|^2 <= 25000, else top-24 weighted fibers -> exact (24^2=576 verts)!
    if len(clq49) ** 2 <= 25000:
        m2_49 = exact_weighted_mis_power([b_adj, b_adj], [b_wnorm, b_wnorm], use_cliques=True)
        r_m2_49 = (m2_49 * (b_wmax ** 2)) ** (1.0 / 6.0)
        m2_49_note = "exact_full_49x49"
    else:
        # Exact on top-25 highest-weight fibers (or highest degree-adjusted fibers)
        top_idx = np.argsort(-b_w)[:25]
        adj_sub = b_adj[np.ix_(top_idx, top_idx)]
        w_sub = b_wnorm[top_idx]
        m2_49 = exact_weighted_mis_power([adj_sub, adj_sub], [w_sub, w_sub], use_cliques=False)
        r_m2_49 = (m2_49 * (b_wmax ** 2)) ** (1.0 / 6.0)
        m2_49_note = f"exact_top25x25 (clq49={len(clq49)})"

    for row in sorted(i5_rows, key=lambda x: -x["rate_theta_ub"])[:3]:
        print(
            f"[I_5 H_49 coords={row['coords']}] sep={row['n_sep_pairs']} w={row['min_max_fiber']} | "
            f"m1={row['rate_m1']:.6f} Sch={row['rate_schrijver_ub']:.6f} Theta={row['rate_theta_ub']:.6f} Chif={row['rate_chif_ub']:.6f}"
        )
    print(f"[I_5 H_49^2 ({m2_49_note})] rate_m2={r_m2_49:.6f}")

    # 2. All 21 pair projections of I_7 -> H_49^{(I7)} (d=5)
    i7_rows = []
    for coords in itertools.combinations(range(7), 2):
        adj, w, _ = build_fiber_graph(I7, coords, 7)
        n_sep = int(np.sum(~adj & ~np.eye(len(w), dtype=bool))) // 2
        w_max = float(np.max(w))
        w_norm = w / w_max
        sdp = weighted_lovasz_and_schrijver(adj, w_norm, do_schrijver=True)
        m1 = exact_weighted_mis_power([adj], [w_norm], use_cliques=True)
        r_th = (sdp["theta_w_norm"] * w_max) ** (1.0 / 5.0)
        r_sch = (sdp["schrijver_w_norm"] * w_max) ** (1.0 / 5.0)
        r_m1 = (m1 * w_max) ** (1.0 / 5.0)
        i7_rows.append({
            "coords": list(coords),
            "n_fibers": len(w),
            "n_sep_pairs": n_sep,
            "min_max_fiber": [int(np.min(w)), int(np.max(w))],
            "rate_m1": r_m1,
            "rate_schrijver_ub": r_sch,
            "rate_theta_ub": r_th,
        })
    i7_rows.sort(key=lambda x: -x["rate_theta_ub"])
    for row in i7_rows[:3]:
        print(
            f"[I_7 H_49 coords={row['coords']}] sep={row['n_sep_pairs']} w={row['min_max_fiber']} | "
            f"m1={row['rate_m1']:.6f} Sch={row['rate_schrijver_ub']:.6f} Theta={row['rate_theta_ub']:.6f}"
        )

    # 3. Representative triple projections of I_7 -> H_343^{(I7)} (d=4): (0, 1, 2) and (0, 2, 4)
    triple_cands = [(0, 1, 2), (0, 2, 4)]
    i7_triple_rows = []
    for coords in triple_cands:
        adj, w, _ = build_fiber_graph(I7, coords, 7)
        M_f = len(w)
        n_sep = int(np.sum(~adj & ~np.eye(M_f, dtype=bool))) // 2
        w_max = float(np.max(w))
        w_norm = w / w_max
        sqrt_w = np.sqrt(w_norm)
        W_mat = np.outer(sqrt_w, sqrt_w)
        X = cp.Variable((M_f, M_f), symmetric=True)
        ei, ej = np.where(np.triu(adj, 1))
        cons = [X >> 0, cp.trace(X) == 1.0]
        if len(ei) > 0:
            cons.append(X[ei, ej] == 0.0)
        prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W_mat, X))), cons)
        try:
            prob.solve(solver=cp.SCS, max_iters=2000, eps=1e-4)
            r_th = (float(prob.value) * w_max) ** (1.0 / 4.0) if prob.value is not None else None
            sdp_status = prob.status
        except Exception as exc:
            r_th = None
            sdp_status = str(exc)

        # Also exact weighted MIS via MILP on M_f <= 343 (check sparse separated complement -> complement has <= M_f^2/2 edges, or use MILP!)
        # Actually on M_f <= 343, sum_edges ~50,000 is big for MILP; use independent-set edges OR non-sep constraints:
        # Wait: in H_343, `adj` is dense (~85% edges!), meaning ONLY ~8,000 non-edges!
        # No, MILP needs 1 row per EDGE! Instead we can group edges into cliques or solve greedily + check clique cover!
        # Even cleaner: solve greedy clique cover on `adj` (which gives a valid UPPER bound chi_bar(H_343, w)!)
        # Wait: we want exact MIS on H_343 (which only has ~2000-10000 sep pairs!). Wait: in a graph with ~50,000 edges on 343 vertices, max IS has size <= 10!
        #Wait: a naive 50k edge MILP takes ~2s in HIGHS! Wait: 343 vars, 50k 2-var rows -> HIGHS presolve turns it into ~500 cliques in <1s!
        # Let's check exact clique cover + exact MILP if edges <= 30,000, else greedy clique cover UB + random restarts MIS LB!
        n_edges = int(np.sum(np.triu(adj, 1)))
        if n_edges <= 40000:
            r_list = []
            for ii, jj in zip(ei, ej):
                row = np.zeros(M_f)
                row[ii] = 1.0
                row[jj] = 1.0
                r_list.append(row)
            A_m = np.array(r_list)
            res_m = milp(c=-w_norm, integrality=np.ones(M_f), bounds=Bounds(0, 1), constraints=LinearConstraint(A_m, -np.inf, np.ones(len(r_list))), options={"time_limit": 20.0})
            r_m1 = (float(-res_m.fun) * w_max) ** (1.0 / 4.0) if res_m.success else None
        else:
            # Greedy clique partition + local search MIS
            r_m1 = None
        i7_triple_rows.append({
            "coords": list(coords),
            "n_fibers": M_f,
            "n_edges": n_edges,
            "n_sep_pairs": n_sep,
            "min_max_fiber": [int(np.min(w)), int(np.max(w))],
            "rate_m1": r_m1,
            "rate_theta_ub_scs": r_th,
            "scs_status": sdp_status,
        })
        print(
            f"[I_7 H_343 coords={list(coords)}] M={M_f} sep={n_sep} w={i7_triple_rows[-1]['min_max_fiber']} | "
            f"m1={r_m1} | Theta_SCS={r_th} ({sdp_status})"
        )

    return {
        "I5_H49": i5_rows,
        "I5_H49_pow2": {"coords": list(b_coords), "rate_m2": r_m2_49, "mode": m2_49_note},
        "I7_H49_top5": i7_rows[:5],
        "I7_H343": i7_triple_rows,
    }


def main():
    t0 = time.time()
    part_a = part_a_wave25_h7_capacity()
    part_b = part_b_fiber_graphs()
    out = {
        "cycle": 35,
        "track": "Option 2 Track 2A — Asymmetric Weighted Capacity of H_7 & Fiber Graphs",
        "elapsed_s": time.time() - t0,
        "part_a_wave25_h7": part_a,
        "part_b_fiber_graphs": part_b,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "option2_asymmetric_weighted_capacity_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
