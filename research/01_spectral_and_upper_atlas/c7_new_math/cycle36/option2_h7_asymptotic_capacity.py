#!/home/callard/shannon/.venv/bin/python
"""Cycle 36 — Option 2 Track 2A:
Exact Asymptotic Weighted Shannon Capacity Theta(H_7, w) across all 5 Lean-certified realizations:
  baseR5 (d=5), R10A (d=10), R15_JJ_w2b (d=15), R60_B_w2b (d=60), R165_w25 (d=165).
1. Exact weighted Lovasz, Schrijver, H_6 (O dropped), C_5 (O,N dropped), and m=1,2,3,4 MIS rates.
2. Exact Method-of-Types / Recursive Self-Substitution inside H_7^2 (7 macro-letters satisfying Letter.sep)
   testing whether fixed-point / Perron self-substitution beats 3.258839180620259!
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35")
import option2_asymmetric_weighted_capacity as c35_w

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle36")
WAV25 = 3.258839180620259


def get_five_realizations() -> list[tuple[str, int, list[int]]]:
    return [
        ("baseR5", 5, [359, 322, 19, 26, 8, 8, 8]),
        ("R10A", 10, [129601, 105709, 16744, 12236, 5152, 5152, 5152]),
        ("R15_JJ_w2b", 15, [46990439, 35275258, 8180458, 5978027, 2504616, 2504616, 2504616]),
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


def verify_simplicial_dominance(edges_h7: np.ndarray, sep: np.ndarray):
    """Verify N(N) = {B} subset N(A) cap N(D), and N(O) = {A, D, H, V} disjoint from {B, N}."""
    nbrs = [set(np.where(edges_h7[i])[0].tolist()) for i in range(7)]
    # [B=0, N=1, A=2, D=3, O=4, H=5, V=6]
    assert nbrs[1] == {0}
    assert nbrs[1].issubset(nbrs[2] & nbrs[3])
    assert nbrs[4] == {2, 3, 5, 6}
    assert nbrs[4].isdisjoint({0, 1})


def exact_m4_h7_mis(edges_h7: np.ndarray, w_norm: np.ndarray, m2_best_supp: list[int] | None = None) -> tuple[float, list[int], bool]:
    """Solve m=4 weighted MIS on H_7^4 (2401 verts) using maximal-clique constraints of H_7!"""
    clqs = c35_w.enumerate_maximal_cliques(edges_h7)
    n_clq = len(clqs)
    # H_7 has 6 maximal cliques? Let's assert n_clq^4 <= 2500!
    assert n_clq ** 4 <= 4096, f"Too many cliques: {n_clq}"
    w4 = np.outer(np.outer(w_norm, w_norm).reshape(-1), np.outer(w_norm, w_norm).reshape(-1)).reshape(-1)
    N = 2401
    strides = [343, 49, 7, 1]
    rows = []
    for ct in itertools.product(clqs, repeat=4):
        row = np.zeros(N)
        for vt in itertools.product(*ct):
            row[vt[0] * 343 + vt[1] * 49 + vt[2] * 7 + vt[3]] = 1.0
        rows.append(row)
    A = np.array(rows)
    res = milp(
        c=-w4,
        integrality=np.ones(N),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, -np.inf, np.ones(len(rows))),
        options={"time_limit": 45.0},
    )
    assert res.x is not None
    sel = np.where(np.round(res.x) > 0.5)[0].tolist()
    # Explicitly verify 0 edges in H_7^4!
    coords = np.array([(i // 343, (i // 49) % 7, (i // 7) % 7, i % 7) for i in sel], dtype=int)
    for a in range(len(coords)):
        for b in range(a + 1, len(coords)):
            is_edge = True
            for r in range(4):
                if coords[a, r] != coords[b, r] and not edges_h7[coords[a, r], coords[b, r]]:
                    is_edge = False
                    break
            assert not is_edge, "Found edge in H_7^4 IS!"
    return float(-res.fun), sel, bool(res.success)


def optimize_2step_self_substitution(sep: np.ndarray, edges_h7: np.ndarray, w_norm: np.ndarray, d_base: int, log_wmax: float) -> dict:
    """Given H_7 realization w_norm (length 7) at block dimension d_base, search/solve for
    a NEW 7-letter realization inside H_7^{box 2} (49 slots, or H_7 x H_7^sigma!):
      Partition subset of 49 pairs into 7 disjoint sets P_B, P_N, P_A, P_D, P_O, P_H, P_V
      such that pairs in P_L form an IS of H_7^2 AND for every sep(L1, L2)=True, P_{L1} is separated from P_{L2}!
    Wait: since we have 49 pairs, building an exact binary MILP choosing (x_{p, L})?
    Wait: 49*7 = 343 binary variables! Can we maximize total weighted capacity / check self-substitution on H_7^2?!
    Wait: how do we maximize asymptotic rate of the new 7-letter realization?
    Notice in H_7: B, N, A, D, O, H, V weights combine via the EXACT bilinear/quadratic Wave25 objective:
      At m -> inf, max IS in H_7^2 of weights W' is linear in W' for any FIXED 2-letter IS S subset H_7^2!
    Even better: maximize exact linear surrogate `w_proxy . W'` where `w_proxy` is the Lovasz dual primal marginal (or exact C2-optimal linear combination matching Wave25: wait — in Wave25, `B^2, B*N, N*A, ...` — pick the dual LP marginal of `theta(H_7, w_norm)`!).
    Wait: by convex duality, the Lovasz SDP optimal matrix X* for (H_7, w) gives weights proportional to `sqrt(w)`... actually even simpler:
    Take the exact sensitivity gradient `d log theta(H_7, w) / d log w_L` (from optimal SDP `X_ii / w_i`? Yes! In `max <sqrt(w)sqrt(w)^T, X>`, derivative wrt `w_L` at optimum is `sum_j sqrt(w_j/w_L) X_{Lj}` -> proportional to `sqrt(w_L)` or dual optimal clique-weights!)!
    Even cleaner: test BOTH (a) maximizing `theta_tangent . W'` directly via MILP (343 binary vars, 45s limit!) where `theta_tangent` is the exact subgradient of `theta(H_7, w_norm)` wrt `w`, AND check the resulting exact `theta(H_7, W')` and `m=2` rate of `W'`!!
    """
    # Compute subgradient g_L = d theta(H_7, w_norm) / d w_L using finite difference (0.01s on 7x7 SDP!)
    base_sdp = c35_w.weighted_lovasz_and_schrijver(edges_h7, w_norm, do_schrijver=False)["theta_w_norm"]
    grad_w = np.zeros(7)
    eps = 1e-4
    for L in range(7):
        wp = w_norm.copy(); wp[L] += eps
        tp = c35_w.weighted_lovasz_and_schrijver(edges_h7, wp, do_schrijver=False)["theta_w_norm"]
        grad_w[L] = max(0.0, (tp - base_sdp) / eps)
    # Normalize grad_w
    if np.sum(grad_w) <= 0:
        grad_w = np.ones(7)
    grad_w = grad_w / np.max(grad_w)

    # Also test twisted product H_7 x H_7^sigma vs H_7 x H_7!
    letters, _, _, sigma_perm = c35_w.build_letter_system()
    results_sub = {}
    for twist_name, wR in [("H7xH7", w_norm), ("H7xH7sig", w_norm[sigma_perm])]:
        pair_w = np.outer(w_norm, wR).reshape(49)
        # Pairwise conflict between 49 pairs (i1, j1) and (i2, j2) in H_7^2:
        # edge_49[p, q] = True iff p==q? (keep diag False) or edges_h7^2[p, q] is True!
        edge_49 = np.zeros((49, 49), dtype=bool)
        for p in range(49):
            a1, b1 = p // 7, p % 7
            for q in range(p + 1, 49):
                a2, b2 = q // 7, q % 7
                e1 = (a1 == a2) or edges_h7[a1, a2]
                e2 = (b1 == b2) or edges_h7[b1, b2]
                if e1 and e2:
                    edge_49[p, q] = True
                    edge_49[q, p] = True

        # MILP variables: x[p, L] in {0, 1} for p in 0..48, L in 0..6 (343 binary vars).
        # Constraints:
        # 1) sum_L x[p, L] <= 1 (each pair assigned to at most 1 letter)
        # 2) For every (p < q) with edge_49[p, q] == True, and EVERY (L1, L2) with NOT sep[L1, L2] (including L1 == L2!):
        #    Actually compactly: for each edge (p, q) and each L1:
        #    x[p, L1] + sum_{L2 : not sep[L1, L2]} x[q, L2] <= 1! (VALID since sum_L x[q, L] <= 1!)
        # 3) Symmetry A<->D, H<->V? Keep unrestricted to allow full generality!
        rows = []
        n_v = 49 * 7
        for p in range(49):
            r = np.zeros(n_v)
            r[p * 7 : (p + 1) * 7] = 1.0
            rows.append(r)
        # Enforce x[p, L] + x[p, ...] <= 1 is done; now edge constraints:
        # Whenever (p, q) is an edge in H_7^2, they CANNOT be assigned to (L1, L2) if L1 == L2 or sep[L1, L2] == True!
        ei, ej = np.where(np.triu(edge_49, 1))
        for p, q in zip(ei, ej):
            for L1 in range(7):
                r = np.zeros(n_v)
                r[p * 7 + L1] = 1.0
                for L2 in range(7):
                    if L1 == L2 or sep[L1, L2]:
                        r[q * 7 + L2] = 1.0
                rows.append(r)
        A_sub = np.array(rows)
        obj_c = np.zeros(n_v)
        for p in range(49):
            for L in range(7):
                obj_c[p * 7 + L] = -pair_w[p] * grad_w[L]
        res = milp(
            c=obj_c,
            integrality=np.ones(n_v),
            bounds=Bounds(0, 1),
            constraints=LinearConstraint(A_sub, -np.inf, np.ones(len(rows))),
            options={"time_limit": 20.0},
        )
        assert res.x is not None
        x_sol = np.round(res.x).astype(int).reshape(49, 7)
        parts = [np.where(x_sol[:, L] == 1)[0].tolist() for L in range(7)]
        # Verify ALL pairwise separations & intra-part independence!
        for L1 in range(7):
            for p1 in parts[L1]:
                for p2 in parts[L1]:
                    if p1 < p2:
                        assert not edge_49[p1, p2], f"Intra-part conflict in {L1}"
            for L2 in range(L1 + 1, 7):
                if sep[L1, L2]:
                    for p1 in parts[L1]:
                        for p2 in parts[L2]:
                            assert not edge_49[p1, p2], f"Cross-part sep violation ({L1},{L2})"

        W_new = np.array([float(np.sum(pair_w[parts[L]])) for L in range(7)])
        wnew_max = float(np.max(W_new))
        W_new_norm = W_new / wnew_max if wnew_max > 0 else W_new
        # Evaluate m=1, m=2, and theta_UB of new 2-block realization W_new (block length = 2*d_base)!
        sdp_new = c35_w.weighted_lovasz_and_schrijver(edges_h7, W_new_norm, do_schrijver=False)["theta_w_norm"]
        m1_new = c35_w.exact_weighted_mis_power([edges_h7], [W_new_norm])
        m2_new = c35_w.exact_weighted_mis_power([edges_h7, edges_h7], [W_new_norm, W_new_norm])
        # Exact rate recovery: W_new was normalized by w_max^2? Wait: pair_w used w_norm * w_norm, so unnormalized W_new = W_new * w_max^2!
        log_mult = 2.0 * log_wmax + math.log(wnew_max)
        r_th_new = c35_w.rate_from_log(sdp_new, log_mult, 2 * d_base)
        r_m1_new = c35_w.rate_from_log(m1_new, log_mult, 2 * d_base)
        r_m2_new = c35_w.rate_from_log(m2_new, 2.0 * log_mult, 4 * d_base)
        results_sub[twist_name] = {
            "milp_status": int(res.status),
            "part_sizes": [len(pt) for pt in parts],
            "rate_m1_new": r_m1_new,
            "rate_m2_new": r_m2_new,
            "rate_theta_ub_new": r_th_new,
        }
    return results_sub


def main():
    t0 = time.time()
    letters, sep, edges_h7, sigma_perm = c35_w.build_letter_system()
    verify_simplicial_dominance(edges_h7, sep)

    h6_idx = [0, 1, 2, 3, 5, 6]
    edges_h6 = edges_h7[np.ix_(h6_idx, h6_idx)]
    c5_idx = [0, 2, 3, 5, 6]  # B, A, D, H, V
    edges_c5 = edges_h7[np.ix_(c5_idx, c5_idx)]
    assert np.sum(edges_c5) == 10  # 5 undirected edges -> C_5

    all_res = {}
    for name, d, w_ints in get_five_realizations():
        w_max = max(w_ints)
        log_wmax = math.log(w_max)
        scale_18 = 10 ** 18
        w_norm = np.array([((wi * scale_18) // w_max) / float(scale_18) for wi in w_ints], dtype=float)
        w_sigma = w_norm[sigma_perm]

        sdp_h7 = c35_w.weighted_lovasz_and_schrijver(edges_h7, w_norm, do_schrijver=True)
        sdp_h6 = c35_w.weighted_lovasz_and_schrijver(edges_h6, w_norm[h6_idx], do_schrijver=False)
        sdp_c5 = c35_w.weighted_lovasz_and_schrijver(edges_c5, w_norm[c5_idx], do_schrijver=False)

        m1 = c35_w.exact_weighted_mis_power([edges_h7], [w_norm])
        m2 = c35_w.exact_weighted_mis_power([edges_h7, edges_h7], [w_norm, w_norm])
        m3 = c35_w.exact_weighted_mis_power([edges_h7] * 3, [w_norm] * 3)
        m4_val, _, m4_opt = exact_m4_h7_mis(edges_h7, w_norm)

        r_th_h7 = c35_w.rate_from_log(sdp_h7["theta_w_norm"], log_wmax, d)
        r_th_h6 = c35_w.rate_from_log(sdp_h6["theta_w_norm"], log_wmax, d)
        r_th_c5 = c35_w.rate_from_log(sdp_c5["theta_w_norm"], log_wmax, d)
        r_m1 = c35_w.rate_from_log(m1, log_wmax, d)
        r_m2 = c35_w.rate_from_log(m2, 2.0 * log_wmax, 2 * d)
        r_m3 = c35_w.rate_from_log(m3, 3.0 * log_wmax, 3 * d)
        r_m4 = c35_w.rate_from_log(m4_val, 4.0 * log_wmax, 4 * d)

        if name == "R165_w25":
            assert abs(r_m2 - WAV25) < 1e-12, f"R165 m2 mismatch: {r_m2} vs {WAV25}"

        # Run 2-step self-substitution on baseR5, R10A, R15_JJ_w2b, R60_B_w2b!
        sub_res = optimize_2step_self_substitution(sep, edges_h7, w_norm, d, log_wmax) if d <= 60 else None

        print(
            f"[{name:10s} d={d:3d}] m1={r_m1:.8f} m2={r_m2:.8f} m3={r_m3:.8f} m4={r_m4:.8f}(opt={m4_opt}) | "
            f"th_H7={r_th_h7:.8f} th_H6={r_th_h6:.8f} th_C5={r_th_c5:.8f}"
        )
        if sub_res:
            for tn, sr in sub_res.items():
                print(
                    f"   self-subst[{tn:8s}] parts={sr['part_sizes']} m1_new={sr['rate_m1_new']:.8f} "
                    f"m2_new={sr['rate_m2_new']:.8f} th_new={sr['rate_theta_ub_new']:.8f}"
                )

        all_res[name] = {
            "d": d,
            "rate_m1": r_m1,
            "rate_m2": r_m2,
            "rate_m3": r_m3,
            "rate_m4": r_m4,
            "m4_optimal": m4_opt,
            "rate_theta_H7": r_th_h7,
            "rate_theta_H6": r_th_h6,
            "rate_theta_C5": r_th_c5,
            "self_substitution_2step": sub_res,
            "beats_wave25": bool(
                max(
                    r_m1, r_m2, r_m3, r_m4,
                    max((v["rate_m2_new"] for v in sub_res.values()), default=0.0) if sub_res else 0.0,
                ) > WAV25 + 1e-12
            ),
        }

    out = {
        "cycle": 36,
        "track": "Option 2 Track 2A — Exact H_7 Weighted Capacity & Self-Substitution",
        "elapsed_s": time.time() - t0,
        "wave25_baseline": WAV25,
        "simplicial_dominance_verified": True,
        "realizations": all_res,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    p = OUT_DIR / "option2_h7_asymptotic_capacity_results.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"Saved {p} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
