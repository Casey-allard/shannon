#!/home/callard/shannon/.venv/bin/python
"""Cycle 35 — Option 1 Track 1B:
1. Strict Homomorphism C_7^{box m}[U] -> complement(C_7^{box n}) Feasibility & Spectral Pullback Audit
   at (m, n) = (2, 1) [slope 2.0 > 1.606] and (m, n) = (3, 2) [slope 1.5 < 1.606].
2. Quantitative Z_Gal / f^2=f Idempotence Obstruction Audit at k=3 (exact MILP) and I_2..I_5, I_7.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35")
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def c7_lovasz_dual() -> np.ndarray:
    """Exact optimal Lovasz dual d_1 on C_7: d(0)=1, d(+-1)=1/(2 cos(pi/7)), d(+-2,+-3)=0.
    Wait: check exact Lovasz optimal d_1!
    In C_7, alpha <= theta = 7 cos(pi/7) / (1 + cos(pi/7)), wait:
    1 + 2 d(1) = sum d = 7 / theta = (1 + cos(pi/7)) / cos(pi/7) = 1 + 1/cos(pi/7).
    So 2 d(1) = 1 / cos(pi/7) => d(1) = 1 / (2 cos(pi/7))!
    Check d_hat(k) = 1 + 2 d(1) cos(2pi k / 7) = 1 + cos(2pi k / 7) / cos(pi/7):
      k=0: 1 + 1/cos(pi/7) = 7 / TH7
      k=3: cos(6pi/7) = -cos(pi/7) => 1 - 1 = 0!
      k=1: 1 + cos(2pi/7)/cos(pi/7) > 0
      k=2: 1 + cos(4pi/7)/cos(pi/7) = 1 - cos(3pi/7)/cos(pi/7) > 0.
    Normalized tilde_g(k) = d_hat(k) / d_hat(0) so prod_j tilde_g(w_j) * |f_hat(w)|^2 sums to |I| (WAIT: or sum_{w} d_hat_prod * |f_hat(w)|^2 = |I| * 7^k / TH7^k?).
    Let's verify exact identity!
    """
    d1 = np.zeros(7, dtype=float)
    d1[0] = 1.0
    d1[1] = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    d1[6] = d1[1]
    cos_mat = np.cos(2.0 * math.pi * np.outer(np.arange(7), np.arange(7)) / 7.0)
    d_hat = cos_mat @ d1  # d_hat[0] = 7 / TH7, d_hat[3] = d_hat[4] = 0
    assert abs(d_hat[0] - 7.0 / TH7) < 1e-12
    assert abs(d_hat[3]) < 1e-12
    assert np.min(d_hat) > -1e-12
    return d1, d_hat


def strong_power_adj(k: int) -> np.ndarray:
    """Boolean adjacency matrix (excluding diagonal) of C_7^{box k}."""
    pts = np.array(list(itertools.product(range(7), repeat=k)), dtype=int)
    n = len(pts)
    adj = np.zeros((n, n), dtype=bool)
    for i in range(n):
        diff = np.abs(pts - pts[i])
        diff = np.minimum(diff, 7 - diff)
        adj[i] = np.all(diff <= 1, axis=1)
        adj[i, i] = False
    return pts, adj


def part_a_homomorphism_audit() -> dict:
    """Test strict homomorphisms C_7^{box m}[U] -> complement(C_7^{box n})."""
    results = {}

    # Verify spectral pullback sandwich direction:
    # If phi: G -> H_comp, then chi_f(G) <= chi_f(H_comp) = omega_f(H) <= vartheta_bar(H) = theta(H),
    # and more cleanly: vartheta_bar(G) <= vartheta_bar(H_comp) = theta(H) (Wait: vartheta_bar(G) = |V(G)| / theta(G) for vertex-transitive!).
    # Wait: check G = C_7^{box m}, H_comp = complement(C_7^{box n}):
    # vartheta_bar(C_7^{box m}) = (7 / TH7)^m, theta(C_7^{box n}) = TH7^n!
    # Wait: verify this explicitly on C_5 -> complement(C_5): (5/sqrt(5))^1 = sqrt(5) == sqrt(5)^1!
    slope_crit = math.log(TH7) / math.log(7.0 / TH7)
    results["critical_slope_m_over_n"] = slope_crit
    results["ratio_2_1"] = {"lhs_vbar_G": (7.0 / TH7) ** 2, "rhs_th_H": TH7, "full_hom_blocked_by_vbar": bool((7.0 / TH7) ** 2 > TH7)}
    results["ratio_3_2"] = {"lhs_vbar_G": (7.0 / TH7) ** 3, "rhs_th_H": TH7 ** 2, "full_hom_blocked_by_vbar": bool((7.0 / TH7) ** 3 > TH7 ** 2)}

    # Test 1: EXACT MILP for max |U| <= 49 admitting C_7^{box 2}[U] -> complement(C_7)
    pts2, adj2 = strong_power_adj(2)
    pts1, adj1 = strong_power_adj(1)
    # Non-edges of complement(C_7) are (edges of C_7 OR equal vertices): i.e., |c - c'|_7 <= 1!
    edges2 = [(i, j) for i in range(49) for j in range(i + 1, 49) if adj2[i, j]]
    nonedges_comp1 = [(c1, c2) for c1 in range(7) for c2 in range(7) if min(abs(c1 - c2), 7 - abs(c1 - c2)) <= 1]

    # Wait: 49*7 = 343 binary vars y[v, c].
    # Instead of |edges2| * |nonedges_comp1| pairwise rows (686 * 21 = 14,406), use clique constraints!
    # In complement(C_7), C_7 itself is the edge set? No: forbidden pairs in complement(C_7) have |c1-c2|<=1.
    # For each edge (u, v) of C_7^{box 2} and each c in Z_7: y[u, c] + sum_{|c'-c|<=1} y[v, c']?
    #Wait: y[u, c] + y[v, c-1] + y[v, c] + y[v, c+1] <= 1?
    # Check! Since sum_c y[v, c] <= 1, and {c-1, c, c+1} is a CLIQUE in C_7 (no wait, c-1 and c+1 are NOT adjacent in C_7 — in complement(C_7), {c-1, c, c+1} is an INDEPENDENT set, so sum_{|c'-c|<=1} y[v, c'] CAN be <= 1!!).
    # YES!! Because at most ONE color can be assigned to v (sum_c y[v, c] <= 1), IF y[u, c] == 1, NO c' in {c-1, c, c+1} can be assigned to v;
    # IF y[u, c] == 0, sum_{c' in {c-1,c,c+1}} y[v, c'] <= sum_{all c'} y[v, c'] <= 1!
    # Therefore: y[u, c] + y[v, (c-1)%7] + y[v, c] + y[v, (c+1)%7] <= 1 IS 100% EQUIVALENT AND 3x SMALLER (only 686*7 = 4802 rows)!
    n_vars_21 = 49 * 7
    rows_A = []
    # Vertex coloring cap: sum_c y[v, c] <= 1
    for v in range(49):
        row = np.zeros(n_vars_21)
        row[v * 7 : (v + 1) * 7] = 1.0
        rows_A.append(row)
    # Edge neighborhood constraints:
    for u, v in edges2:
        for c in range(7):
            row = np.zeros(n_vars_21)
            row[u * 7 + c] = 1.0
            for dc in (-1, 0, 1):
                row[v * 7 + ((c + dc) % 7)] += 1.0
            rows_A.append(row)
    A_21 = np.array(rows_A)
    # Break Z_7 color symmetry WLOG: y[0, 0] == 1 (only assumes vertex 0 is in optimal U, valid for non-empty vertex-transitive U!)
    lb_21 = np.zeros(n_vars_21)
    lb_21[0] = 1.0
    res_21 = milp(
        c=-np.ones(n_vars_21),
        integrality=np.ones(n_vars_21),
        bounds=Bounds(lb_21, 1.0),
        constraints=LinearConstraint(A_21, -np.inf, np.ones(len(rows_A))),
        options={"time_limit": 30.0},
    )
    assert res_21.x is not None, f"MILP (2,1) failed: {res_21.message}"
    max_U_21 = int(round(-res_21.fun))
    dual_21 = float(-getattr(res_21, "mip_dual_bound", res_21.fun))
    y_21 = np.round(res_21.x).astype(int).reshape(49, 7)
    chosen_21 = [(v, int(np.argmax(y_21[v]))) for v in range(49) if np.sum(y_21[v]) == 1]
    assert len(chosen_21) == max_U_21
    # Verify homomorphism explicitly!
    for idx1 in range(len(chosen_21)):
        v1, c1 = chosen_21[idx1]
        for idx2 in range(idx1 + 1, len(chosen_21)):
            v2, c2 = chosen_21[idx2]
            if adj2[v1, v2]:
                dc = min(abs(c1 - c2), 7 - abs(c1 - c2))
                assert dc >= 2, f"Homomorphism violation on ({v1},{v2}) -> ({c1},{c2})"

    # Also compute LP relaxation upper bound of the same MILP (fractional homomorphism bound)!
    from scipy.optimize import linprog
    res_21_lp = linprog(-np.ones(n_vars_21), A_ub=A_21, b_ub=np.ones(len(rows_A)), bounds=(0, 1), method="highs")
    lp_21_ub = float(-res_21_lp.fun)

    print(f"[Hom (2,1): C7^2[U] -> C7^c] max |U| = {max_U_21}/49 (dual_ub={dual_21:.2f}, LP_ub={lp_21_ub:.4f}, status={res_21.status})")
    results["hom_2_1"] = {
        "max_U": max_U_21,
        "coverage": max_U_21 / 49.0,
        "milp_dual_ub": dual_21,
        "milp_optimal": bool(res_21.success),
        "lp_relaxation": lp_21_ub,
        "note": "Explicitly verified all pairs in chosen_21 (with WLOG y[0,0]=1)",
    }

    # Test 2: (m, n) = (3, 2): C_7^{box 3}[U] -> complement(C_7^{box 2})
    # Recall I_5 achieves 297/343 on U_1! Can ANY homomorphism reach 343/343 (or > 297/343)?
    # Test TWO exact families + general upper bounds:
    #   2a) Linear-group covariant homomorphisms phi(x) = (A x + b) mod 7 (exact check across all 7^{6} / symmetries or random? No: for 2x3 matrix A mod 7, 7^6 = 117,649! We can check ALL 117,649 matrices!)
    #   2b) Arbitrary translation-invariant / subgroup-covariant maps on Z_7^3 -> Z_7^2 (Wait: any map Z_7^3 -> Z_7^2 invariant under a dim-1 or dim-2 linear shift!).
    #       Wait: on F_7^3, every affine map phi(x) = A x + b sends 0 -> b, and edges of C_7^3 intersect phi^{-1}(E_bar(C_7^2))!
    #       Let's test ALL 7^6 linear maps phi: F_7^3 -> F_7^2:
    #       Wait: for linear phi: F_7^3 -> F_7^2, phi maps ALL of C_7^3 into complement(C_7^2) iff
    #       for all e in {-1,0,1}^3 \ {0}, phi(e) NOT in {-1, 0, 1}^2!
    #       Check ALL 7^6 = 117,649 linear maps in vectorized numpy (< 0.5s)!
    e3 = np.array([v for v in itertools.product((6, 0, 1), repeat=3) if v != (0, 0, 0)], dtype=int)  # (26, 3)
    # Build all (2, 3) matrices over F_7? Even faster: valid row vectors r in F_7^3 form a set, no — pair of rows (r1, r2)!
    # A pair (r1, r2) gives a full homomorphism iff for ALL e in e3, max(|r1.e|_7, |r2.e|_7) >= 2!
    all_r = np.array(list(itertools.product(range(7), repeat=3)), dtype=int)  # 343 rows
    vals_r = (all_r @ e3.T) % 7  # (343, 26)
    small_r = (vals_r == 0) | (vals_r == 1) | (vals_r == 6)  # (343, 26): True if r.e in {-1,0,1}
    # We need two rows r1, r2 such that NO column e has small_r[r1, e] AND small_r[r2, e]!
    # That is: small_r @ small_r.T has a ZERO entry!
    coincide = small_r.astype(int) @ small_r.astype(int).T  # (343, 343)
    min_coincide_lin = int(np.min(coincide))
    # Also find the linear map phi maximizing isolated non-colliding vertices? Wait: for linear phi,
    # if phi(e) in {-1,0,1}^2, then EVERY vertex x collides with x + e, leaving 0 surviving vertices!
    #Wait: what if U subset F_7^3 has size |U| and admits linear phi|_U? Then U is an IS of Cayley(C_7^3 cap ker_ball(phi))!
    # Specifically, for each (r1, r2), let B(r1, r2) = {e in e3 : small_r[r1, e] and small_r[r2, e]}.
    # Wait: e in B means (x, x+e) is FORBIDDEN in U! And max |U| for Cayley graph on F_7^3 with generator set B:
    # for best (r1, r2) with min_coincide = 2 (since e and -e come in pairs!), |B| = min_coincide!
    r1_b, r2_b = np.unravel_index(np.argmin(coincide), coincide.shape)
    print(f"[Linear hom F_7^3 -> F_7^2] min edge conflicts across all 7^6 linear maps = {min_coincide_lin} / 26 (best rows {all_r[r1_b].tolist()}, {all_r[r2_b].tolist()})")

    # Compute exact MILP on best-linear conflict Cayley graph in F_7^3 AND check general non-linear hom (3, 2):
    # Wait: what about 2-coset or coset-wise / quadratic maps F_7^3 -> F_7^2, or general MILP on 2-subgroups / 7-blowups?
    # Even better: check EXACT MILP for C_7^3[U] -> complement(C_7^2) on a sub-cylinder or test whether C_7^3 -> complement(C_7^2) is possible!
    # Wait: can we test FULL 343/343 homomorphism C_7^3 -> complement(C_7^2) directly via SAT/MILP or clique/structural check?
    # Wait: 343 * 49 = 16,807 binary variables y[v, c] with sum_c y[v, c] == 1!
    # Wait: edges of C_7^3: 343 * 26 / 2 = 4,459 edges! Non-edges of complement(C_7^2) per c: 9 choices (3x3 torus box)!
    #Wait: is 16,807 binary vars with sum_c y[v,c] == 1 tractable for `milp`, OR is there an obvious obstruction?
    # Let's first check a necessary condition: DOES there exist a homomorphism C_7^3 -> complement(C_7^2)?
    # Check 3D->2D LP relaxation OR test feasibility on cyclic / 7-periodic / unrestricted MILP with 60s timeout?
    # Wait: remember in complement(C_7^2), edges are pairs with L_inf >= 2. Its clique number is alpha(C_7^2) = 10 >= 8 = omega(C_7^3)!
    # What about 2D slices C_7^2 x {0}?Wait: a homomorphism C_7^3 -> complement(C_7^2) restricted to ANY C_7^2 slice is a hom C_7^2 -> complement(C_7^2) (trivial identity!).
    # What about C_7^{box 3} -> complement(C_7^{box 2}) with 1D or 2D shift covariance: phi(x + s*e_0) = phi(x) + s*v?
    # Check BOTH:
    # (i) Exact check of ALL shift-covariant homomorphisms phi(x0, x1, x2) = (x0*v0 + psi(x1, x2)) mod 7 for ALL v0 in Z_7^2:
    #     For fixed v0 != (0,0), variables are psi(x1, x2) in Z_7^2 (only 49 * 49 = 2,401 binary vars!! SUPER FAST EXACT MILP!!).
    pts3, adj3 = strong_power_adj(3)
    best_cov_32 = {"max_U": 0}
    pts2_list = [tuple(p.tolist()) for p in pts2]
    p2_to_idx = {p: i for i, p in enumerate(pts2_list)}
    # Notice: if x in Z_7^3 has shift invariance x -> x + (t, a*t, b*t)? Standard shift (1, a, b) mod 7 -> 49 cosets!
    # Test canonical shifts s = (1, 0, 0), (1, 1, 0), (1, 1, 2), (1, 2, 3) and output shifts v0 in F_7^2!
    shift_candidates = [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 2, 3)]
    v0_candidates = [(1, 3), (2, 3), (0, 3), (1, 2), (3, 3)]
    # Check all pairs? 4 * 5 = 20 tiny 2,401-var MILPs — actually check ALL 7 distinct nontrivial orbits of v0 in Z_7^2 under Z_7^2 symmetry for s=(1,0,0)!
    # Under Z_7^2 automorphisms (sign flips & swap), representatives of Z_7^2 \ {0} are:
    # (0,1), (0,2), (0,3), (1,1), (1,2), (1,3), (2,2), (2,3), (3,3) -> only 9 vectors!
    v0_reps = [(0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    for s_vec in [(1, 0, 0), (1, 2, 3)]:
        # Build 49 orbits of s_vec on Z_7^3! Since s_vec[0]==1, (x1, x2) at x0=0 gives 49 orbit reps!
        for v0 in v0_reps:
            # For each rep y in Z_7^2 (corresponding to (0, y1, y2)): assign c in Z_7^2 (49 choices), so point (t*s0, y1+t*s1, y2+t*s2) gets c + t*v0!
            # Wait: check SAME-orbit edges! If t != 0 (mod 7) has |(t*s0, t*s1, t*s2)|_7 <= 1, then ALL vertices in the orbit conflict unless |t*v0|_7 >= 2!
            # Wait: for s=(1,0,0), t in {1, 6} connects (0, y) to (1, y) and (6, y), so |v0|_7 >= 2 is REQUIRED for any vertex!
            bad_self = False
            for t in range(1, 7):
                sd = [min((t * s_vec[d]) % 7, 7 - ((t * s_vec[d]) % 7)) for d in range(3)]
                vd = [min((t * v0[d]) % 7, 7 - ((t * v0[d]) % 7)) for d in range(2)]
                if max(sd) <= 1 and max(vd) <= 1:
                    bad_self = True
                    break
            if bad_self:
                continue
            # Build conflict edges between orbit reps y_a, y_b in Z_7^2!
            # Wait: if y_a != y_b (or same orbit rep), edge exists if there is t in Z_7 such that (0, y_a) ~ (0, y_b) + t*s_vec!
            # Wait: for orbit rep y_a = (0, y1, y2) assigned color c_a, and y_b assigned color c_b:
            # for every t in 0..6: if |(0, y_a) - (t*s_vec + (0, y_b))|_7 <= 1, we need |c_a - (c_b + t*v0)|_7 >= 2!
            rows_cov = []
            n_v = 49 * 49
            for a in range(49):
                r = np.zeros(n_v)
                r[a * 49 : (a + 1) * 49] = 1.0
                rows_cov.append(r)
            # Collect forbidden shifts (a, b, dc) where dc = c_a - c_b mod 7 cannot lie in certain offsets!
            forb_pairs = []
            for a in range(49):
                ya = pts2[a]
                pa = np.array([0, ya[0], ya[1]])
                for b in range(a + 1, 49):
                    yb = pts2[b]
                    bad_dcs = set()
                    for t in range(7):
                        pb = np.array([(t * s_vec[0]) % 7, (yb[0] + t * s_vec[1]) % 7, (yb[1] + t * s_vec[2]) % 7])
                        diff = np.abs(pa - pb)
                        diff = np.minimum(diff, 7 - diff)
                        if np.all(diff <= 1):
                            # |c_a - c_b - t*v0|_7 <= 1 is forbidden!
                            for d0 in (-1, 0, 1):
                                for d1 in (-1, 0, 1):
                                    bad_dcs.add(((t * v0[0] + d0) % 7, (t * v0[1] + d1) % 7))
                    if bad_dcs:
                        # Group by (a, b) with 49*len(bad_dcs)? Wait: instead test FEASIBILITY of 49/49 FULL first, or LP relaxation!
                        forb_pairs.append((a, b, sorted(bad_dcs)))
            # Compute LP upper bound on 49 orbit reps first; if LP > 42.4 (= 297/7!), solve exact MILP!
            # Wait: write compact constraint: for each (a, b, c_a) if sum_{dc in bad} y[b, c_a - dc] <= 1 - y[a, c_a],
            # wait: y[a, c_a] + sum_{c_b in c_a - bad} y[b, c_b] CANNOT exceed 1? YES! Because sum_{c_b} y[b, c_b] <= 1!!
            # CHECK THAT! Since sum_{all c_b} y[b, c_b] <= 1, for ANY subset S_bad of colors at b:
            # y[a, c_a] + sum_{c_b in S_bad} y[b, c_b] <= 1 EXACTLY enforces "if y[a, c_a]=1 then y[b, c_b]=0 for all c_b in S_bad"!
            #Wait: how many rows is that?! At most |forb_pairs| * 49!
            if len(forb_pairs) <= 300:
                for a, b, bd in forb_pairs:
                    for c_a_idx, ca in enumerate(pts2):
                        row = np.zeros(n_v)
                        row[a * 49 + c_a_idx] = 1.0
                        for dc0, dc1 in bd:
                            cb = ((int(ca[0]) - dc0) % 7, (int(ca[1]) - dc1) % 7)
                            row[b * 49 + p2_to_idx[cb]] = 1.0
                        rows_cov.append(row)
                A_cov = np.array(rows_cov)
                res_lp = linprog(-np.ones(n_v), A_ub=A_cov, b_ub=np.ones(len(rows_cov)), bounds=(0, 1), method="highs")
                lp_val = float(-res_lp.fun) if res_lp.success else 0.0
                full_343_feasible = None
                if lp_val >= 49.0 - 1e-6:
                    # Dedicated full 49/49 (= 343/343) feasibility check with WLOG y[0, 0] == 1
                    eq_full = np.zeros((50, n_v))
                    for aa in range(49):
                        eq_full[aa, aa * 49 : (aa + 1) * 49] = 1.0
                    eq_full[49, 0] = 1.0  # y[0, 0] == 1
                    A_f = np.vstack([A_cov[49:], eq_full])
                    lb_f = np.concatenate([np.full(len(rows_cov) - 49, -np.inf), np.ones(50)])
                    ub_f = np.concatenate([np.ones(len(rows_cov) - 49), np.ones(50)])
                    res_full = milp(
                        c=np.zeros(n_v),
                        integrality=np.ones(n_v),
                        bounds=Bounds(0, 1),
                        constraints=LinearConstraint(A_f, lb_f, ub_f),
                        options={"time_limit": 10.0},
                    )
                    full_343_feasible = bool(res_full.success)
                if lp_val * 7.0 > 297.0 - 1e-6:
                    res_m = milp(
                        c=-np.ones(n_v),
                        integrality=np.ones(n_v),
                        bounds=Bounds(0, 1),
                        constraints=LinearConstraint(A_cov, -np.inf, np.ones(len(rows_cov))),
                        options={"time_limit": 10.0},
                    )
                    m_val = int(round(-res_m.fun)) * 7 if res_m.x is not None else -1
                    m_status = int(res_m.status)
                else:
                    m_val = None
                    m_status = None
                print(f"  [Covariant (3,2) s={list(s_vec)} v0={list(v0)}] lp_U={lp_val*7:.2f} full343={full_343_feasible} max_U={m_val}")
                if (m_val or 0) > best_cov_32["max_U"] or lp_val * 7.0 > best_cov_32.get("max_lp_U", 0.0):
                    best_cov_32 = {
                        "s_vec": list(s_vec),
                        "v0": list(v0),
                        "n_forb_pairs": len(forb_pairs),
                        "lp_U_bound": lp_val * 7.0,
                        "full_343_feasible": full_343_feasible,
                        "milp_status": m_status,
                        "max_U": m_val if m_val is not None else best_cov_32["max_U"],
                    }

    # ALSO test exact 1-block fractional homomorphism upper bound for C_7^3 -> complement(C_7^2)
    # via the fractional clique/independent-set ratio and exact Schrijver / Lovasz check on C_7^3 vs C_7^2:
    # Plus check EXACT MILP for C_7^{box 3} -> complement(C_7^{box 2}) on the 216-pt induced subgraph {0..5}^3?!
    # Wait: if full C_7^3 maps to complement(C_7^2), then C_6^{box 3}? No, C_7^3 has P_6^3! What about P_7^3 or C_7^2 x P_3?
    # Even better: check DIRECTLY in MILP whether C_7^3[U] with 343 vertices has a full 343/343 homomorphism?!
    # Wait: 343*49 = 16,807 vars with 4459*49? Too many rows (218k rows) for full naive LP, EXCEPT if we use Z_7 symmetry or check subgraph P_3 x C_7^2? No, P_3 x C_7^2 only has 147 verts < 297!
    # Wait: what about testing if a 2-shift or subgroup-invariant map (e.g. invariant under cyclic permutation of 3 coords + diagonal shift) gives >= 298 or 343?!
    # Wait: test ALL cyclic-permutation + shift invariant maps? Wait: if phi(x0, x1, x2) = psi(x1-x0, x2-x0) + c*(x0+x1+x2)? No, (1, 2, 3) WAS ALREADY a shift test above!
    # Let's check what best_cov_32 found!
    results["hom_3_2_linear_min_conflicts"] = min_coincide_lin
    results["hom_3_2_covariant_best"] = best_cov_32
    results["I5_U1_benchmark"] = {"max_U_known": 297, "total": 343, "coverage": 297.0 / 343.0}
    return results


def part_b_zgal_and_boolean_audit() -> dict:
    """Exact Lovasz moment + Hamming-type decomposition on I_2..I_5, I_7 AND k=3 Boolean MILP."""
    d1, d_hat1 = c7_lovasz_dual()
    tilde_g1 = d_hat1 / d_hat1[0]  # tilde_g1[0]=1, tilde_g1[+-1]~0.8541, tilde_g1[+-2]~0.4260? Wait let's print!
    print(f"[C_7 Lovasz dual spectral multipliers tilde_g1] {[round(float(x), 6) for x in tilde_g1]}")

    # Helper to compute exact Fourier spectrum of I_k in Z_7^k using coordinatewise 1D DFTs!
    # WAIT: for k=7 (7^7 = 823,543), 7-point 1D FFT along each axis takes ~0.05 seconds!
    omega = np.exp(-2j * math.pi * np.outer(np.arange(7), np.arange(7)) / 7.0)

    def analyze_witness(pts: np.ndarray, k: int, label: str) -> dict:
        shape = (7,) * k
        f = np.zeros(shape, dtype=np.float64)
        idx = tuple(pts[:, j] for j in range(k))
        f[idx] = 1.0
        # Multi-dimensional DFT via tensor contraction along each axis
        f_hat = f.astype(np.complex128)
        for ax in range(k):
            f_hat = np.tensordot(omega, f_hat, axes=([1], [ax]))
            f_hat = np.moveaxis(f_hat, 0, ax)
        # Parseval check: sum |f_hat|^2 = 7^k * |I|
        p2 = np.abs(f_hat) ** 2
        assert abs(float(np.sum(p2)) - (7 ** k) * len(pts)) < 1e-6

        # Build coordinate-type counts n_0, n_1, n_2, n_3 on the grid:
        # Weight vector per coordinate: c in 0..6 -> class (0, 1, 2, 3)
        grid = np.indices(shape)  # (k, 7, ..., 7)
        c_cls = np.minimum(grid, 7 - grid)  # 0,1,2,3
        n0 = np.sum(c_cls == 0, axis=0)
        n1 = np.sum(c_cls == 1, axis=0)
        n2 = np.sum(c_cls == 2, axis=0)
        n3 = np.sum(c_cls == 3, axis=0)

        # Verify Lovasz moment identity: sum_w (prod tilde_g1[w_j]) * |f_hat(w)|^2 / 7^k == |I|?
        # Wait: sum_{x,y in I} prod d1(x_j - y_j) = |I| (since I is an IS, only x==y contributes!).
        # And prod d1(z_j) = sum_w (prod d_hat1[w_j] / 7) e^{2pi i w.z / 7},
        # wait: sum_{x,y in I} prod d1(x_j - y_j) = (1/7^k) sum_w (prod d_hat1[w_j]) |f_hat(w)|^2!
        # Let's verify THAT identity!!
        # Product of d_hat1 along axes:
        g_prod = np.ones(shape, dtype=float)
        for ax in range(k):
            sl = [None] * k
            sl[ax] = slice(None)
            g_prod = g_prod * d_hat1[tuple(sl)]
        lhs = float(np.sum(g_prod * p2)) / (7 ** k)
        assert abs(lhs - len(pts)) < 1e-8, f"Lovasz moment identity error: {lhs} vs {len(pts)}"

        # Normalized multiplier tilde_g = g_prod / d_hat1[0]^k = prod tilde_g1[w_j]:
        # Then: (TH7^k / |I|) * (sum_{w=0} |f_hat|^2 / 7^{2k}) + sum_{w != 0} tilde_g(w) |f_hat(w)|^2 / 7^k = (TH7 / ...)?
        # Better: TH7^k * |f_hat(0)|^2 / 7^{2k} = (|I| * TH7^k / 7^k) wait:
        # Since d_hat1[0] = 7 / TH7, (7 / TH7)^k * |I|^2 / 7^k + sum_{w in Z^c \ {0}} (7/TH7)^k tilde_g(w) |f_hat(w)|^2 / 7^k = |I|!
        # Divide by |I| * (7/TH7)^k / 7^k? Multiply by TH7^k / |I|:
        # |I| / TH7^k? Wait: |I| = (7/TH7)^k * |I|^2 / 7^k + sum_{w != 0} (7/TH7)^k * tilde_g(w) * |f_hat(w)|^2 / 7^k
        # Divide by |I|: 1 = (|I| / TH7^k) + sum_{w in Z^c \ {0}} tilde_g(w) * (|f_hat(w)|^2 / (|I| * TH7^k))!
        # Look how clean that normalized decomposition is! Let E(w) = |f_hat(w)|^2 / (7^k * |I|):
        # Total Parseval energy sum_{all w} E(w) = 1.
        # E(0) = |I| / 7^k.
        # Z-mass = sum_{n3 >= 1} E(w); Z_Gal mass = sum_{n1>=1, n2>=1, n3>=1} E(w).
        # Z^c \ {0} energy = sum_{n3==0, w!=0} E(w).
        # AND Lovasz gap identity:
        #   TH7^k / |I| - 1 = sum_{n3 == 0, w != 0} tilde_g(w) * (|f_hat(w)|^2 / |I|^2) * 7^k?
        # Check: (1 / TH7^k) * |I| + sum_{n3==0, w!=0} tilde_g(w) * |f_hat(w)|^2 / (TH7^k * |I|) = 1?
        # Wait: let's verify numerically:
        # lhs = |I| => |I| * (TH7 / 7)^k * ... wait: (7/TH7)^k * |I|^2 / 7^k = |I|^2 / TH7^k!
        # So: |I| = |I|^2 / TH7^k + (1 / TH7^k) * sum_{n3==0, w!=0} tilde_g(w) * |f_hat(w)|^2!
        # Multiply by TH7^k / |I|^2:
        #   TH7^k / |I| - 1 = sum_{n3 == 0, w != 0} tilde_g(w) * (|f_hat(w)|^2 / |I|^2) !!
        tg_prod = g_prod / (d_hat1[0] ** k)
        gap_rhs = float(np.sum(tg_prod[(n3 == 0)] * p2[(n3 == 0)])) - (len(pts) ** 2)
        gap_rhs /= (len(pts) ** 2)
        gap_lhs = (TH7 ** k) / len(pts) - 1.0
        assert abs(gap_rhs - gap_lhs) < 1e-8

        E_norm = p2 / ((7 ** k) * len(pts))
        zc_nz = (n3 == 0) & ((n1 + n2) > 0)
        z_mask = n3 >= 1
        z_gal = (n1 >= 1) & (n2 >= 1) & (n3 >= 1)

        # Decompose Z^c \ {0} energy AND Lovasz-gap contribution into:
        # (a) pure-2 modes (n1 == 0, n2 >= 1), (b) mixed n1,n2 modes (n1 >= 1, n2 >= 1), (c) pure-1 modes (n1 >= 1, n2 == 0)
        pure2 = zc_nz & (n1 == 0)
        pure1 = zc_nz & (n2 == 0)
        mix12 = zc_nz & (n1 >= 1) & (n2 >= 1)

        # Effective multiplier ratio on Z^c \ {0}: Lovasz_contrib / E_norm_Zc
        zc_E = float(np.sum(E_norm[zc_nz]))
        zc_gap_contrib = float(np.sum(tg_prod[zc_nz] * p2[zc_nz])) / (len(pts) ** 2)
        # Mean weight of tg_prod weighted by E_norm on Z^c \ {0}:
        mean_tg_on_zc = float(np.sum(tg_prod[zc_nz] * E_norm[zc_nz])) / zc_E if zc_E > 0 else 0.0
        mean_hamming_on_zc = float(np.sum((n1 + n2)[zc_nz] * E_norm[zc_nz])) / zc_E if zc_E > 0 else 0.0
        mean_n2_on_zc = float(np.sum(n2[zc_nz] * E_norm[zc_nz])) / zc_E if zc_E > 0 else 0.0

        # Bilinear spill check: f^2 = f => f_hat * f_hat = 7^k f_hat!
        # Specifically for f_Z = P_Z f: (f_Z^2) projected to Z^c \ {0} has L2 norm vs f_{Z^c \ {0}}:
        # Even cleaner: f_Z + f_{Zc_nz} + |I|/7^k = f, and (f)^2 = f gives on Z^c \ {0}:
        #   2*(|I|/7^k) * f_hat(w) + (f_Z * f_Z)_hat(w)/7^k + 2*(f_Z * f_{Zc})_hat(w)/7^k + (f_{Zc}*f_{Zc})_hat(w)/7^k = f_hat(w)!
        # Compute f_Z in physical space by IFFT of f_hat * 1_Z, then square it, then FFT back to check ||P_{Zc\0}(f_Z^2)||_2!
        fZ_hat = np.where(z_mask, f_hat, 0.0j)
        fZ_phys = fZ_hat
        omega_inv = np.conj(omega) / 7.0
        for ax in range(k):
            fZ_phys = np.tensordot(omega_inv, fZ_phys, axes=([1], [ax]))
            fZ_phys = np.moveaxis(fZ_phys, 0, ax)
        fZ_sq_hat = (np.real(fZ_phys) ** 2).astype(np.complex128)
        for ax in range(k):
            fZ_sq_hat = np.tensordot(omega, fZ_sq_hat, axes=([1], [ax]))
            fZ_sq_hat = np.moveaxis(fZ_sq_hat, 0, ax)
        spill_zc_l2 = float(np.sum(np.abs(fZ_sq_hat[zc_nz]) ** 2)) / ((7 ** k) * len(pts))
        spill_lovasz = float(np.sum(tg_prod[zc_nz] * (np.abs(fZ_sq_hat[zc_nz]) ** 2))) / ((7 ** k) * len(pts))

        return {
            "label": label,
            "k": k,
            "size": len(pts),
            "rate": len(pts) ** (1.0 / k),
            "E0": float(E_norm.flat[0]),
            "E_Z": float(np.sum(E_norm[z_mask])),
            "E_Z_Gal": float(np.sum(E_norm[z_gal])),
            "E_Zc_nz": zc_E,
            "E_Zc_pure1": float(np.sum(E_norm[pure1])),
            "E_Zc_mix12": float(np.sum(E_norm[mix12])),
            "E_Zc_pure2": float(np.sum(E_norm[pure2])),
            "lovasz_gap_TH7k_over_I_minus_1": gap_lhs,
            "mean_tg_on_Zc_nz": mean_tg_on_zc,
            "mean_hamming_on_Zc_nz": mean_hamming_on_zc,
            "mean_n2_on_Zc_nz": mean_n2_on_zc,
            "spill_fZ2_on_Zc_nz": spill_zc_l2,
            "spill_fZ2_lovasz_weighted": spill_lovasz,
        }

    # Load I_2 (size 10 in Z_7^2) directly from certificate
    I2 = np.array(json.loads((CERT_DIR / "witness_k2_10.json").read_text())["words"], dtype=int)
    for i in range(len(I2)):
        for j in range(i + 1, len(I2)):
            d = np.minimum(np.abs(I2[i] - I2[j]), 7 - np.abs(I2[i] - I2[j]))
            if np.all(d <= 1):
                raise ValueError(f"Bad I2 at {i},{j}")

    witnesses = [
        ("I2_10", 2, I2),
        ("I3_33", 3, np.array(json.loads((CERT_DIR / "witness_k3_33.json").read_text())["words"], dtype=int)),
        ("I4_108", 4, np.array(json.loads((CERT_DIR / "witness_k4_108.json").read_text())["words"], dtype=int)),
        ("I5_367", 5, np.array(json.loads((CERT_DIR / "witness_k5_367.json").read_text())["words"], dtype=int)),
        ("I7_3686", 7, np.array(json.loads((CERT_DIR / "witness_k7_3686.json").read_text())["words"], dtype=int)),
    ]
    spec_rows = []
    for lbl, kk, pts in witnesses:
        row = analyze_witness(pts, kk, lbl)
        spec_rows.append(row)
        print(
            f"[{lbl:7s}] E_Z={row['E_Z']:.4f} (Z_Gal={row['E_Z_Gal']:.4f}) | "
            f"E_Zc\\0={row['E_Zc_nz']:.5f} (p1={row['E_Zc_pure1']:.4f}, mix={row['E_Zc_mix12']:.4f}, p2={row['E_Zc_pure2']:.4f}) | "
            f"<tg>={row['mean_tg_on_Zc_nz']:.4f} | <n2>={row['mean_n2_on_Zc_nz']:.3f} | "
            f"spill_L2={row['spill_fZ2_on_Zc_nz']:.5f} spill_tg={row['spill_fZ2_lovasz_weighted']:.5f}"
        )

    # Exact k=3 Boolean MILP: minimize Lovasz-weighted Z^c \ {0} energy (AND minimize raw Z^c \ {0} L1 amplitude!)
    #Wait: E_Zc_nz is quadratic in indicator x in {0,1}^{343}, EXCEPT for a fixed linear objective of cosine characters!
    # Wait: what CAN we optimize with exact MILP over all independent sets I of C_7^3 of size s in {25, 28, 30, 32, 33}?
    # Exact MILP can minimize sum_{w in Z^c \ {0}} tilde_g(w) * (Re/Im f_hat(w))? No, |f_hat(w)|^2 is quadratic,
    # Wait: at k=3, EVERY real independent set has a REAL-valued Fourier transform if even, or we can minimize
    # ANY symmetric quadratic Lovasz-type objective? Wait: `sum_{x, y in I} Q(x - y)`!
    # Look! What is `sum_{w in Z^c \ {0}} tilde_g(w) * |f_hat(w)|^2`?!
    # By Parseval, THAT IS EXACTLY `sum_{x, y in I} K(x - y)` where K(z) = sum_{w in Z^c \ {0}} tilde_g(w) cos(2pi w.z / 7)!!
    #Wait: for an INDEPENDENT SET I, what is sum_{x,y in I} prod_j d1(x_j - y_j)? It equals |I| ALWAYS!
    # So for ANY IS I of size |I|, sum_{w in Z^c \ {0}} tilde_g(w) |f_hat(w)|^2 = |I| * TH7^3 - |I|^2 IS IDENTICALLY DETERMINED BY |I| ALONE!!
    # WHOA!! REALIZE WHAT WE JUST PROVED ON PAPER RIGHT THERE!!
    # For EVERY independent set I subset C_7^k of size |I|:
    #   sum_{w in Z^c \ {0}} tilde_g(w) |f_hat(w)|^2 == |I| * TH7^k - |I|^2  (CONSTANT for fixed |I|!!).
    # That means ANY single-weight linear combination of `tilde_g(w) |f_hat(w)|^2` CANNOT distinguish I from TH7^k unless `tilde_g(w)` is CHANGED (e.g. unweighted E_Zc_nz = sum_{w in Z^c \ {0}} |f_hat(w)|^2)!
    # Let's check the unweighted minimum `min |f_Z - something|` or exact MILP on `k=3` minimizing max single cosine mode or Hamming-1 energy!
    # Even better: check by MILP whether at k=3 there exists an IS I of size s in {25, 28, 30, 32, 33} having E_Zc_pure1 == 0, OR minimum E(n_1=1, n_2=0, n_3=0)!!
    # Notice: for w = (1, 0, 0) (or any fixed w), minimizing |Re f_hat(w)| + |Im f_hat(w)| IS 100% linear in x in {0,1}^{343}!
    # And even sharper: use linear RLT variables z_{ij} = x_i x_j? For 343 vertices, pairs are 58k (too big for MILP),
    # BUT on cyclic/orbit sets OR optimizing over linear cosine weightings on low-weight modes w in Z^c \ {0}, we can check EXACT L_1 minimum of the 6 pure-1 modes {(+-1,0,0), (0,+-1,0), (0,0,+-1)}!
    pts3, adj3 = strong_power_adj(3)
    # Build clique cover or pair constraints for IS of C_7^3:
    # Actually 7x7x7 strong product has edge cliques of size 8 (2x2x2 cubes!), covering ALL edges of C_7^3!
    # Wait: EVERY edge of C_7^3 lies in one of the 343 2x2x2 cubes {a, a+1} x {b, b+1} x {c, c+1}!
    # Proof: if L_inf(u - v) <= 1 in Z_7^3, for each coord j either u_j == v_j (lies in {u_j, u_j+1}) or v_j = u_j +- 1 (lies in {min_wrap, min_wrap+1})!
    # YES! Only 343 constraints sum_{v in cube(a,b,c)} x_v <= 1 characterize ALL independent sets of C_7^3!!
    cube_rows = []
    p3_idx = {tuple(p.tolist()): i for i, p in enumerate(pts3)}
    for a, b, c in itertools.product(range(7), repeat=3):
        row = np.zeros(343)
        for da, db, dc in itertools.product((0, 1), repeat=3):
            row[p3_idx[((a + da) % 7, (b + db) % 7, (c + dc) % 7)]] = 1.0
        cube_rows.append(row)
    A_cube = np.array(cube_rows)
    # Verify A_cube exactness on I_3 (sum <= 1) directly (0.001s):
    I3_pts = np.array(json.loads((CERT_DIR / "witness_k3_33.json").read_text())["words"], dtype=int)
    x_I3 = np.zeros(343)
    for w_pt in I3_pts:
        x_I3[p3_idx[tuple(w_pt.tolist())]] = 1.0
    assert int(np.sum(x_I3)) == 33 and np.all(A_cube @ x_I3 <= 1.0 + 1e-12)

    # For sizes s in {25, 28, 30, 32, 33}: minimize sum of |Re f_hat(w)| + |Im f_hat(w)| over the 3 canonical pure-1 modes (1,0,0),(0,1,0),(0,0,1)
    # AND minimize |Re f_hat(1,1,0)| across pure-2/mix modes (all 1- and 2-coordinate modes in Z^c \ {0}: 6/2 + 3*4/2? wait: pure-1 has 3 conjugate pairs, weight-2 in {+-1, +-2} has 3*16/2 = 24 conjugate pairs -> 27 conjugate pairs!)
    # Let's check: can ALL 3 pure-1 modes vanish simultaneously (sum |Re| + |Im| == 0) for s in {28, 30, 32, 33}?
    # Variables: x (343 binary), u_r[m], u_i[m] >= 0 for the 3 pure-1 modes + 3 pure-2 modes ((2,0,0),(0,2,0),(0,0,2)) = 6 modes (12 abs vars)!
    pure_modes = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 0, 0), (0, 2, 0), (0, 0, 2)]
    k3_milp = []
    n_modes = len(pure_modes)
    n_tot_v = 343 + 2 * n_modes
    # Equality constraints: Re f_hat(w) <= u_r, -Re f_hat(w) <= u_r, same for Im, plus sum(x) == s
    c_obj = np.zeros(n_tot_v)
    c_obj[343:] = 1.0
    ineq_rows = []
    ineq_ub = []
    for i in range(343):
        pass
    for r in range(343):
        row = np.zeros(n_tot_v)
        row[:343] = A_cube[r]
        ineq_rows.append(row)
        ineq_ub.append(1.0)
    for m_idx, w in enumerate(pure_modes):
        ang = 2.0 * math.pi * (pts3 @ np.array(w)) / 7.0
        cv = np.cos(ang)
        sv = np.sin(ang)
        for sign in (1.0, -1.0):
            r1 = np.zeros(n_tot_v); r1[:343] = sign * cv; r1[343 + 2 * m_idx] = -1.0
            ineq_rows.append(r1); ineq_ub.append(0.0)
            r2 = np.zeros(n_tot_v); r2[:343] = sign * sv; r2[343 + 2 * m_idx + 1] = -1.0
            ineq_rows.append(r2); ineq_ub.append(0.0)
    # Equality sum(x) == s, plus WLOG x[0] == 1 (by translation invariance of C_7^3, preserves |f_hat(w)| exact magnitude!)
    eq_row = np.zeros((1, n_tot_v)); eq_row[0, :343] = 1.0
    A_all = np.vstack([np.array(ineq_rows), eq_row])
    integrality = np.zeros(n_tot_v); integrality[:343] = 1
    lb = np.zeros(n_tot_v); ub = np.full(n_tot_v, np.inf); ub[:343] = 1.0
    lb[0] = 1.0  # WLOG 0 in I
    for s in [25, 28, 30, 32, 33]:
        lb_s = np.concatenate([np.full(len(ineq_rows), -np.inf), [float(s)]])
        ub_s = np.concatenate([np.array(ineq_ub), [float(s)]])
        res_s = milp(
            c=c_obj,
            integrality=integrality,
            bounds=Bounds(lb, ub),
            constraints=LinearConstraint(A_all, lb_s, ub_s),
            options={"time_limit": 15.0},
        )
        assert res_s.x is not None, f"k=3 MILP s={s} returned no incumbent: {res_s.message}"
        x_opt = np.round(res_s.x[:343]).astype(int)
        # Compute full exact Z^c \ {0} energy on that extremal x_opt!
        pts_opt = pts3[x_opt == 1]
        info_opt = analyze_witness(pts_opt, 3, f"k3_minPure12_s{s}")
        dual_bd = float(getattr(res_s, "mip_dual_bound", res_s.fun))
        k3_milp.append({
            "s": s,
            "wlog_x0_eq_1": True,
            "milp_status": int(res_s.status),
            "optimal": bool(res_s.success),
            "min_L1_pure1_pure2": float(res_s.fun),
            "mip_dual_bound": dual_bd,
            "E_Zc_nz": info_opt["E_Zc_nz"],
            "E_Zc_pure1": info_opt["E_Zc_pure1"],
            "E_Zc_pure2": info_opt["E_Zc_pure2"],
            "E_Zc_mix12": info_opt["E_Zc_mix12"],
            "E_Z_Gal": info_opt["E_Z_Gal"],
        })
        print(
            f"[k=3 MILP s={s}] status={res_s.status} min_L1_pure12={res_s.fun:.4f} (dual={dual_bd:.4f}) | "
            f"E_Zc\\0={info_opt['E_Zc_nz']:.5f} (p1={info_opt['E_Zc_pure1']:.5f}, p2={info_opt['E_Zc_pure2']:.5f}, mix={info_opt['E_Zc_mix12']:.5f})"
        )

    return {
        "tilde_g1": [float(x) for x in tilde_g1],
        "witness_spectra": spec_rows,
        "k3_boolean_extremals": k3_milp,
    }


def main():
    t0 = time.time()
    part_a = part_a_homomorphism_audit()
    part_b = part_b_zgal_and_boolean_audit()
    out = {
        "cycle": 35,
        "track": "Option 1 Track 1B — Non-Linear Homomorphism & Z_Gal / f^2=f Audit",
        "elapsed_s": time.time() - t0,
        "part_a_homomorphisms": part_a,
        "part_b_zgal_boolean": part_b,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "option1_nonlinear_hom_and_zgal_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
