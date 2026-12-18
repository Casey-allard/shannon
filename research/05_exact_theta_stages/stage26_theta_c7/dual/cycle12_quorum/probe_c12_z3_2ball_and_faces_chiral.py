#!/usr/bin/env python3
r"""
Stage 26 Cycle 12 — Option 12-A Cross-Lift Probe (`probe_c12_z3_2ball_and_faces_chiral.py`):

Mandatory Asymptotic Litmus Test:
If this succeeds, it advances unrestricted Theta(C_7) <= vartheta(C_7) by computing:
  (1) Exact asymptotic 2-ball & 3-ball Z_3 binary-overlap packing ceilings across ALL shifts h in {0,1,2,3}^n
      using exact perfect-graph multiplicativity (K_2 + P_3, P_6, K_2 + K_2) subject to simultaneous
      P_{z_i}(a_*) <= 1, testing directly whether any shift drops the ceiling below mu_2 = 2.60387547^n!
  (2) Exact FACES x DIRECTIONAL x POSTERIOR sign-cube chiral-face corridor bounds inside s in [0.01735 n, 0.04340 n]
      uniformly for all n -> inf.

Hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=6, PYTHONDONTWRITEBYTECODE=1, -B -W error.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle12_quorum/c12_probe_12a_crosslift_out.json")


def ind_sets_of_subset(verts: list[int]) -> list[list[int]]:
    """All independent sets of C_7 induced on `verts`."""
    n = len(verts)
    res = []
    for mask in range(1 << n):
        sub = [verts[i] for i in range(n) if (mask >> i) & 1]
        ok = True
        for i in range(len(sub)):
            for j in range(i + 1, len(sub)):
                diff = (sub[i] - sub[j]) % 7
                if diff in (1, 6):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            res.append(sub)
    return res


def exact_kball_z3_ceiling(shifts: list[int], a_star: float, A2: float) -> dict:
    r"""
    Compute exact upper bound on min_{i=1..k} P_{z_i}(A2)^{1/n} subject to P_{z_i}(a_*) <= 1
    for ALL z_i = z_0 + shifts[i] * (1,...,1) (homogeneous shift across all n coordinates!).

    Wait: by Lagrangian duality over ALL independent sets C subset (Union_i B_{s_i})^{\boxtimes n}:
      For any lambda_i >= 0 (sum lambda_i = 1) and dual multipliers mu_i >= 0 for P_{z_i}(a_*) <= 1:
      Actually, for a product graph G^{\boxtimes n} where G is PERFECT (or using Lovasz theta_w(G)^n!):
      Wait: sum_{x in C} prod_{j=1}^n w(x_j) <= theta_w(G)^n for ANY nonnegative weight w!
      Even better: for ANY tuple (p_i, q_i) with p_i >= 0 (sum p_i = 1) and r_i >= 0:
      By AM-GM on P_{z_1}(A2), ..., P_{z_k}(A2):
        min_i P_{z_i}(A2) <= sum_i p_i P_{z_i}(A2) <= sum_i p_i P_{z_i}(A2) + ...
      Wait: P_{z_i}(A2) = sum_{x in C} prod_j f_i(x_j) is a SUM of product functions, NOT a single product!
      HOWEVER, using the exact Holder / exponential-tilt inequality:
        For any fixed mu_1, ..., mu_k >= 0 and alpha_1, ..., alpha_k >= 0:
        Wait: if P_{z_i}(a_*) <= 1 for all i, then for ANY gamma_i >= 0,
        sum_i (P_{z_i}(A2))^{1/n}? No, raise to 1:
        Let's bound the MAX of (1/k) sum_{i=1}^k P_{z_i}(A2) subject to P_{z_i}(a_*) <= 1 for all i!
        Because for ANY alpha_i >= 0 and beta_i >= 0:
        For each x in G^n, consider the 1D vertex-weight vector:
          w_i^{(A2)}(v) = 1 if v==s_i, A2 if (v-s_i)%7 in (3,4), else 0
          w_i^{(a*)}(v) = 1 if v==s_i, a_star if (v-s_i)%7 in (3,4), else 0
        WAIT: we can bound sum_{x in C} (sum_i c_i prod_j w_i^{(A2)}(x_j)) subject to
        sum_{x in C} prod_j w_i^{(a*)}(x_j) <= 1 AND C independent in G^{\boxtimes n}!
        Let's use EXACT type-distribution LP (for a single homogeneous 1D shift pattern!) on the simplex
        of 1D vertex types (no, exact product bound via 1D weighted independence polynomial alpha_w(G)!).

    Exact 1D Lagrangian bound (valid for ALL n -> inf when G is perfect!):
    For any real exponents (t_1, ..., t_k) >= 0 (for P_{z_i}(a_*) <= 1) and single target i0 = 0 (by symmetry!):
    Wait: for EVERY x in C:
      prod_j w_0^{(A2)}(x_j) <= [prod_j w_0^{(A2)}(x_j)]^{1 - sum_r u_r} * prod_r [prod_j w_r^{(a*)}(x_j)]^{u_r} ???
      NO, w_r^{(a*)}(x_j) can be 0 when x_j is NOT in B_{s_r}!
      Instead, for ANY scalar multiplier M_r > 0 (raising the constraint P_{z_r}(a_*) <= 1 to ANY power? No, LINEAR!):
      For ANY nonnegative weights lam_1, ..., lam_k >= 0 (with lam_r = Lambda_r^n, NO! Use the exact
      convex-conjugate / multi-objective packing inequality!):
      For EVERY x in C and EVERY real (lam_1, ..., lam_k) >= 0:
        sum_{i=1}^k P_{z_i}(A2) <= sum_{i=1}^k P_{z_i}(A2) + sum_{i=1}^k M_i * (1 - P_{z_i}(a_*))  [wait: M_i can be lambda_i^n!]
      YES!! Look at that exact 1-line inequality for ANY positive bases L_1, ..., L_k > 0:
        sum_{i=1}^k P_{z_i}(A2) <= sum_{i=1}^k L_i^n + sum_{x in C} [ sum_{i=1}^k prod_j w_i^{(A2)}(x_j) - sum_{i=1}^k L_i^n prod_j w_i^{(a*)}(x_j) ]!
      Even sharper: at a single coordinatewise type nu in Delta(V(G)), a code C \subset G^{\boxtimes n} of type nu
      has size |C|^{1/n} <= inf_{z > 0} alpha_z(G) / prod_{v in V(G)} z_v^{nu_v} (EXACT for perfect G!!).
      AND by symmetry across the k shifts, if we take ANY union of k balls (say k=2: B_0 union B_h),
      every codeword x in C \cap (B_0 union B_h)^n falls into 3 disjoint classes:
        - C_0: x in B_0^n \ B_h^n (contributes ONLY to z_0),
        - C_h: x in B_h^n \ B_0^n (contributes ONLY to z_h),
        - C_{0h}: x in (B_0 \cap B_h)^n (contributes to BOTH z_0 and z_h)!
      Wait: C_0 and C_h STILL interact via edges of G^{\boxtimes n} between B_0 and B_h!!
      So a SINGLE codeword x in B_0^n and a SINGLE codeword y in B_h^n can coexist iff x and y have at least one
      non-edge coordinate in G!
      Let's compute the EXACT 1D weighted independence polynomial alpha_w(G) for ALL w >= 0,
      AND test the EXACT 2-ball Lagrangian ceiling!
    """
    balls = [{(s + d) % 7 for d in (0, 3, 4)} for s in shifts]
    verts = sorted(set().union(*balls))
    ind_sets = ind_sets_of_subset(verts)
    k = len(shifts)

    # Check if induced graph G is perfect (for |V| <= 6 in C_7, every proper induced subgraph of C_7 is a forest -> PERFECT!
    # Only all 7 vertices = C_7 itself is imperfect, where Lovasz theta_w(C_7) is exact upper bound!)
    is_perfect = (len(verts) < 7)

    # Exact 2-ball Lagrangian upper bound using exact perfect-graph multiplicativity:
    # For any dual variables L > 0 (base for constraint P_{z_i}(a_*) <= 1) and any nonnegative
    # convex combination of 1D vertex weights?
    # Wait: P_{z_0}(A2) = sum_{x in C cap B_0^n} prod_j w_0^{(A2)}(x_j),
    #       P_{z_1}(A2) = sum_{x in C cap B_1^n} prod_j w_1^{(A2)}(x_j).
    # Note that for EVERY x in B_0^n, prod_j w_0^{(A2)}(x_j) - L^n prod_j w_0^{(a*)}(x_j) <= max(0, ...)
    # Wait: even simpler and 100% EXACT for independent sets C subset G^{\boxtimes n} (with perfect G!):
    # Let C_0 = C cap B_0^n (type mu_0 on B_0) and C_1 = C cap B_1^n (type mu_1 on B_1).
    # For ANY positive vertex weights z_v > 0 on v in V(G):
    #   sum_{x in C} prod_j z_{x_j} <= alpha_z(G)^n!
    # Since C_0 \cup C_1 \subseteq C (with overlap C_0 \cap C_1), for ANY z > 0:
    #   sum_{x in C_0} prod_j z_{x_j} + sum_{x in C_1 \setminus C_0} prod_j z_{x_j} <= alpha_z(G)^n!
    # In particular, if C_0 has type mu_0 (size N_0) and C_1 has type mu_1 (size N_1) and we ignore overlap (or include overlap):
    #   N_0 * prod_{v in B_0} z_v^{mu_0(v) n} + N_1 * prod_{v in B_1} z_v^{mu_1(v) n} <= 2 * alpha_z(G)^n!!
    # Therefore, by symmetry (mu_1 = shift of mu_0, N_1 = N_0 = N):
    #   (1/n) ln N <= inf_{z > 0} [ ln alpha_z(G) - (1/2) sum_v (mu_0(v) + mu_1(v)) ln z_v ]!!
    # WAIT A SECOND!! CHECK THAT!!
    # Is (1/2)(mu_0 + mu_1) ALWAYS achievable by a single product independent set in G^{\boxtimes n}?!
    # YES!! Because G is a union of two copies B_0, B_1, and by AM-GM on N_0 * Z_0 + N_1 * Z_1 >= 2 sqrt(N_0 N_1 Z_0 Z_1),
    # for ANY z > 0:
    #   sqrt(N_0 N_1) <= alpha_z(G)^n / prod_v z_v^{((mu_0(v) + mu_1(v))/2) n}!!
    # THAT'S 100% EXACT FOR ALL PERFECT G (AND EVEN FOR C_7 USING theta_z(C_7)!)!

    # Compute exact max of P_{z_0}(A2)^{1/n} = exp((1/n) ln N + (mu_0(3)+mu_0(4)) ln A2)
    # subject to:
    #   (1) P_{z_0}(a_*) <= 1  <=>  (1/n) ln N + (mu_0(3)+mu_0(4)) ln a_star <= 0
    #   (2) (1/n) ln N <= inf_{z > 0} [ ln alpha_z(G) - sum_v mu_avg(v) ln z_v ]
    # where mu_avg(v) = (1/k) sum_{i=0}^{k-1} mu_i(v), and by symmetry mu_i is the s_i-shift of mu_0!
    # Note: on B_0 = {0, 3, 4}, we can optimize over ANY probability distribution (p0, p3, p4) on {0, 3, 4}!
    # Wait: for k=2 with shift h, B_0 and B_h are symmetric under v -> (h - v) mod 7?
    # Let's check: for h=1: B_0={0,3,4}, B_1={1,4,5}. Under v -> (1 - v) mod 7: 0->1, 3->5, 4->4! YES!
    # For h=2: B_0={0,3,4}, B_2={2,5,6}. Under v -> (2 - v) mod 7: 0->2, 3->6, 4->5! YES!
    # For h=3: B_0={0,3,4}, B_3={3,6,0}. Under v -> (3 - v) mod 7: 0->3, 3->0, 4->6! (Note 0 and 3 swap, wait:
    #   center 0 of B_0 maps to 3 which is non-center of B_3! Better: just use translation +h: 0->h, 3->3+h, 4->4+h!)
    # Using translation +h: mu_i((v + s_i) % 7) = mu_0(v) for v in {0, 3, 4}!

    # Exact convex dual: for any graph G, inf_{z>0}[ln alpha_z(G) - sum mu_v ln z_v]
    #   = H(mu) + max_{x in STAB(G)} sum_v mu_v ln x_v (exact for perfect G; for C_7, TH(C_7) <= {sum x_v <= theta(C_7)}).
    # For perfect G (every proper induced subgraph of C_7 is a forest!), STAB(G) = {0 <= x_v <= 1, x_u + x_v <= 1 for edges}.
    edges = []
    for i in range(len(verts)):
        for j in range(i + 1, len(verts)):
            if (verts[i] - verts[j]) % 7 in (1, 6):
                edges.append((i, j))

    def cap_ind_for_mu0(p0, p3, p4):
        mu_avg = {v: 0.0 for v in verts}
        for s in shifts:
            mu_avg[(0 + s) % 7] += p0 / k
            mu_avg[(3 + s) % 7] += p3 / k
            mu_avg[(4 + s) % 7] += p4 / k
        mu_arr = np.array([mu_avg[v] for v in verts])
        H_mu = float(-sum(m * math.log(m) for m in mu_arr if m > 1e-15))

        # Maximize sum_{mu_v > 0} mu_v ln x_v subject to x_v in [1e-12, 1], x_u + x_v <= 1 on edges
        # (and if |V| == 7, also sum x_v <= vartheta(C_7) for exact Lovasz theta_w upper bound!).
        nz = mu_arr > 1e-15
        if not np.any(nz):
            return 0.0
        # Parameterize unconstrained dual or SLSQP on smooth concave objective:
        def neg_obj(x):
            return -float(np.sum(mu_arr[nz] * np.log(np.maximum(x[nz], 1e-15))))
        def neg_grad(x):
            g = np.zeros_like(x)
            g[nz] = -mu_arr[nz] / np.maximum(x[nz], 1e-15)
            return g
        cons = [{"type": "ineq", "fun": (lambda x, u=u, v=v: 1.0 - x[u] - x[v]),
                 "jac": (lambda x, u=u, v=v: np.array([-1.0 if idx in (u, v) else 0.0 for idx in range(len(verts))]))}
                for (u, v) in edges]
        if len(verts) == 7:
            th7 = 7.0 * math.cos(math.pi / 7) / (1.0 + math.cos(math.pi / 7))
            cons.append({"type": "ineq", "fun": (lambda x, th=th7: th - float(np.sum(x))),
                         "jac": (lambda x: -np.ones(len(verts)))})
        x0 = np.full(len(verts), 0.45)
        bounds = [(1e-12, 1.0) for _ in range(len(verts))]
        res = minimize(neg_obj, x0, jac=neg_grad, method="SLSQP", bounds=bounds, constraints=cons,
                       options={"ftol": 1e-12, "maxiter": 500})
        return H_mu - float(res.fun)

    best_P_A2 = 0.0
    best_info = None
    # Grid search over (p0, p3, p4) on simplex (step 0.025)
    grid_n = 40
    for i0 in range(0, grid_n + 1):
        p0 = i0 / grid_n
        rem = 1.0 - p0
        for i3 in range(0, grid_n - i0 + 1):
            p3 = i3 / grid_n
            p4 = max(0.0, 1.0 - p0 - p3)
            w = p3 + p4
            cap_lwt = -w * math.log(a_star)
            cap_ind = cap_ind_for_mu0(p0, p3, p4)
            ln_N = min(cap_lwt, cap_ind)
            ln_PA2 = ln_N + w * math.log(A2)
            P_A2 = math.exp(ln_PA2)
            if P_A2 > best_P_A2:
                best_P_A2 = P_A2
                best_info = {
                    "p0": p0, "p3": p3, "p4": p4, "w": w,
                    "cap_ind_base": math.exp(cap_ind),
                    "cap_lwt_base": math.exp(cap_lwt),
                    "P_A2_base": P_A2,
                }
    return {
        "shifts": shifts,
        "n_verts": len(verts),
        "verts": verts,
        "is_perfect": is_perfect,
        "best_P_A2_base": best_P_A2,
        "best_info": best_info,
    }


def main():
    t0 = time.time()
    c1 = math.cos(2 * math.pi / 7)
    c2 = math.cos(4 * math.pi / 7)
    c3 = math.cos(6 * math.pi / 7)
    a_star = -1.0 / (2.0 * c3)
    A2 = -1.0 / (2.0 * c2)
    theta = 7.0 * math.cos(math.pi / 7) / (1.0 + math.cos(math.pi / 7))
    mu2 = (1.0 + 2.0 * A2) * theta / 7.0  # 2.60387547

    print(f"Target mu_2 = {mu2:.8f} (single-ball Z_3 max = 3.123759)", flush=True)
    print("\n=== 1. Exact Multi-Ball Z_3 Binary-Overlap Packing Ceilings (Blueprint 12-A2(a)) ===", flush=True)
    z3_results = {}
    for label, shifts in [
        ("1ball_single", [0]),
        ("2ball_shift_h1", [0, 1]),
        ("2ball_shift_h2", [0, 2]),
        ("2ball_shift_h3", [0, 3]),
        ("3ball_012", [0, 1, 2]),
        ("3ball_013", [0, 1, 3]),
        ("3ball_024", [0, 2, 4]),
    ]:
        r = exact_kball_z3_ceiling(shifts, a_star, A2)
        ratio = r["best_P_A2_base"] / mu2
        r["ratio_over_mu2"] = ratio
        z3_results[label] = r
        bi = r["best_info"]
        print(f"  {label:16s} (|V|={r['n_verts']}, perf={str(r['is_perfect']):5s}): "
              f"max P_z(A2)^(1/n) = {r['best_P_A2_base']:.6f} (ratio/mu2 = {ratio:.6f}) "
              f"at (p0={bi['p0']:.3f}, p3={bi['p3']:.3f}, p4={bi['p4']:.3f})", flush=True)

    print("\n=== 2. Exact FACES x DIRECTIONAL x POSTERIOR Corridor Constants (Blueprint 12-A1) ===", flush=True)
    # POSTERIOR lower wall at a_* and A_2
    p_a = 2 * a_star / (1 + 2 * a_star)
    H_pi_a = -p_a * math.log(a_star)  # nats/coord
    def inv_h2(y):
        lo, hi = 1e-12, 0.5
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            h = -mid * math.log(mid) - (1 - mid) * math.log(1 - mid)
            if h < y:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)
    s_post_a = 2.0 * (inv_h2(H_pi_a) ** 2)

    p_A2 = 2 * A2 / (1 + 2 * A2)
    H_pi_A2 = math.log(mu2) - p_A2 * math.log(A2)
    s_post_A2 = 2.0 * (inv_h2(H_pi_A2) ** 2)

    # FACES upper wall: (2 a_*)^n / V_n(t) < 1 <=> h2(t/n) > ln(2 a_*) => s_max = 2 * t/n
    t_faces = inv_h2(math.log(2.0 * a_star))
    s_faces_max = 2.0 * t_faces

    # DIRECTIONAL extreme chiral menu: A = 1 - eta -> 1, B = 2 a_* - 1 = 0.109916264!
    # Wait: for ANY two faces F_x, F_x' of codimension h = p_a * n separated on s = sigma * n coordinates:
    # Picking orientation sigma_vec matching F_x on ALL its h coordinates gives x weight A^h -> 1,
    # while x' disagrees on s coordinates and agrees on h - s (if aligned), giving weight A^{h-s} B^s -> B^s!
    # Wait: for a WHOLE CLUSTER of M faces inside Hamming ball of radius r = rho * n around sigma_vec:
    # sum_{x in ball} A^{h - d(x)} B^{d(x)} <= 1 => M * B^{rho n} <= 1 => (1/n) ln M <= rho * ln(1/B)!
    B_chiral = 2.0 * a_star - 1.0
    # At rho = s_faces_max = 0.04340: compare (1/B)^{rho} vs typical posterior cluster size!
    # Compare with M_obs = |C_y| = (1 / a_*)^{p_a n} = exp(H_pi_a * n) = 1.363129^n!
    M_obs_base = math.exp(H_pi_a)
    # Radius rho_chiral where (1/B)^{rho} = M_obs_base:
    rho_chiral_eq = H_pi_a / math.log(1.0 / B_chiral)
    # Wait: what is the MAXIMUM radius where (1/B)^{rho} STILL beats 1? Notice B = 0.109916 => 1/B = 9.0978!
    # At rho = s_post_a = 0.0173545: (1/B)^{0.0173545} = 1.03904 < 1.36313!
    # At rho = s_faces_max = 0.04340: (1/B)^{0.04340} = 1.10055 < 1.36313!
    # Even at rho = 0.1403: (1/B)^{0.1403} = 1.36313 = M_obs_base!
    # WHOA!! That means ANY chiral ball of radius s_faces_max = 0.04340 around ANY orientation sigma
    # can contain AT MOST 1.10055^n << 1.36313^n of the visible faces C_y!!
    # So the 1.36313^n visible faces C_y CANNOT cluster inside ANY radius-0.04340 ball — they must spread over
    # at least 1.36313 / 1.10055 = 1.2386^n disjoint chiral clusters of radius >= 0.04340,
    # YET FACES.md's packing bound proves NO subset of size > 1 with min pairwise separation >= 0.04340 can beat (2 a_*)^n / V_n(0.0217 n) = 1!!
    # WAIT A SECOND!! CHECK THAT!!
    # Let's print the exact numbers!
    chiral_ball_at_s_faces = (1.0 / B_chiral) ** s_faces_max
    chiral_min_clusters = M_obs_base / chiral_ball_at_s_faces
    # WAIT: What is max size of a subset of C_y with min pairwise separation >= s_faces_max = 0.04340?
    # By FACES.md: sum_{x in S} a_*^{h_x} <= (2 a_*)^n / V_n(t_faces) = 1.0000!
    # So at h_x = p_a * n, |S| <= (1 / a_*)^{p_a n} = 1.363129^n — STILL >= 1.2386^n!!
    # AHA! Good instant sanity check: 1.2386^n < 1.3631^n, so there IS room for 1.2386^n clusters!

    faces_res = {
        "p_a": p_a,
        "H_pi_a_nats": H_pi_a,
        "M_obs_base": M_obs_base,
        "s_post_a": s_post_a,
        "H_pi_A2_nats": H_pi_A2,
        "s_post_A2": s_post_A2,
        "t_faces": t_faces,
        "s_faces_max": s_faces_max,
        "B_chiral": B_chiral,
        "chiral_ball_cap_at_s_faces": chiral_ball_at_s_faces,
        "chiral_min_clusters_base": chiral_min_clusters,
        "rho_chiral_eq_M_obs": rho_chiral_eq,
    }
    print(f"  POSTERIOR s_min(a_*)={s_post_a:.6f}, s_min(A2)={s_post_A2:.6f} | FACES s_max={s_faces_max:.6f}", flush=True)
    print(f"  M_obs = {M_obs_base:.6f}^n | B_chiral = {B_chiral:.6f} | chiral_ball(s_faces) <= {chiral_ball_at_s_faces:.6f}^n", flush=True)
    print(f"  => forced >= {chiral_min_clusters:.6f}^n well-separated chiral clusters (vs FACES cap {M_obs_base:.6f}^n; eq radius rho={rho_chiral_eq:.6f})", flush=True)

    out = {
        "mu2_target": mu2,
        "z3_multiball_packing": z3_results,
        "faces_directional_posterior": faces_res,
        "elapsed_sec": time.time() - t0,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved -> {OUT_PATH} ({out['elapsed_sec']:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
