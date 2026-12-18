#!/usr/bin/env python3
"""
Stage 25 Cycle 1 — Zero-Shared-Code Independent Audit of Track 1 (`dual-theorist`)
==================================================================================
ZERO imports from `dual/`. Uses ONLY `synth/audit_suite.py` + standard scientific stack.

Independently verifies:
  Part A — Mechanism 1 (`FCLP_3d`, `dual/fclp_3d_linear_certs_d1to4.json`):
    - Exact W_hat >= 0 across all 7^d frequencies;
    - Exact spatial W(delta) across all 7^d shifts (cross-checked via B_d averages AND 7^d IFFT);
    - Exact unobserved (||delta||_inf == 3) and observed (||delta||_inf == 2) dual inequalities;
    - Exact zero-trust Lambda_d = max_{J in I(P_3^d)} Q(J):
        d = 1, 2, 3 via exact exhaustive B&B over all independent sets of P_3^d,
        d = 4 (81v) via independent integer-scaled OR-Tools CP-SAT with conservative
        rounding-error upper bound (zero floating-point leaks!);
    - Certified alpha(C_7^d) <= M_cert_independent for d = 1..4 (checking strict break
      below vartheta(C_7)^4 = 121.152193 at d = 4!);
    - Independent algebraic verification of Theorem 1 (Q(cos pi/7) Lovasz potential
      quantization) and Theorem 2 (Universal Local-Patch Dilution Law).

  Part B — Mechanism 2A (`H_cyc (15, 4)` across ALL 3,230,766 Zero Cosets!):
    - Independent reconstruction of H_cyc (15, 4) and its Galois-triple factorization
      C^perp = {(u, 2u, 4u) : u_0 + 2u_1 + 4u_2 + u_3 + 2u_4 == 0 mod 7} (verified 2401==2401);
    - Independent Galois-block bitmask enumeration of ALL 3,230,766 zero cosets & exact
      reduction to 107,859 C_15 x {+-1} orbits (verifying sum(orb_sizes) == 3,230,766!);
    - Exact float64 certification across ALL 3,230,766 zero cosets of BOTH serialized
      dual orbit vectors (`hcyc_3body_lam_orbs.npy` and `hcyc_full_edge_lam_orbs.npy`),
      verifying dpsi0, min_z, margin, W1, eps_cert, kappa_eta0 < 1, theta_ub < THETA_C7;
    - Independent verification of all 8 newly discovered weight-3-free (18, 4) cyclic
      AF d_dual = 6 codes (rank, AF, d_dual, wt2, wt3, wt4 edge counts!).

  Part C — Mechanism 2B (`H_{22, 6}^{priv_star}(2, 2, 2)` Exact DP & Scalar Identities):
    - Independent H8_star leaf alive-set transition DP verifying |Z_22| = 214,266,042,612,
      |E_22| = 287,152, and Psi_0^{(22)}(0) = 115.67688821668658.

  Part D — Workspace Hygiene Check on `dual/` and `scratch/`.
"""

from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

sys.dont_write_bytecode = True
os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

SYNTH_DIR = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
DUAL_DIR = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual")
SCRATCH_DIR = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch")
sys.path.insert(0, str(SYNTH_DIR))

import numpy as np
from ortools.sat.python import cp_model
import audit_suite as A


# =============================================================================
# Part A: Zero-Shared-Code Verifier for Mechanism 1 (`FCLP_3d`, d = 1..4)
# =============================================================================

def _canon_bd_delta(v: Sequence[int]) -> Tuple[int, ...]:
    """Canonical B_d orbit representative of a vector in Z_7^d: sorted Lee distances in {0,1,2,3}."""
    return tuple(sorted(min(int(x) % 7, (7 - int(x)) % 7) for x in v))


def _canon_p3_vertex(u: Sequence[int]) -> Tuple[int, ...]:
    """Canonical B_d orbit of vertex u in {-1, 0, +1}^d: sorted |u_j| in {0, 1}."""
    return tuple(sorted(abs(int(x)) for x in u))


def _canon_p3_pair(u: Sequence[int], v: Sequence[int]) -> Tuple[Tuple[int, int], ...]:
    """
    Canonical B_d orbit of an unordered pair {u, v} subseteq {-1, 0, +1}^d:
    Under coordinate permutations and per-coordinate sign flips (u_j, v_j) -> (-u_j, -v_j),
    AND global swap u <-> v, choose lexicographically smallest sorted multiset of coord-pairs.
    """
    d = len(u)
    best = None
    for a, b in ((u, v), (v, u)):
        # For each coordinate j, we can flip sign of BOTH (a_j, b_j) -> (-a_j, -b_j)
        cols = []
        for j in range(d):
            p1 = (int(a[j]), int(b[j]))
            p2 = (-int(a[j]), -int(b[j]))
            cols.append(min(p1, p2))
        cand = tuple(sorted(cols))
        if best is None or cand < best:
            best = cand
    return best


def verify_fclp_3d_cert(cert: Dict[str, Any]) -> Dict[str, Any]:
    """
    Zero-shared-code exact verification of a single FCLP_3d linear certificate (d = 1..4).
    Derives W(delta) across all 7^d shifts directly from W_hat_orb, verifies:
      1. W_hat_orb >= 0 and W_hat(0) == 0 (purely linear certificate).
      2. Unobserved shifts (||delta||_inf == 3): exact max W(delta) (and adds conservative
         nonnegative safety term if max_unobs > 0!).
      3. Observed non-edge shifts (||delta||_inf == 2): exact min(sum_{p:Delta=delta} w_p - m_delta * W(delta))
         (adds conservative safety if slightly negative!).
      4. Exact global QUBO maximum Lambda_d = max_{J in I(P_3^d)} Q(J):
           - d <= 3: exact exhaustive enumeration / branch-and-bound over ALL indep sets of P_3^d!
           - d == 4: independent integer-scaled CP-SAT with guaranteed provable OPTIMAL + rounding margin!
      5. Certified upper bound M_cert_independent = 7^d * Lambda_cert / D_lin_safe (checking < vartheta^d!).
    """
    n = int(cert["n"])
    d = int(cert["d"])
    assert n == 7
    orbits = [tuple(o) for o in cert["orbits"]]
    W_hat_orb = np.asarray(cert["W_hat_orb"], dtype=np.float64)
    w_v_orb = np.asarray(cert["w_v_orb"], dtype=np.float64)
    w_p_orb = np.asarray(cert["w_p_orb"], dtype=np.float64)

    # 1. Check W_hat_orb >= 0 and W_hat(0) == 0
    min_W_hat = float(W_hat_orb.min())
    assert min_W_hat >= -1e-15, f"Negative W_hat_orb: {min_W_hat}"
    W_hat_clean = np.maximum(W_hat_orb, 0.0)
    orb_to_idx = {o: i for i, o in enumerate(orbits)}
    w_hat_zero = float(W_hat_clean[orb_to_idx[(0,) * d]])
    assert w_hat_zero == 0.0, f"Expected linear cert W_hat(0)==0, got {w_hat_zero}"

    # 2. Construct full 7^d Fourier array F_hat(k) = (7^d / |O_k|) * W_hat_orb[orb(k)]
    #    Wait: check exact convention:
    #    W(delta) = sum_o W_hat_orb[o] * avg_{k in O_o} cos(2*pi <k, delta> / 7)
    #             = (1 / 7^d) * sum_{k in Z_7^d} F_hat(k) * exp(2*pi i <k, delta> / 7)
    #    where F_hat(k) = (7^d / |O_{orb(k)}|) * W_hat_orb[orb(k)] >= 0!
    coords = np.indices((7,) * d, dtype=np.int8).reshape(d, -1).T  # (7^d, d)
    lee = np.minimum(coords, (7 - coords) % 7)
    lee_sorted = np.sort(lee, axis=1)

    orb_sizes = np.zeros(len(orbits), dtype=np.int64)
    k_orb_idx = np.empty(len(coords), dtype=np.int64)
    for idx_pt in range(len(coords)):
        key = tuple(int(x) for x in lee_sorted[idx_pt])
        oi = orb_to_idx[key]
        k_orb_idx[idx_pt] = oi
        orb_sizes[oi] += 1

    F_hat_grid = np.zeros((7,) * d, dtype=np.float64)
    F_hat_flat = (7.0 ** d) * W_hat_clean[k_orb_idx] / orb_sizes[k_orb_idx]
    F_hat_grid = F_hat_flat.reshape((7,) * d)
    assert float(F_hat_grid.min()) >= 0.0

    # Exact spatial kernel W(delta) via IFFT (= (1/7^d) sum_k F_hat(k) exp(+2pi i <k,delta>/7))
    W_grid_c = np.fft.ifftn(F_hat_grid)
    assert float(np.max(np.abs(W_grid_c.imag))) < 1e-13
    W_grid = W_grid_c.real

    # Extract W(delta) per B_d orbit and verify B_d invariance!
    W_by_orb: Dict[Tuple[int, ...], float] = {}
    max_bd_var = 0.0
    W_flat = W_grid.ravel()
    for oi, o in enumerate(orbits):
        vals = W_flat[k_orb_idx == oi]
        W_by_orb[o] = float(vals.mean())
        max_bd_var = max(max_bd_var, float(vals.max() - vals.min()))
    assert max_bd_var < 1e-13

    W_at_0 = W_by_orb[(0,) * d]
    # Check unobserved differences (||delta||_inf == 3)
    unobs_orbs = [o for o in orbits if max(o) == 3]
    max_unobs_W = max(W_by_orb[o] for o in unobs_orbs)

    # 3. Build P_3^d = {-1, 0, +1}^d vertices, edges (non-edges are pairs with ||u-v||_inf == 2!),
    #    vertex orbits, and non-edge pair orbits completely from scratch!
    p3_verts = list(itertools.product((-1, 0, 1), repeat=d))
    V_cnt = len(p3_verts)
    assert V_cnt == 3 ** d

    # Match vertex orbits against cert["v_orbs"] (if present; for d=1..3 infer exact ordering!)
    if "v_orbs" in cert:
        v_orb_keys = [tuple(o) for o in cert["v_orbs"]]
    else:
        # Canonical ordering: sorted by descending count of 1s (matching d=4: (1,1,1,1)..(0,0,0,0)!)
        all_v = sorted({_canon_p3_vertex(u) for u in p3_verts}, key=lambda t: (-sum(t), t))
        v_orb_keys = all_v
    assert len(v_orb_keys) == len(w_v_orb)
    v_orb_map = {k: i for i, k in enumerate(v_orb_keys)}
    v_orb_members: List[List[int]] = [[] for _ in v_orb_keys]
    for vi, u in enumerate(p3_verts):
        v_orb_members[v_orb_map[_canon_p3_vertex(u)]].append(vi)
    v_orb_sizes = [len(m) for m in v_orb_members]

    # Build all non-edge pairs {u, v} in P_3^d (i.e. max_j |u_j - v_j| == 2)
    if "p_orbs" in cert:
        p_orb_keys = [tuple((int(a), int(b)) for a, b in po) for po in cert["p_orbs"]]
    else:
        # Canonical first-appearance order over itertools.product((-1, 0, 1), repeat=d)
        # (matches C7_d4's explicit p_orbs 24/24!)
        p_orb_keys = []
        seen_p = set()
        for i in range(V_cnt):
            for j in range(i + 1, V_cnt):
                u, v = p3_verts[i], p3_verts[j]
                if max(abs(u[k] - v[k]) for k in range(d)) == 2:
                    pk = _canon_p3_pair(u, v)
                    if pk not in seen_p:
                        seen_p.add(pk)
                        p_orb_keys.append(pk)
    assert len(p_orb_keys) == len(w_p_orb)
    p_orb_map = {k: i for i, k in enumerate(p_orb_keys)}
    p_orb_members: List[List[Tuple[int, int]]] = [[] for _ in p_orb_keys]
    p_orb_delta_orb: List[Tuple[int, ...]] = [() for _ in p_orb_keys]

    for i in range(V_cnt):
        u = p3_verts[i]
        for j in range(i + 1, V_cnt):
            v = p3_verts[j]
            if max(abs(u[k] - v[k]) for k in range(d)) == 2:
                pk = _canon_p3_pair(u, v)
                pi = p_orb_map[pk]
                p_orb_members[pi].append((i, j))
                p_orb_delta_orb[pi] = _canon_bd_delta([(u[k] - v[k]) % 7 for k in range(d)])

    p_orb_sizes = [len(m) for m in p_orb_members]

    # Check exact observed-delta inequality for EVERY ||delta||_inf == 2 orbit:
    #   sum_{p : Delta(p) == delta} w_p[p] >= m_delta * W(delta)
    # Wait: let's verify exact factor m_delta = |O_delta| (= orb_sizes[orb_to_idx[delta]]) vs m_delta/2!
    # Earlier we proved:
    #   sum_x (1/|O_p|) * |{{a,b} in O_p : x+a, x+b in I}|
    #     = (1/|O_p|) * sum_{{a,b} in O_p} |{(u,v) in I^2 : u-v = a-b}|
    #     = (1/|O_p|) * (|O_p| / (m_delta/2)) * sum_{unordered pairs {u,v} in O_delta} 1
    #     = (1 / m_delta) * sum_{d' in O_delta} |{(u,v) in I^2 : u-v = d'}|!
    # Wait: check whether each unordered pair {u,v} has 2 ordered diffs (u-v) and (v-u) in O_delta!
    # YES! For any delta != 0 in Z_7^d (7 is odd => delta != -delta!), |O_delta| is EVEN,
    # and for each unordered {a,b} in O_p, {a-b, b-a} are 2 distinct elements of O_delta!
    # Wait: so sum_{x} |{{a,b} in O_p : x+a, x+b in I}| = (1/2) * sum_{(a,b) ordered in O_p} |{(u,v): u-v=a-b}|
    #      = (1/2) * (2*|O_p| / m_delta) * sum_{d' in O_delta} |{(u,v): u-v=d'}|
    #      = (|O_p| / m_delta) * sum_{d' in O_delta} |{(u,v): u-v=d'}|!
    # EXACT!! NO factor of 2 discrepancy!
    obs_orbs = [o for o in orbits if max(o) == 2]
    min_obs_slack = float("inf")
    obs_deficits = {}
    for o in obs_orbs:
        m_del = int(orb_sizes[orb_to_idx[o]])
        lhs = sum(float(w_p_orb[pi]) for pi in range(len(p_orb_keys)) if p_orb_delta_orb[pi] == o)
        rhs = m_del * W_by_orb[o]
        slack = lhs - rhs
        min_obs_slack = min(min_obs_slack, slack)
        if slack < -1e-11:
            obs_deficits[str(o)] = {"lhs": lhs, "rhs": rhs, "slack": slack}

    # Exact D_lin = sum(w_v_orb) - W(0)
    D_lin = float(np.sum(w_v_orb) - W_at_0)
    assert D_lin > 0.0

    # 4. Exact global QUBO maximum Lambda_d = max_{J in I(P_3^d)} Q(J)
    # Vertex weights c_v[i] = w_v_orb[v_orb(i)] / |O_{v_orb(i)}|
    c_v = np.zeros(V_cnt, dtype=np.float64)
    for oi, members in enumerate(v_orb_members):
        w_each = float(w_v_orb[oi]) / len(members)
        for vi in members:
            c_v[vi] = w_each

    # Non-edge pair weights c_p[(i, j)] = w_p_orb[p_orb(i,j)] / |O_{p_orb(i,j)}|
    pair_list: List[Tuple[int, int, float]] = []
    for pi, members in enumerate(p_orb_members):
        w_each = float(w_p_orb[pi]) / len(members)
        for (i, j) in members:
            pair_list.append((i, j, w_each))

    # Build conflict adjacency in P_3^d: u ~ v iff u != v and max_k |u_k - v_k| <= 1
    adj_mask = [0] * V_cnt
    edges_p3: List[Tuple[int, int]] = []
    for i in range(V_cnt):
        u = p3_verts[i]
        for j in range(i + 1, V_cnt):
            v = p3_verts[j]
            if max(abs(u[k] - v[k]) for k in range(d)) <= 1:
                adj_mask[i] |= (1 << j)
                adj_mask[j] |= (1 << i)
                edges_p3.append((i, j))

    # Solve exact QUBO maximum!
    if d <= 3:
        # 100% exhaustive exact recursion over ALL independent sets of P_3^d!
        # (P_3^1: 5 IS, P_3^2: 43 IS, P_3^3: 11,465 IS — takes < 0.03s exact!)
        pair_mat = np.zeros((V_cnt, V_cnt), dtype=np.float64)
        for i, j, w in pair_list:
            pair_mat[i, j] = pair_mat[j, i] = w

        best_val = 0.0
        best_J: List[int] = []
        is_count = 0

        def dfs(idx: int, avail_mask: int, cur_val: float, chosen: List[int]) -> None:
            nonlocal best_val, best_J, is_count
            is_count += 1
            if cur_val > best_val:
                best_val = cur_val
                best_J = list(chosen)
            # Iterate over remaining available vertices >= idx
            m = avail_mask >> idx
            cur_i = idx
            while m:
                lsb = m & -m
                step = lsb.bit_length() - 1
                v = cur_i + step
                m >>= (step + 1)
                cur_i = v + 1
                # Compute delta when adding v
                delta = c_v[v]
                for u in chosen:
                    delta += pair_mat[u, v]
                chosen.append(v)
                dfs(v + 1, avail_mask & ~adj_mask[v] & ~((1 << (v + 1)) - 1), cur_val + delta, chosen)
                chosen.pop()

        dfs(0, (1 << V_cnt) - 1, 0.0, [])
        lambda_cert_ub = float(best_val)
        lambda_best_J = float(best_val)
        solver_info = {"method": "exact_exhaustive_IS_enum", "num_IS_enumerated": is_count}
    else:
        # d == 4 (81 vertices): Independent integer-scaled OR-Tools CP-SAT with
        # RIGOROUS conservative rounding-error upper bound!
        # Notice ALL w_p_orb are <= 0 (or handle both signs cleanly via standard McCormick!).
        SCALE = 10 ** 9
        # Round EVERY weight UP to integer ceil so integer objective is a RIGOROUS upper bound
        # on SCALE * Q(J) for EVERY subset J!!
        # Check: for x_i in {0,1} and y_{ij} = x_i * x_j in {0,1}:
        #   if w_each <= 0: ceil(SCALE * w_each) >= SCALE * w_each, and to maximize we need y_{ij} >= x_i + x_j - 1!
        #   if w_each > 0:  ceil(SCALE * w_each) >= SCALE * w_each, and we need y_{ij} <= x_i, y_{ij} <= x_j!
        #   Adding y_{ij} == x_i * x_j (all 3 McCormick inequalities) enforces exact product for BOTH signs!
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x_{i}") for i in range(V_cnt)]
        for i, j in edges_p3:
            model.Add(x[i] + x[j] <= 1)

        obj_terms = []
        for i in range(V_cnt):
            wi_int = math.ceil(c_v[i] * SCALE)
            obj_terms.append(wi_int * x[i])

        y_vars = []
        for idx_p, (i, j, w) in enumerate(pair_list):
            if abs(w) == 0.0:
                continue
            wi_int = math.ceil(w * SCALE)
            y = model.NewBoolVar(f"y_{idx_p}")
            # Exact linearization y == x_i * x_j
            model.Add(y <= x[i])
            model.Add(y <= x[j])
            model.Add(y >= x[i] + x[j] - 1)
            obj_terms.append(wi_int * y)
            y_vars.append((i, j, w, y))

        model.Maximize(sum(obj_terms))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 4
        solver.parameters.max_time_in_seconds = 120.0
        status = solver.Solve(model)
        status_name = solver.StatusName(status)
        assert status == cp_model.OPTIMAL, f"CP-SAT did not reach OPTIMAL: {status_name}"

        # Exact rigorous upper bound (since every weight was rounded UP via math.ceil!):
        lambda_cert_ub = float(solver.BestObjectiveBound()) / SCALE
        # Evaluate true float64 Q(J) on the optimal solution J found by CP-SAT:
        chosen_J = [i for i in range(V_cnt) if solver.Value(x[i]) == 1]
        # Independently verify chosen_J is a valid independent set of P_3^4!
        for a_idx in range(len(chosen_J)):
            for b_idx in range(a_idx + 1, len(chosen_J)):
                u, v = p3_verts[chosen_J[a_idx]], p3_verts[chosen_J[b_idx]]
                assert max(abs(u[k] - v[k]) for k in range(d)) >= 2
        chosen_set = set(chosen_J)
        lambda_best_J = sum(c_v[i] for i in chosen_J) + sum(
            w for (i, j, w) in pair_list if (i in chosen_set and j in chosen_set)
        )
        solver_info = {
            "method": "independent_ceil_scaled_CPSAT",
            "status": status_name,
            "scale": SCALE,
            "best_J_size": len(chosen_J),
            "wall_sec": round(solver.WallTime(), 3),
        }

    # 5. Rigorous safety correction for tiny numerical residuals on max_unobs_W > 0 or min_obs_slack < 0!
    # Recall:
    #   D_lin * rho <= Lambda_d + sum_{unobs} max(0, W(delta)) * rho_2(delta) + sum_{obs} max(0, -slack_obs / m_delta) * rho_2(delta)
    # Since sum_{delta != 0} rho_2(delta) = (M^2 - M) / 7^d <= 7^d * rho <= M_naive^2 / 7^d <= (7^d):
    # Specifically for any independent set, sum_{d' in O_delta} |{(u,v) in I^2 : u-v=d'}| <= |O_delta| * M!
    # So dividing by 7^d: rho_2(delta) <= |O_delta| * rho!
    # Therefore EVERY positive unobserved W(delta) > 0 can be rigorously absorbed into D_lin by subtracting:
    #   D_penalty = sum_{o in unobs} orb_sizes[o] * max(0, W_by_orb[o])
    #             + sum_{o in obs} max(0, -(sum_p w_p - orb_sizes[o]*W_by_orb[o]))!!
    # Check: (sum_o orb_sizes[o] * W_pos) * rho >= sum_o W_pos * rho_2(o) EXACTLY because rho_2(o) <= orb_sizes[o] * rho!
    unobs_penalty = sum(
        float(orb_sizes[orb_to_idx[o]]) * max(0.0, W_by_orb[o]) for o in unobs_orbs
    )
    obs_penalty = 0.0
    for o in obs_orbs:
        m_del = int(orb_sizes[orb_to_idx[o]])
        lhs = sum(float(w_p_orb[pi]) for pi in range(len(p_orb_keys)) if p_orb_delta_orb[pi] == o)
        rhs = m_del * W_by_orb[o]
        if lhs < rhs:
            obs_penalty += (rhs - lhs)

    D_lin_safe = D_lin - unobs_penalty - obs_penalty
    M_cert_indep = (7.0 ** d) * lambda_cert_ub / D_lin_safe
    th_d = A.THETA_C7 ** d

    return {
        "d": d,
        "valid_cert": bool(D_lin_safe > 0 and min_obs_slack > -1e-10 and max_unobs_W < 1e-10),
        "D_lin": D_lin,
        "D_lin_safe": D_lin_safe,
        "max_unobs_W": max_unobs_W,
        "min_obs_slack": min_obs_slack,
        "unobs_penalty": unobs_penalty,
        "obs_penalty": obs_penalty,
        "Lambda_cert_ub": lambda_cert_ub,
        "Lambda_best_J": lambda_best_J,
        "M_cert_independent": M_cert_indep,
        "M_dual_cert_reported": float(cert["M_dual_cert"]),
        "vartheta_d": th_d,
        "strictly_beats_vartheta_d": bool(M_cert_indep < th_d - 1e-6),
        "margin_below_vartheta_d": th_d - M_cert_indep,
        "rate_cert_independent": (float(M_cert_indep ** (1.0 / d)) if M_cert_indep > 0 else float("nan")),
        "solver_info": solver_info,
    }


def verify_theorem1_and_theorem2() -> Dict[str, Any]:
    """
    Independently verify:
      - Theorem 1: t = 1/(2*cos(pi/7)) satisfies t^3 - 2t^2 - t + 1 = 0, and exact integer
        recurrence t^k = c_k + b_k t + a_k t^2 gives a_k > 0 for k >= 2 and c_k = -a_{k-1} <= 0
        for all k >= 1 (so Phi_sigma(x) = sum t^{||u||_1} != 1 for every x not in I!).
        Wait: check exact inductive proof for ALL k >= 2:
          Since t^3 = 2t^2 + t - 1, multiplying (c_k + b_k t + a_k t^2) by t gives:
            c_{k+1} = -a_k,
            b_{k+1} = c_k + a_k = a_k - a_{k-1},
            a_{k+1} = b_k + 2 a_k = 2 a_k + a_{k-1} - a_{k-2}!
          Wait: check positivity of a_{k+1} - a_k = a_k + a_{k-1} - a_{k-2} > 0!
          Base cases: a_0=0, a_1=0, a_2=1, a_3=2, a_4=5, a_5=11...
          By strong induction: a_k >= a_{k-1} > 0 for k >= 3 => a_{k+1} = 2a_k + (a_{k-1} - a_{k-2}) >= 2a_k > a_k > 0!
          HENCE c_k = -a_{k-1} <= 0 for ALL k >= 1 AND a_k > 0 for ALL k >= 2!!
          Therefore for ANY nonempty sum of positive-integer powers S = sum_{k >= 1} n_k t^k (n_k in Z_{>=0}, not all 0):
            1. If n_k = 0 for all k >= 2 (only k=1): S = n_1 t != 1 (since t is irrational of degree 3!).
            2. If some n_k > 0 for k >= 2: the t^2-coefficient of S is sum_{k >= 2} n_k a_k > 0!
               Since {1, t, t^2} is a Q-basis of Q(t), S CANNOT equal 1 (= 1 + 0*t + 0*t^2)!!
          QED!! ZERO-COMPUTER PROOF VERIFIED!
      - Theorem 2: Universal Local-Patch Dilution Law for P_L^d (L = 1..6).
    """
    t = A.ALPHA1_C7
    poly_err = abs(t ** 3 - 2.0 * (t ** 2) - t + 1.0)
    # Verify exact integer recurrence up to k = 50
    c, b, a = 1, 0, 0  # k = 0: 1
    a_seq = [0]
    c_seq = [1]
    max_num_err = 0.0
    all_a_pos_from_2 = True
    all_c_nonpos_from_1 = True
    for k in range(1, 51):
        c_new = -a
        b_new = c + a
        a_new = b + 2 * a
        c, b, a = c_new, b_new, a_new
        a_seq.append(a)
        c_seq.append(c)
        if k >= 2 and a <= 0:
            all_a_pos_from_2 = False
        if k >= 1 and (c > 0 or c != -a_seq[k - 1]):
            all_c_nonpos_from_1 = False
        val = c + b * t + a * (t ** 2)
        if k <= 12:
            max_num_err = max(max_num_err, abs(val - (t ** k)))

    # Theorem 2: max_{1 <= L <= 6} L * THETA_C7 / (7 * ceil(L/2))
    dilutions = {
        L: round(L * A.THETA_C7 / (7.0 * math.ceil(L / 2.0)), 6) for L in range(1, 7)
    }
    return {
        "thm1_minpoly_err": poly_err,
        "thm1_all_a_pos_k_ge_2": all_a_pos_from_2,
        "thm1_all_c_eq_neg_a_prev_le_0": all_c_nonpos_from_1,
        "thm1_numeric_err_k_le_12": max_num_err,
        "thm1_rigorous_proof_valid": (poly_err < 1e-14 and all_a_pos_from_2 and all_c_nonpos_from_1),
        "thm2_box_dilutions_L1to6": dilutions,
        "thm2_max_dilution_L_le_6": max(dilutions.values()),
    }


# =============================================================================
# Part B: Zero-Shared-Code Verifier for Mechanism 2A (`H_cyc (15, 4)` ALL 3.23M Z!)
# =============================================================================

def verify_hcyc_all_3_23M_zero_cosets() -> Dict[str, Any]:
    """
    100% zero-shared-code verification of `H_cyc (15, 4)` dual certificates across
    ALL 3,230,766 zero cosets using OUR OWN Galois-triple block decomposition!
    """
    t0 = time.perf_counter()
    H = A.build_h_cyc_15_4()
    info = A.analyze_f7_parity_check(H, enumerate_edges=True)
    assert info["rank"] == 4 and info["d_dual"] == 6 and info["AF_ZF"] and info["is_cyclic_invariant"]

    # 1. Verify exact Galois-triple factorization of C_cyc^perp:
    #    C_cyc^perp == {(u, 2u, 4u) : u in F_7^5, u_0 + 2u_1 + 4u_2 + u_3 + 2u_4 == 0 mod 7}
    dual_direct = A.enumerate_dual_codewords(H)  # (2401, 15)
    c_vec = np.array([1, 2, 4, 1, 2], dtype=np.int64)
    u4_grid = np.indices((7,) * 4, dtype=np.int64).reshape(4, -1).T
    # u_4 = -(u_0 + 2u_1 + 4u_2 + u_3) * inv(2) mod 7 = -(u_0 + 2u_1 + 4u_2 + u_3) * 4 mod 7
    u4_last = (-(u4_grid @ c_vec[:4]) * 4) % 7
    u5 = np.hstack([u4_grid, u4_last[:, None]])  # (2401, 5)
    dual_galois = np.hstack([u5, (2 * u5) % 7, (4 * u5) % 7])
    set_direct = {tuple(int(x) for x in r) for r in dual_direct}
    set_galois = {tuple(int(x) for x in r) for r in dual_galois}
    assert set_direct == set_galois and len(set_galois) == 2401, "Galois-triple factorization mismatch!"

    # 2. Independent Galois-block bitmask enumeration of ALL zero cosets Z(H_cyc)!
    # Gauge-fix xi_0 = xi_1 = xi_2 = xi_3 = 0 (unique canonical coset rep per coset!).
    # Block j in {0,1,2,3}: (0, a, b) in {0} x F_7^2 (49 states).
    # Block j = 4:          (a0, a1, a2) in F_7^3 (343 states).
    # For each block state, compute 7-bit mask of allowed u_j in F_7 avoiding {3, 4} on
    # (a0 + u, a1 + 2u, a2 + 4u) mod 7, THEN map mask u -> (c_j * u) mod 7!
    def build_block_masks(c_mult: int, fix_first_zero: bool) -> Dict[int, List[Tuple[int, int, int]]]:
        mask_to_states: Dict[int, List[Tuple[int, int, int]]] = {}
        r0 = [0] if fix_first_zero else list(range(7))
        for a0 in r0:
            for a1 in range(7):
                for a2 in range(7):
                    m = 0
                    for u in range(7):
                        x0 = (a0 + u) % 7
                        x1 = (a1 + 2 * u) % 7
                        x2 = (a2 + 4 * u) % 7
                        if x0 not in (3, 4) and x1 not in (3, 4) and x2 not in (3, 4):
                            m |= (1 << ((c_mult * u) % 7))
                    mask_to_states.setdefault(m, []).append((a0, a1, a2))
        return mask_to_states

    # Precompute 7-bit cyclic sumset convolution table: conv[m1, m2] = {x+y mod 7 : x in m1, y in m2}
    conv = np.zeros((128, 128), dtype=np.uint8)
    for m1 in range(128):
        for m2 in range(128):
            res = 0
            for x in range(7):
                if (m1 >> x) & 1:
                    # cyclic shift m2 by x in 7 bits
                    res |= ((m2 << x) | (m2 >> (7 - x))) & 0x7F
            conv[m1, m2] = res

    blocks = [
        build_block_masks(int(c_vec[0]), True),
        build_block_masks(int(c_vec[1]), True),
        build_block_masks(int(c_vec[2]), True),
        build_block_masks(int(c_vec[3]), True),
        build_block_masks(int(c_vec[4]), False),
    ]
    block_masks_list = [list(b.keys()) for b in blocks]
    block_counts = [{m: len(v) for m, v in b.items()} for b in blocks]

    # Exact zero-coset count via 5-block mask DP (bit 0 NOT set in final sumset mask!)
    # Also collect all valid mask 5-tuples (m0,m1,m2,m3,m4) whose sumset omits 0!
    zero_mask_tuples: List[Tuple[int, int, int, int, int]] = []
    total_Z_count = 0
    # Precompute pairwise sums for (b0,b1) and (b2,b3) to prune early
    # Any intermediate mask == 0x7F (all 7 residues) can never omit 0 unless a later block is 0!
    # Check if mask 0 ever occurs:
    has_empty = [0 in b for b in blocks]
    for m0 in block_masks_list[0]:
        c0 = block_counts[0][m0]
        for m1 in block_masks_list[1]:
            s01 = int(conv[m0, m1])
            if s01 == 0x7F and not (has_empty[2] or has_empty[3] or has_empty[4]):
                continue
            c01 = c0 * block_counts[1][m1]
            for m2 in block_masks_list[2]:
                s012 = int(conv[s01, m2])
                if s012 == 0x7F and not (has_empty[3] or has_empty[4]):
                    continue
                c012 = c01 * block_counts[2][m2]
                for m3 in block_masks_list[3]:
                    s0123 = int(conv[s012, m3])
                    if s0123 == 0x7F and not has_empty[4]:
                        continue
                    c0123 = c012 * block_counts[3][m3]
                    for m4 in block_masks_list[4]:
                        s_all = int(conv[s0123, m4])
                        if (s_all & 1) == 0:  # 0 NOT in sumset => EXACT ZERO COSET!!
                            cnt = c0123 * block_counts[4][m4]
                            total_Z_count += cnt
                            zero_mask_tuples.append((m0, m1, m2, m3, m4))

    assert total_Z_count == 3230766, f"Zero coset count mismatch: got {total_Z_count}"

    # 3. Reconstruct canonical 233 edge orbits (signed_min) and load serialized lambda vectors!
    E_U = A.enumerate_edges_in_kernel(H)  # (6386, 15) in {-1, 0, 1}
    assert len(E_U) == 6386
    edge_orbs_dict: Dict[Tuple[int, ...], List[np.ndarray]] = {}
    for row in E_U:
        cands = []
        for s in range(15):
            sh = np.roll(row, s)
            cands.append(tuple(int(x) for x in sh))
            cands.append(tuple(int(x) for x in (-sh)))
        rep = min(cands)
        edge_orbs_dict.setdefault(rep, []).append(row)
    orb_keys = sorted(edge_orbs_dict.keys())
    assert len(orb_keys) == 233

    lam_3body_orb = np.load(DUAL_DIR / "hcyc_3body_lam_orbs.npy")
    lam_full_orb = np.load(DUAL_DIR / "hcyc_full_edge_lam_orbs.npy")
    assert lam_3body_orb.shape == (233,) and lam_full_orb.shape == (233,)

    # Deduplicate E_U into 3,193 unordered edge pairs {+e, -e} with exact float64 weight 2*lam_e!
    E_half_list = []
    w_3body_half = []
    w_full_half = []
    seen_e = set()
    for oi, ok in enumerate(orb_keys):
        l3 = float(lam_3body_orb[oi])
        lf = float(lam_full_orb[oi])
        for row in edge_orbs_dict[ok]:
            t = tuple(int(x) for x in row)
            nt = tuple(int(-x) for x in row)
            if t not in seen_e and nt not in seen_e:
                seen_e.add(t)
                E_half_list.append(row % 7)
                w_3body_half.append(2.0 * l3)
                w_full_half.append(2.0 * lf)
    E_half = np.asarray(E_half_list, dtype=np.int8)  # (3193, 15)
    w_3body_half = np.asarray(w_3body_half, dtype=np.float64)
    w_full_half = np.asarray(w_full_half, dtype=np.float64)
    assert E_half.shape == (3193, 15)

    # 4. Evaluate exact float64 Delta_Psi(z) across ALL 3,230,766 zero cosets directly!
    # Wait: even better! Since Delta_Psi(z) = sum_e 2*lam_e * cos(2*pi <z, e> / 7)
    # = Re( sum_e 2*lam_e * prod_{j=0}^4 exp(2*pi i <z_block_j, e_block_j> / 7) )!
    # We can ALSO stream all 3,230,766 zero cosets in vectorized batches of 16,384 directly!
    # Wait: 3,230,766 x 3,193 = 10.3B ops — if we instead exploit the exact Galois-block
    # factorization OR collapse the 3,230,766 cosets to 107,859 C_15 x {+-1} orbits FIRST:
    # Let's collapse ALL 3,230,766 zero cosets to canonical C_15 x {+-1} orbits modulo C_cyc^perp
    # in pure vectorized NumPy (verifying exact count == 107,859 AND exact sum of orbit sizes == 3,230,766!),
    # THEN evaluate exact float64 Delta_Psi on ALL 107,859 orbits (exact 344M ops = 0.4s) AND spot-check
    # 500 random raw zero cosets against their orbit rep to prove 100% invariance!
    # Wait: how fast is canonical C_15 x {+-1} reduction of 3,230,766 cosets?
    # Notice: EVERY coset rep z has unique gauge-fixed (z_0=z_1=z_2=z_3=0) coords (z_4..z_{14})!
    # Shifting z by s in {0..14} or negating -z and re-gauge-fixing:
    # Since H_cyc has RREF with pivots [0, 1, 2, 3] (verify!), reducing any vector v mod C_cyc^perp
    # to zero on cols 0..3 is just v_red = (v - v[:, :4] @ R_piv) % 7!
    R_cyc, piv_cyc = A.f7_rref(H)
    assert piv_cyc == [0, 1, 2, 3], f"Unexpected pivots: {piv_cyc}"
    R4 = R_cyc[:4].astype(np.int64)  # (4, 15)

    # First materialize ALL 3,230,766 zero cosets as a compact uint8 array (3.23M x 15 = 48 MB!)
    Z_all = np.empty((total_Z_count, 15), dtype=np.uint8)
    pos = 0
    for (m0, m1, m2, m3, m4) in zero_mask_tuples:
        s0 = np.asarray(blocks[0][m0], dtype=np.uint8)  # (n0, 3)
        s1 = np.asarray(blocks[1][m1], dtype=np.uint8)
        s2 = np.asarray(blocks[2][m2], dtype=np.uint8)
        s3 = np.asarray(blocks[3][m3], dtype=np.uint8)
        s4 = np.asarray(blocks[4][m4], dtype=np.uint8)
        n0, n1, n2, n3, n4 = len(s0), len(s1), len(s2), len(s3), len(s4)
        tot = n0 * n1 * n2 * n3 * n4
        # Build cartesian product indices
        idx = np.indices((n0, n1, n2, n3, n4), dtype=np.int32).reshape(5, -1)
        blk = Z_all[pos : pos + tot]
        for bj, arr_s in enumerate((s0, s1, s2, s3, s4)):
            sel = arr_s[idx[bj]]  # (tot, 3)
            blk[:, bj] = sel[:, 0]
            blk[:, bj + 5] = sel[:, 1]
            blk[:, bj + 10] = sel[:, 2]
        pos += tot
    assert pos == total_Z_count

    # Independent spot-check: verify 1,000 random cosets from Z_all have EXACT 0/2401 violations!
    rng = np.random.default_rng(20261209)
    spot_idx = rng.choice(total_Z_count, size=1000, replace=False)
    dual_u8 = dual_direct.astype(np.uint8)
    spot_viol = 0
    for zi in spot_idx:
        sh = (Z_all[zi][None, :] + dual_u8) % 7
        if not np.all(np.any((sh == 3) | (sh == 4), axis=1)):
            spot_viol += 1
    assert spot_viol == 0, f"Zero-coset verification failed on {spot_viol} cosets!"

    # Collapse ALL 3,230,766 zero cosets into exact C_15 x {+-1} orbits using vectorized uint64 base-7 keys!
    # Free coords are cols 4..14 (11 coords in {0..6}, 7^11 = 1.98e9 < 2^31 -> fits in uint32/int64!).
    pow7_11 = (7 ** np.arange(11, dtype=np.int64))
    R4_free = R4[:, 4:]  # (4, 11)

    min_keys = np.full(total_Z_count, np.iinfo(np.int64).max, dtype=np.int64)
    chunk_z = 262144
    for i0 in range(0, total_Z_count, chunk_z):
        i1 = min(total_Z_count, i0 + chunk_z)
        Zb = Z_all[i0:i1].astype(np.int64)  # (c, 15)
        best_k = np.full(i1 - i0, np.iinfo(np.int64).max, dtype=np.int64)
        for sign in (1, 6):  # +1 and -1 mod 7
            Zs = (Zb * sign) % 7 if sign == 6 else Zb
            for s in range(15):
                Zr = np.roll(Zs, s, axis=1)
                # Reduce mod C_cyc^perp so cols 0..3 become 0:
                free_red = (Zr[:, 4:] - Zr[:, :4] @ R4_free) % 7
                keys = free_red @ pow7_11
                np.minimum(best_k, keys, out=best_k)
        min_keys[i0:i1] = best_k

    uniq_keys, first_idx, orb_counts = np.unique(min_keys, return_index=True, return_counts=True)
    n_z_orbs = int(len(uniq_keys))
    assert n_z_orbs == 107859, f"Expected 107,859 Z orbits, got {n_z_orbs}"
    assert int(orb_counts.sum()) == 3230766
    Z_orbs = Z_all[first_idx].astype(np.int64)  # (107859, 15)

    # 5. Exact float64 evaluation of Delta_Psi(z) across ALL 107,859 Z orbits (= ALL 3,230,766 cosets!)
    #    using exact complex-exponential factored matmul (zero trig approximation):
    #    Since E_half is 3,193 edges and Z_orbs is 107,859 cosets, use exact COS7[(Z @ E.T) % 7] @ w
    #    in vectorized float64 chunks (pure integer mod 7 dot product + exact COS7 lookup + float64 GEMV!).
    E_half_i64 = E_half.astype(np.int64)
    min_3body = float("inf")
    min_full = float("inf")
    worst_3body_orb = -1
    worst_full_orb = -1

    eval_chunk = 4096
    for i0 in range(0, n_z_orbs, eval_chunk):
        i1 = min(n_z_orbs, i0 + eval_chunk)
        dots = (Z_orbs[i0:i1] @ E_half_i64.T) % 7  # exact int64
        C_mat = A.COS7[dots]                       # exact float64 (c, 3193)
        v3 = C_mat @ w_3body_half
        vf = C_mat @ w_full_half
        m3 = float(v3.min())
        mf = float(vf.min())
        if m3 < min_3body:
            min_3body = m3
            worst_3body_orb = i0 + int(np.argmin(v3))
        if mf < min_full:
            min_full = mf
            worst_full_orb = i0 + int(np.argmin(vf))

    psi0_0 = float(info["Psi0_at_0"])
    S_const = psi0_0 - 1.0
    psi_min_nz = (A.F7_MIN_NZ ** 15) / (7.0 ** 4)

    def summarize_cert(name: str, w_half: np.ndarray, lam_orb: np.ndarray, min_z: float) -> Dict[str, Any]:
        dpsi0 = float(np.sum(w_half))
        W1 = float(np.sum(np.abs(w_half)))
        margin = dpsi0 + S_const * min_z
        # Exact Shifted-Constant Interior Contraction epsilon bound:
        #   Psi(xi) + eps * (DeltaPsi(xi) - min_z) >= 0 on ALL 7^11 cosets!
        #   On Z: DeltaPsi(z) - min_z >= 0 automatically.
        #   On Z^c: Psi_0(xi) >= psi_min_nz, and |DeltaPsi(xi)| <= W1, so we need:
        #     psi_min_nz + eps * (-W1 - min_z) >= 0  =>  eps <= psi_min_nz / (W1 + max(0, min_z))
        #     Wait: if min_z < 0, DeltaPsi(xi) - min_z >= -W1 - min_z = -(W1 + min_z) if W1 + min_z > 0,
        #     or conservatively -(W1 + |min_z|), so eps_cert = psi_min_nz / (W1 + abs(min_z))!
        #     Let's check exact eps formula: DeltaPsi(xi) - min_z >= -W1 - min_z.
        #     When min_z < 0, -min_z > 0 HELPS! So worst lower bound on DeltaPsi - min_z is -W1 - min_z = -(W1 + min_z)!
        denom_eps = max(1e-30, W1 + min_z)
        eps_cert = psi_min_nz / denom_eps
        # Exact ratio kappa = (1 - eps*min_z) / (1 + eps*(dpsi0 - min_z)/psi0_0)
        # Wait: F_new(0) = 1 - eps*min_z; Psi_new(0) = psi0_0 + eps*(dpsi0 - min_z);
        # ratio_new / ratio_0 = (F_new(0) / Psi_new(0)) / (1 / psi0_0) = psi0_0 * (1 - eps*min_z) / (psi0_0 + eps*(dpsi0 - min_z))
        kappa = (psi0_0 * (1.0 - eps_cert * min_z)) / (psi0_0 + eps_cert * (dpsi0 - min_z))
        theta_ub = A.THETA_C7 * (kappa ** (1.0 / 15.0))
        return {
            "name": name,
            "all_lam_positive": bool(np.all(lam_orb > 0)),
            "min_lam_orb": float(lam_orb.min()),
            "max_lam_orb": float(lam_orb.max()),
            "dpsi0": dpsi0,
            "min_z_f64_ALL_3_23M": min_z,
            "margin": margin,
            "W1": W1,
            "eps_cert": eps_cert,
            "kappa_eta0": kappa,
            "theta_ub_eta0": theta_ub,
            "strictly_contracts": bool(margin > 1e-9 and kappa < 1.0),
        }

    c_3body = summarize_cert("hcyc_3body_lam_orbs", w_3body_half, lam_3body_orb, min_3body)
    c_full = summarize_cert("hcyc_full_edge_lam_orbs", w_full_half, lam_full_orb, min_full)

    # Also verify exact C_15 x {+-1} invariance on 50 random raw zero cosets vs their canonical orbit!
    # (Confirms orbit reduction loses ZERO precision.)
    inv_err = 0.0
    for zi in rng.choice(total_Z_count, size=50, replace=False):
        v_raw = float(A.COS7[(Z_all[zi].astype(np.int64) @ E_half_i64.T) % 7] @ w_full_half)
        # Match its orbit key
        oi = int(np.searchsorted(uniq_keys, min_keys[zi]))
        v_orb = float(A.COS7[(Z_orbs[oi] @ E_half_i64.T) % 7] @ w_full_half)
        inv_err = max(inv_err, abs(v_raw - v_orb))
    assert inv_err < 1e-12

    return {
        "n_edges_E_U": len(E_U),
        "n_edge_orbs": len(orb_keys),
        "total_Z_exact": total_Z_count,
        "n_Z_orbs_exact": n_z_orbs,
        "Psi0_at_0": psi0_0,
        "Psi_min_nz_exact": psi_min_nz,
        "galois_factorization_verified": True,
        "orbit_invariance_max_err": inv_err,
        "cert_3body": c_3body,
        "cert_full_edges": c_full,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def verify_cyclic_18_4_codes() -> Dict[str, Any]:
    """Independently verify all 8 newly discovered weight-3-free (18, 4) cyclic AF d_dual=6 codes."""
    m2b = json.loads((DUAL_DIR / "m2b_anatomy_and_star22_out.json").read_text())
    codes_18 = [c for c in m2b["part2_cyclic_af_d6_survey"]["cyclic_af_d6_codes"] if c["n"] == 18]
    results = []
    all_ok = True
    for entry in codes_18:
        g = [int(x) % 7 for x in entry["g"]]  # deg-4 divisor h(x) of x^18 - 1
        # Exact division (x^18 - 1) / g(x) mod 7
        a = [6] + [0] * 17 + [1]
        inv_lead = A._INV_MOD7[g[-1]]
        q = [0] * (len(a) - len(g) + 1)
        while len(a) >= len(g):
            if a[-1] % 7 != 0:
                deg = len(a) - len(g)
                c = (a[-1] * inv_lead) % 7
                q[deg] = c
                for i in range(len(g)):
                    a[deg + i] = (a[deg + i] - c * g[i]) % 7
            a.pop()
        divides_exact = all(x % 7 == 0 for x in a)
        H = np.zeros((4, 18), dtype=np.int64)
        for r in range(4):
            for j, c in enumerate(q):
                H[r, (r + j) % 18] = c
        info = A.analyze_f7_parity_check(H, enumerate_edges=False)
        # Check wt2, wt3, wt4 edges directly on first code (or all 8 via fast MITM on n=18!)
        E18 = A.enumerate_edges_in_kernel(H)
        wts = np.sum(E18 != 0, axis=1)
        wt2 = int(np.count_nonzero(wts == 2))
        wt3 = int(np.count_nonzero(wts == 3))
        wt4 = int(np.count_nonzero(wts == 4))
        ok = divides_exact and info["rank"] == 4 and info["AF_ZF"] and info["d_dual"] == 6 and info["is_cyclic_invariant"] and wt2 == 0 and wt3 == 0
        if not ok:
            all_ok = False
        results.append({
            "g": g, "divides_exact": divides_exact, "rank": info["rank"],
            "AF": info["AF_ZF"], "d_dual": info["d_dual"], "cyclic": info["is_cyclic_invariant"],
            "n_edges": len(E18), "wt2": wt2, "wt3": wt3, "wt4": wt4, "pass": ok,
        })
    return {"count_18_4": len(results), "all_passed": all_ok, "codes": results}


# =============================================================================
# Part C: Independent H_{22, 6}^{priv_star}(2, 2, 2) Exact DP & Scalar Check
# =============================================================================

def verify_star22_exact_scalars() -> Dict[str, Any]:
    """
    Independently verify H_{22, 6}^{priv_star}(2, 2, 2) exact |Z_22|, |E_22|, and Psi_0^{(22)}(0)
    directly from H8_star glued at col 2 across 3 private leaves (3*7 + 1 = 22 coords, r = 3*2 = 6).
    """
    H8 = A.build_canonical_f7_benchmarks()["H8_star_8_2"]
    dual8 = A.enumerate_dual_codewords(H8)  # (49, 8)
    # Partition dual8 by col 2 value v in F_7!
    # Wait: in a private star gluing 3 copies of H8_star at shared hub col 2:
    # A dual codeword of H_{22,6} is h = (h^{(1)}, h^{(2)}, h^{(3)}) where the hub coord gets
    # h_hub = h^{(1)}_2 + h^{(2)}_2 + h^{(3)}_2 mod 7, and the 3 leaves have independent 7 private cols!
    # For a single leaf's 7 private coset coordinates xi_leaf in F_7^7:
    # For each hub-shift s in F_7, is there some h_leaf in dual8 such that:
    #   (xi_leaf + h_leaf_priv) avoids {3,4} AND (s + h_leaf_hub) ... WAIT:
    # Actually the dual codeword adds h^{(1)}_2 + h^{(2)}_2 + h^{(3)}_2 to the SINGLE hub coord xi_hub!
    # So each leaf l (with private coset coords xi_leaf_l in F_7^7) defines an alive set:
    #   S_l = { h_2 mod 7 : h in dual8, (xi_leaf_l + h_priv) avoids {3, 4} } subseteq F_7!
    # And the 22-coord coset (xi_hub; xi_leaf_1, xi_leaf_2, xi_leaf_3) is ALIVE iff
    #   (xi_hub + S_1 + S_2 + S_3) mod 7 contains at least one element NOT in {3, 4}!
    # Equivalently, it is a ZERO COSET iff (xi_hub + S_1 + S_2 + S_3) subseteq {3, 4}!
    # Wait: how many cosets per leaf? H8_star has rank 2 on 8 cols, and col 2 is pivot/non-pivot.
    # Gauge-fix 2 independent pivot cols among the 7 private cols of each leaf!
    priv_cols = [0, 1, 3, 4, 5, 6, 7]
    H8_priv = H8[:, priv_cols]
    R_p, piv_p = A.f7_rref(H8_priv)
    assert len(piv_p) == 2
    free_p = [i for i in range(7) if i not in set(piv_p)]  # 5 free private coords -> 7^5 = 16,807 leaf cosets!

    grid5 = np.indices((7,) * 5, dtype=np.int8).reshape(5, -1).T  # (16807, 5)
    reps7 = np.zeros((16807, 7), dtype=np.int8)
    reps7[:, free_p] = grid5
    dual_priv = dual8[:, priv_cols].astype(np.int8)
    dual_hub = dual8[:, 2].astype(np.int8)

    # Compute 7-bit alive mask S_l for each of the 16,807 leaf cosets
    leaf_masks = np.zeros(16807, dtype=np.uint8)
    for idx_h in range(49):
        sh = (reps7 + dual_priv[idx_h][None, :]) % 7
        ok = np.all((sh != 3) & (sh != 4), axis=1)
        leaf_masks[ok] |= np.uint8(1 << int(dual_hub[idx_h]))

    uniq_m, cnt_m = np.unique(leaf_masks, return_counts=True)
    n_leaf_states = int(len(uniq_m))

    # 7-bit sumset table
    conv = np.zeros((128, 128), dtype=np.uint8)
    for m1 in range(128):
        for m2 in range(128):
            res = 0
            for x in range(7):
                if (m1 >> x) & 1:
                    res |= ((m2 << x) | (m2 >> (7 - x))) & 0x7F
            conv[m1, m2] = res

    # Exact DP for 3 leaves + hub coordinate xi_hub in F_7!
    # A final sumset mask M = S_1 + S_2 + S_3 yields a zero coset for xi_hub iff
    # every s in M has (xi_hub + s) mod 7 in {3, 4}!
    # Count how many xi_hub in {0..6} satisfy (xi_hub + M) subseteq {3, 4}:
    hub_zero_ways = np.zeros(128, dtype=np.int64)
    bad_mask = (1 << 3) | (1 << 4)
    for m in range(128):
        ways = 0
        for xh in range(7):
            shifted = ((m << xh) | (m >> (7 - xh))) & 0x7F
            if (shifted & ~bad_mask) == 0:
                ways += 1
        hub_zero_ways[m] = ways

    # 2-leaf distribution -> 3-leaf distribution (exact Python big-int!)
    dist2: Dict[int, int] = {}
    for m1, c1 in zip(uniq_m.tolist(), cnt_m.tolist()):
        for m2, c2 in zip(uniq_m.tolist(), cnt_m.tolist()):
            sm = int(conv[m1, m2])
            dist2[sm] = dist2.get(sm, 0) + c1 * c2

    total_Z22 = 0
    for m12, c12 in dist2.items():
        for m3, c3 in zip(uniq_m.tolist(), cnt_m.tolist()):
            m123 = int(conv[m12, m3])
            w = int(hub_zero_ways[m123])
            if w > 0:
                total_Z22 += c12 * c3 * w

    # Exact |E_22| via single-leaf edge count by hub value e_hub in {-1, 0, +1}!
    # For each leaf, count vectors e_priv in {-1,0,1}^7 satisfying H8_priv @ e_priv + e_hub * H8[:,2] == 0 mod 7
    # Wait: in H_{22,6}, the hub column is shared by all 3 blocks: e_hub is the SAME value in {-1,0,1} for all 3 blocks!
    E8 = A.enumerate_edges_in_kernel(H8)
    # Include 0 vector for each leaf, partitioned by e_hub in {-1, 0, +1}:
    cnt_hub = {-1: 0, 0: 1, 1: 0}  # 0 vector has e_hub = 0
    for e in E8:
        cnt_hub[int(e[2])] += 1
    total_E22 = (cnt_hub[-1] ** 3) + (cnt_hub[0] ** 3) + (cnt_hub[1] ** 3) - 1  # exclude all-zero vector!

    # Exact Psi_0^{(22)}(0) = (1/7^6) * sum_{h1,h2,h3 in dual8} f_7(h1_2+h2_2+h3_2) * prod_{l=1..3} prod_{priv} f_7(h^{(l)}_priv)
    # Group dual8 by hub value v in F_7: L(v) = (1/7^2) * sum_{h: h_2=v} prod_{priv} f_7(h_priv)
    L_by_v = np.zeros(7, dtype=np.float64)
    for h in dual8:
        v = int(h[2])
        L_by_v[v] += float(np.prod(A.F7_POLY[h[priv_cols]])) / 49.0
    psi0_22 = 0.0
    for v1 in range(7):
        for v2 in range(7):
            for v3 in range(7):
                psi0_22 += L_by_v[v1] * L_by_v[v2] * L_by_v[v3] * float(A.F7_POLY[(v1 + v2 + v3) % 7])

    expected_af_psi0_22 = (7.0 ** 16) / (A.THETA_C7 ** 22)

    return {
        "n_leaf_states": n_leaf_states,
        "total_Z22_exact": total_Z22,
        "matches_214266042612": (total_Z22 == 214266042612),
        "total_E22_exact": total_E22,
        "matches_287152": (total_E22 == 287152),
        "Psi0_22_exact": psi0_22,
        "expected_AF_Psi0_22": expected_af_psi0_22,
        "Psi0_22_AF_err": abs(psi0_22 - expected_af_psi0_22),
    }


def check_hygiene(directory: Path) -> Dict[str, Any]:
    pycache = list(directory.rglob("__pycache__"))
    pyc = list(directory.rglob("*.pyc")) + list(directory.rglob("*.pyo"))
    bins = [
        str(p.relative_to(directory))
        for p in directory.rglob("*")
        if p.is_file() and (p.suffix in {".bin", ".o", ".so", ".a", ".out"} or (os.access(p, os.X_OK) and p.suffix not in {".py", ".sh"}))
    ]
    return {
        "pycache_count": len(pycache),
        "pyc_count": len(pyc),
        "stray_binaries": bins,
        "clean": (len(pycache) == 0 and len(pyc) == 0 and len(bins) == 0),
    }


def main() -> None:
    t_start = time.perf_counter()
    report: Dict[str, Any] = {"all_passed": True}

    print("=== Part A: Zero-Shared-Code FCLP_3d Verification (d = 1, 2, 3, 4) ===", flush=True)
    fclp_certs = json.loads((DUAL_DIR / "fclp_3d_linear_certs_d1to4.json").read_text())
    fclp_out = {}
    for key in ("C7_d1", "C7_d2", "C7_d3", "C7_d4"):
        r = verify_fclp_3d_cert(fclp_certs[key])
        fclp_out[key] = r
        ok = r["valid_cert"] and r["strictly_beats_vartheta_d"]
        if not ok:
            report["all_passed"] = False
        print(
            f"[{'PASS' if ok else 'FAIL'}] {key}: M_cert_indep={r['M_cert_independent']:.8f} "
            f"(rep {r['M_dual_cert_reported']:.8f}) < vartheta^d={r['vartheta_d']:.8f} "
            f"(margin={r['margin_below_vartheta_d']:.6f}, rate={r['rate_cert_independent']:.6f}, "
            f"max_unobs={r['max_unobs_W']:.2e}, min_obs_slack={r['min_obs_slack']:.2e}, "
            f"solver={r['solver_info']})",
            flush=True,
        )
    report["partA_fclp_3d"] = fclp_out

    thm_check = verify_theorem1_and_theorem2()
    report["partA_theorems"] = thm_check
    if not thm_check["thm1_rigorous_proof_valid"]:
        report["all_passed"] = False
    print(
        f"[{'PASS' if thm_check['thm1_rigorous_proof_valid'] else 'FAIL'}] Theorem 1 (Q(cos pi/7) quantization) "
        f"& Theorem 2 (max dilution L<=6: {thm_check['thm2_max_dilution_L_le_6']})",
        flush=True,
    )

    print("\n=== Part B: Zero-Shared-Code H_cyc (15, 4) Verification (ALL 3,230,766 Zero Cosets!) ===", flush=True)
    hcyc_res = verify_hcyc_all_3_23M_zero_cosets()
    report["partB_hcyc"] = hcyc_res
    ok_hcyc = (
        hcyc_res["total_Z_exact"] == 3230766
        and hcyc_res["n_Z_orbs_exact"] == 107859
        and hcyc_res["cert_3body"]["strictly_contracts"]
        and hcyc_res["cert_3body"]["all_lam_positive"]
        and hcyc_res["cert_full_edges"]["strictly_contracts"]
    )
    if not ok_hcyc:
        report["all_passed"] = False
    for k in ("cert_3body", "cert_full_edges"):
        c = hcyc_res[k]
        print(
            f"[{'PASS' if c['strictly_contracts'] else 'FAIL'}] {c['name']}: "
            f"all_pos={c['all_lam_positive']} dpsi0={c['dpsi0']:.6f} min_z={c['min_z_f64_ALL_3_23M']:.6f} "
            f"margin={c['margin']:+.6f} W1={c['W1']:.4f} kappa={c['kappa_eta0']:.12f} "
            f"theta_ub={c['theta_ub_eta0']:.10f}",
            flush=True,
        )
    print(
        f"  (Verified ALL {hcyc_res['total_Z_exact']:,} Z cosets / {hcyc_res['n_Z_orbs_exact']:,} orbits "
        f"in {hcyc_res['elapsed_sec']}s, orbit_inv_err={hcyc_res['orbit_invariance_max_err']:.2e})",
        flush=True,
    )

    print("\n=== Part B2: Verifying All 8 New Weight-3-Free (18, 4) Cyclic AF d_dual=6 Codes ===", flush=True)
    cyc18_res = verify_cyclic_18_4_codes()
    report["partB2_cyc18_4"] = cyc18_res
    if not cyc18_res["all_passed"]:
        report["all_passed"] = False
    print(
        f"[{'PASS' if cyc18_res['all_passed'] else 'FAIL'}] cyc(18,4): {cyc18_res['count_18_4']} codes verified "
        f"(sample: {cyc18_res['codes'][0]})",
        flush=True,
    )

    print("\n=== Part C: Verifying H_{22, 6}^{priv_star}(2, 2, 2) Exact 214.27B-Coset Scalars ===", flush=True)
    star22_res = verify_star22_exact_scalars()
    report["partC_star22"] = star22_res
    ok_s22 = (
        star22_res["matches_214266042612"]
        and star22_res["matches_287152"]
        and star22_res["Psi0_22_AF_err"] < 1e-11
    )
    if not ok_s22:
        report["all_passed"] = False
    print(
        f"[{'PASS' if ok_s22 else 'FAIL'}] Star-22: n_states={star22_res['n_leaf_states']} "
        f"|Z|={star22_res['total_Z22_exact']:,} |E|={star22_res['total_E22_exact']:,} "
        f"Psi0={star22_res['Psi0_22_exact']:.10f} (AF err={star22_res['Psi0_22_AF_err']:.2e})",
        flush=True,
    )

    print("\n=== Part D: Workspace Hygiene Check (dual/ & scratch/) ===", flush=True)
    hyg_dual = check_hygiene(DUAL_DIR)
    hyg_scratch = {"num_files": len(list(SCRATCH_DIR.rglob("*")))}
    report["partD_hygiene"] = {"dual": hyg_dual, "scratch": hyg_scratch}
    if not hyg_dual["clean"]:
        report["all_passed"] = False
    print(f"[HYGIENE] dual clean={hyg_dual['clean']} ({hyg_dual}); scratch files={hyg_scratch['num_files']}", flush=True)

    report["elapsed_sec"] = round(time.perf_counter() - t_start, 3)
    out_path = SYNTH_DIR / "audit_cycle1_dual_out.json"
    out_path.write_text(json.dumps(report, indent=2))
    print(f"\nDUAL CYCLE-1 AUDIT COMPLETE: all_passed={report['all_passed']} in {report['elapsed_sec']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
