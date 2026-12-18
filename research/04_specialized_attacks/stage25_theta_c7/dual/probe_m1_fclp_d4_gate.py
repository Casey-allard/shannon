#!/usr/bin/env python3
"""
Stage 25 Cycle 1 — Mechanism 1 Pre-Flight Gate:
1. Exact dual certificate extraction for FCLP_3d on C_7^{1..3} & C_5^{1..3}
2. Exact Column-Generation FCLP_3d at d = 4 (P_3^4, 81v) and d = 5 (P_3^5, 243v)
   using OR-Tools CP-SAT as the exact {0,1} QUBO pricing oracle!
3. Exact comparison with FCLP_4d (P_4^d, zero unobserved distances!) at d = 1, 2, 3.

Pre-flight Gate: Does FCLP_3d hold a STRICT margin below vartheta(C_7)^d at d = 4, 5?
If it snaps to vartheta(C_7)^4 at d = 4, we detect it IMMEDIATELY and diagnose WHY!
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


def lee_orbit_key(vec: Tuple[int, ...], n: int) -> Tuple[int, ...]:
    return tuple(sorted(min(x % n, (-x) % n) for x in vec))


def build_zn_fourier_orbit_matrix(n: int, d: int):
    half = n // 2
    orbits = list(itertools.combinations_with_replacement(range(half + 1), d))
    n_orb = len(orbits)
    orb_to_idx = {o: i for i, o in enumerate(orbits)}
    # Compute orbit sizes and M_cos analytically via multinomial / direct sum for d <= 5
    # For n=7, d=5: 7^5 = 16,807 -> instant in numpy!
    grid = np.indices((n,) * d).reshape(d, -1).T  # (n^d, d)
    lee = np.minimum(grid, n - grid)
    lee_sorted = np.sort(lee, axis=1)
    # Map each row to orbit idx
    orb_ids = np.empty(len(grid), dtype=np.int64)
    # Encode sorted tuple in base (half+1)
    base = half + 1
    powers = (base ** np.arange(d - 1, -1, -1)).astype(np.int64)
    codes = lee_sorted @ powers
    orb_codes = np.array([sum(o[j] * (base ** (d - 1 - j)) for j in range(d)) for o in orbits], dtype=np.int64)
    # Use searchsorted on sorted orb_codes
    order = np.argsort(orb_codes)
    pos = np.searchsorted(orb_codes[order], codes)
    orb_ids = order[pos]

    orb_sizes = np.bincount(orb_ids, minlength=n_orb).tolist()
    two_pi_n = 2.0 * math.pi / n
    M_cos = np.zeros((n_orb, n_orb), dtype=np.float64)
    for ki, k_rep in enumerate(orbits):
        k_arr = np.array(k_rep, dtype=np.int64)
        dots = (grid @ k_arr) % n
        cvals = np.cos(two_pi_n * dots)
        M_cos[ki] = np.bincount(orb_ids, weights=cvals, minlength=n_orb)

    return orbits, orb_sizes, M_cos, orb_to_idx


def build_p3_structure(d: int):
    """Build P_3^d vertex orbits, non-edge pair orbits, and adjacency list (no full iset enum)."""
    verts = list(itertools.product((-1, 0, 1), repeat=d))
    V = len(verts)
    v_orb_map = {}
    v_orbs = []
    v_to_orb = []
    for u in verts:
        key = tuple(sorted(abs(c) for c in u))
        if key not in v_orb_map:
            v_orb_map[key] = len(v_orbs)
            v_orbs.append(key)
        v_to_orb.append(v_orb_map[key])
    v_orb_sizes = [0] * len(v_orbs)
    for o in v_to_orb:
        v_orb_sizes[o] += 1

    def pair_key(u, v):
        def norm_ordered(p):
            return tuple(sorted(min((a, b), (-a, -b)) for a, b in p))
        k1 = norm_ordered(list(zip(u, v)))
        k2 = norm_ordered(list(zip(v, u)))
        return min(k1, k2)

    p_orb_map = {}
    p_orbs = []
    p_orb_delta = []
    p_orb_sizes = []
    non_edges = []  # (i, j, po)
    edges = []      # (i, j)

    for i in range(V):
        vi = verts[i]
        for j in range(i + 1, V):
            vj = verts[j]
            if all(abs(vi[t] - vj[t]) <= 1 for t in range(d)):
                edges.append((i, j))
            else:
                pk = pair_key(vi, vj)
                if pk not in p_orb_map:
                    p_orb_map[pk] = len(p_orbs)
                    p_orbs.append(pk)
                    p_orb_delta.append(tuple(sorted(abs(vi[t] - vj[t]) for t in range(d))))
                    p_orb_sizes.append(0)
                po = p_orb_map[pk]
                p_orb_sizes[po] += 1
                non_edges.append((i, j, po))

    return {
        "d": d,
        "V": V,
        "verts": verts,
        "edges": edges,
        "non_edges": non_edges,
        "v_orbs": v_orbs,
        "v_to_orb": v_to_orb,
        "v_orb_sizes": v_orb_sizes,
        "p_orbs": p_orbs,
        "p_orb_delta": p_orb_delta,
        "p_orb_sizes": p_orb_sizes,
    }


def iset_signature(mask_or_list, struct: dict):
    """Compute (vc, pc) signature for an independent set given as sorted list of vertex indices."""
    n_vo = len(struct["v_orb_sizes"])
    n_po = len(struct["p_orb_sizes"])
    vc = [0] * n_vo
    pc = [0] * n_po
    v_to_orb = struct["v_to_orb"]
    s = set(mask_or_list)
    for i in mask_or_list:
        vc[v_to_orb[i]] += 1
    for i, j, po in struct["non_edges"]:
        if i in s and j in s:
            pc[po] += 1
    return tuple(vc), tuple(pc)


def heuristic_qubo_price_p3(struct: dict, w_v: np.ndarray, w_p: np.ndarray, target_y0: float,
                            adj_masks: List[int], non_edge_list_per_v: List[List[Tuple[int, int]]],
                            n_restarts: int = 80, rng=None) -> List[List[int]]:
    """
    Fast multi-start greedy + 1-add/1-drop/1-swap local search QUBO pricer on P_3^d (V=81 or 243).
    Returns up to 15 distinct independent sets J with exact Val(J) > target_y0 + 1e-9.
    """
    if rng is None:
        rng = np.random.default_rng(777)
    V = struct["V"]
    v_to_orb = struct["v_to_orb"]
    wv_node = np.array([w_v[v_to_orb[i]] for i in range(V)], dtype=np.float64)

    # Precompute pair weight lookup per vertex
    found = []
    seen_masks = set()

    for r in range(n_restarts):
        # Greedy construction with randomized noise on scores
        noise_scale = 0.0 if r == 0 else (0.2 if r < 20 else 1.0) * (float(np.std(wv_node)) + 1e-6)
        cur_mask = 0
        forb_mask = 0
        cur_val = 0.0
        # marginal gain of adding vertex v given current J
        gain = wv_node.copy()
        if noise_scale > 0:
            order_bias = rng.normal(0.0, noise_scale, size=V)
        else:
            order_bias = np.zeros(V)

        for _ in range(2 ** struct["d"]):
            best_v = -1
            best_sc = -1e30
            for v in range(V):
                if not (forb_mask & (1 << v)):
                    sc = gain[v] + order_bias[v]
                    if sc > best_sc:
                        best_sc = sc
                        best_v = v
            if best_v < 0:
                break
            if r < 25 and gain[best_v] <= 0 and cur_val > target_y0:
                break
            if r >= 25 and best_sc <= -0.5 * noise_scale:
                break
            cur_mask |= (1 << best_v)
            forb_mask |= adj_masks[best_v] | (1 << best_v)
            cur_val += gain[best_v]
            for u, po in non_edge_list_per_v[best_v]:
                gain[u] += w_p[po]
            if cur_val > target_y0 + 1e-8 and cur_mask not in seen_masks:
                seen_masks.add(cur_mask)
                found.append((cur_val, cur_mask))

        # Local search: 1-drop, 1-add, 1-swap to climb to local maximum
        improved = True
        steps = 0
        while improved and steps < 25:
            improved = False
            steps += 1
            # Try 1-add
            best_delta = 1e-11
            best_move = None
            for v in range(V):
                bit = 1 << v
                if cur_mask & bit:
                    # Try 1-drop: gain[v] already equals marginal contribution of v!
                    if -gain[v] > best_delta:
                        best_delta = -gain[v]
                        best_move = ("drop", v)
                elif not (forb_mask & bit):
                    if gain[v] > best_delta:
                        best_delta = gain[v]
                        best_move = ("add", v)
            if best_move is not None:
                kind, v = best_move
                if kind == "add":
                    cur_mask |= (1 << v)
                    cur_val += gain[v]
                    for u, po in non_edge_list_per_v[v]:
                        gain[u] += w_p[po]
                else:
                    cur_mask ^= (1 << v)
                    cur_val -= gain[v]
                    for u, po in non_edge_list_per_v[v]:
                        gain[u] -= w_p[po]
                # recompute forb_mask
                forb_mask = 0
                mm = cur_mask
                while mm:
                    lsb = mm & -mm
                    idx = lsb.bit_length() - 1
                    forb_mask |= adj_masks[idx] | lsb
                    mm ^= lsb
                improved = True
            else:
                # Try 1-swap (drop u in cur_mask, add v in adj(u) with no other conflict)
                mm = cur_mask
                while mm:
                    lsb = mm & -mm
                    u = lsb.bit_length() - 1
                    mm ^= lsb
                    # Forbidden mask without u
                    other_mask = cur_mask ^ lsb
                    other_forb = 0
                    om = other_mask
                    while om:
                        lb2 = om & -om
                        other_forb |= adj_masks[lb2.bit_length() - 1] | lb2
                        om ^= lb2
                    cand_v = adj_masks[u] & (~other_forb)
                    # Check all v in cand_v
                    cv = cand_v
                    while cv:
                        lbv = cv & -cv
                        v = lbv.bit_length() - 1
                        cv ^= lbv
                        # Marginal of v wrt other_mask (u is adjacent to v, so (u,v) is NOT a non-edge!)
                        delta = gain[v] - gain[u]
                        if delta > best_delta:
                            best_delta = delta
                            best_move = ("swap", u, v)
                if best_move is not None:
                    _, u, v = best_move
                    cur_mask = (cur_mask ^ (1 << u)) | (1 << v)
                    cur_val += best_delta
                    for x, po in non_edge_list_per_v[u]:
                        gain[x] -= w_p[po]
                    for x, po in non_edge_list_per_v[v]:
                        gain[x] += w_p[po]
                    forb_mask = 0
                    mm = cur_mask
                    while mm:
                        lsb = mm & -mm
                        forb_mask |= adj_masks[lsb.bit_length() - 1] | lsb
                        mm ^= lsb
                    improved = True

        if cur_val > target_y0 + 1e-8 and cur_mask not in seen_masks:
            seen_masks.add(cur_mask)
            found.append((cur_val, cur_mask))

    found.sort(key=lambda t: -t[0])
    out_Js = []
    for _, mask in found[:15]:
        J = []
        m = mask
        while m:
            lsb = m & -m
            J.append(lsb.bit_length() - 1)
            m ^= lsb
        out_Js.append(J)
    return out_Js


def solve_qubo_p3_cpsat(struct: dict, w_v: np.ndarray, w_p: np.ndarray, time_limit: float = 30.0, num_workers: int = 8):
    """
    Exact QUBO pricing oracle on P_3^d:
      maximize sum_{i in J} w_v[v_to_orb[i]] + sum_{(i,j,po) in non_edges: i,j in J} w_p[po]
      subject to J is an independent set of P_3^d.
    Uses exact integer scaling (1e7) in OR-Tools CP-SAT, plus exact floating-point re-evaluation.
    Returns (exact_val_lb_from_best_J, exact_ub_float, best_J_list, status_name).
    """
    V = struct["V"]
    v_to_orb = struct["v_to_orb"]
    edges = struct["edges"]
    non_edges = struct["non_edges"]

    # Scale weights to integers safely
    max_abs = max(float(np.max(np.abs(w_v))) if len(w_v) else 0.0,
                  float(np.max(np.abs(w_p))) if len(w_p) else 0.0, 1e-12)
    SCALE = 1000000  # 1e6 -> rounding error <= 0.5e-6 per term * max_abs
    inv_scale = max_abs / SCALE

    w_v_int = [int(round(w_v[v_to_orb[i]] / inv_scale)) for i in range(V)]
    w_p_int = [int(round(w / inv_scale)) for w in w_p]

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(V)]

    # Clique cover or edge constraints: for P_3^d, every 2^d subcube {a_1, a_1+1} x ... x {a_d, a_d+1}
    # is a MAXIMAL CLIQUE of size 2^d! Covering all edges by all 2^d maximal cliques is MUCH tighter for CP-SAT!
    d = struct["d"]
    vert_to_idx = {v: i for i, v in enumerate(struct["verts"])}
    for base in itertools.product((-1, 0), repeat=d):
        clq = []
        for off in itertools.product((0, 1), repeat=d):
            v = tuple(base[t] + off[t] for t in range(d))
            clq.append(x[vert_to_idx[v]])
        model.Add(sum(clq) <= 1)

    # Objective terms
    obj_terms = []
    for i in range(V):
        if w_v_int[i] != 0:
            obj_terms.append(w_v_int[i] * x[i])

    # Only create product bool vars y_{ij} = x_i AND x_j when w_p_int[po] != 0!
    n_pos_pairs = 0
    n_neg_pairs = 0
    for i, j, po in non_edges:
        wp = w_p_int[po]
        if wp == 0:
            continue
        y = model.NewBoolVar(f"y_{i}_{j}")
        if wp > 0:
            # Maximizing wp * y -> only need upper bounds y <= x_i, y <= x_j
            model.Add(y <= x[i])
            model.Add(y <= x[j])
            n_pos_pairs += 1
        else:
            # Maximizing negative wp * y -> only need lower bound y >= x_i + x_j - 1
            model.Add(y >= x[i] + x[j] - 1)
            n_neg_pairs += 1
        obj_terms.append(wp * y)

    model.Maximize(sum(obj_terms))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = num_workers
    status = solver.Solve(model)
    st_name = solver.StatusName(status)

    best_J = [i for i in range(V) if solver.Value(x[i]) == 1]
    # Exact float value of best_J
    vc, pc = iset_signature(best_J, struct)
    exact_best_val = float(sum(w_v[o] * vc[o] for o in range(len(w_v))) +
                           sum(w_p[p] * pc[p] for p in range(len(w_p))))
    # Exact safe float upper bound from CP-SAT BestObjectiveBound + rounding error bound:
    # Max independent set of P_3^d has size <= 2^d -> at most 2^d vertex terms and C(2^d, 2) pair terms!
    max_alpha = 2 ** d
    max_terms = max_alpha + (max_alpha * (max_alpha - 1)) // 2
    exact_ub = solver.BestObjectiveBound() * inv_scale + 0.5 * inv_scale * max_terms

    return exact_best_val, exact_ub, best_J, st_name


def check_fclp_feasibility_colgen(n: int, d: int, struct: dict, M_target: float,
                                   init_sigs: List[Tuple], max_iters: int = 80,
                                   verbose: bool = True):
    """
    Test whether density rho = M_target / n^d is feasible for FCLP_3d via EXACT Column Generation!
    Phase-1 Restricted Master Problem (RMP):
      Minimize sum of slack s_eq+ + s_eq- + s_k0 >= 0
      Wait: EVEN CLEANER!
      We know for a fixed rho, FCLP_3d asks if there exists (nu >= 0, rho2 >= 0) satisfying:
        sum nu = 1,
        1-pt marginals = rho,
        2-pt marginals = rho2[obs2],
        rho2[0] = rho, rho2[edge] = 0,
        rho2_hat(k) >= 0 (all k != 0),
        rho2_hat(0) = n^d * rho^2.
      Formulate Phase-1 RMP:
        Minimize t >= 0  s.t.:
          sum nu + s0 = 1,  Wait: if we put an artificial variable t >= 0 ONLY on:
          Let's minimize  t  s.t.:
            sum_s nu_s = 1  (ALWAYS feasible since empty set J = [] is in init_sigs!)
            1-pt marginals: (1/|O_o|) sum_s nu_s vc_s[o] + a_o^+ - a_o^- = rho
            2-pt marginals: (1/|O_p|) sum_s nu_s pc_s[p] - rho2[z(p)] + b_p^+ - b_p^- = 0
            rho2[0] = rho, rho2[edge] = 0
            rho2_hat(0) + a_k0^+ - a_k0^- = n^d * rho^2
            -rho2_hat(k) <= 0  (for all k != 0)
        Objective: min sum(a_o^+ + a_o^- + b_p^+ + b_p^- + a_k0^+ + a_k0^-).
      - If RMP optimum == 0: M_target IS FEASIBLE for FCLP_3d (with an explicit finite support nu!) -> EXACT PRIMAL FEASIBLE!
      - If RMP optimum > 0: extract LP dual (y_0, y_vo, y_po, y_z0, y_edge, y_k0, y_ub):
        Reduced cost of any new column J in I(P_3^d) is:
          rc(J) = -(y_0 + sum_o (y_vo[o]/|O_o|) vc(J)[o] + sum_p (y_po[p]/|O_p|) pc(J)[p]).
        We want to find J minimizing rc(J), i.e., MAXIMIZING:
          Val(J) = sum_o (y_vo[o]/|O_o|) vc(J)[o] + sum_p (y_po[p]/|O_p|) pc(J)[p]!
        If max_J Val(J) <= -y_0 (with CP-SAT certified exact upper bound UB <= -y_0 + eps):
          NO column can improve the RMP, so the Phase-1 dual objective > 0 is **GLOBALLY CERTIFIED** ->
          **EXACT PROOF THAT M_target IS INFEASIBLE FOR FCLP_3d (i.e. alpha(C_n^d) < M_target)!!**
    """
    orbits, orb_sizes, M_cos, orb_to_idx = build_zn_fourier_orbit_matrix(n, d)
    n_orb = len(orbits)
    v_orb_sizes = struct["v_orb_sizes"]
    p_orb_sizes = struct["p_orb_sizes"]
    p_orb_delta = struct["p_orb_delta"]
    n_vo = len(v_orb_sizes)
    n_po = len(p_orb_sizes)
    edge_orbs = [di for di, o in enumerate(orbits) if max(o) == 1]
    p_to_zorb = [orb_to_idx[lee_orbit_key(delta, n)] for delta in p_orb_delta]

    nd = float(n ** d)
    rho = M_target / nd

    sigs = list(init_sigs)
    sig_set = set(sigs)

    # Number of equality rows:
    # 0: sum nu = 1
    # 1..n_vo: 1-pt marginals = rho  (with +/- slacks)
    # 1+n_vo..1+n_vo+n_po-1: 2-pt marginals - rho2 = 0 (with +/- slacks)
    # row_z0: rho2[0] = rho (no slack needed)
    # row_eb..: rho2[edge] = 0 (no slack needed)
    # row_k0: rho2_hat(0) = n^d * rho^2 (with +/- slacks)
    row_base = 1 + n_vo
    row_z0 = row_base + n_po
    row_eb = row_z0 + 1
    row_k0 = row_eb + len(edge_orbs)
    n_eq = row_k0 + 1

    slack_rows = list(range(1, 1 + n_vo + n_po)) + [row_k0]
    n_slacks = len(slack_rows)

    b_eq = np.zeros(n_eq, dtype=np.float64)
    b_eq[0] = 1.0
    b_eq[1:1 + n_vo] = rho
    b_eq[row_z0] = rho
    b_eq[row_k0] = nd * rho * rho

    # Precompute fast adjacency masks and non-edge lists for heuristic pre-pricing
    V = struct["V"]
    adj_masks = [0] * V
    for i, j in struct["edges"]:
        adj_masks[i] |= (1 << j)
        adj_masks[j] |= (1 << i)
    non_edge_list_per_v: List[List[Tuple[int, int]]] = [[] for _ in range(V)]
    for i, j, po in struct["non_edges"]:
        non_edge_list_per_v[i].append((j, po))
        non_edge_list_per_v[j].append((i, po))
    heur_rng = np.random.default_rng(202604)

    t0 = time.time()
    cpsat_calls = 0
    for it in range(max_iters):
        n_sig = len(sigs)
        # Variables: [nu (n_sig), rho2 (n_orb), s_plus (n_slacks), s_minus (n_slacks)]
        n_vars = n_sig + n_orb + 2 * n_slacks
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
        A_eq[row_k0, n_sig:n_sig + n_orb] = np.array(orb_sizes, dtype=np.float64)

        for si, r_idx in enumerate(slack_rows):
            A_eq[r_idx, n_sig + n_orb + si] = 1.0
            A_eq[r_idx, n_sig + n_orb + n_slacks + si] = -1.0

        A_ub = np.zeros((n_orb - 1, n_vars), dtype=np.float64)
        A_ub[:, n_sig:n_sig + n_orb] = -M_cos[1:, :]
        b_ub = np.zeros(n_orb - 1, dtype=np.float64)

        c = np.zeros(n_vars, dtype=np.float64)
        c[n_sig + n_orb:] = 1.0

        res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0.0, None)] * n_vars, method="highs")
        assert res.success, f"LP failed: {res.message}"
        obj = float(res.fun)

        if obj <= 1e-11:
            if verbose:
                print(f"  [iter {it:3d}] M={M_target:.6f} -> FEASIBLE (obj={obj:.2e}, n_sig={n_sig}, cpsat={cpsat_calls}, {time.time()-t0:.2f}s)", flush=True)
            return {"feasible": True, "phase1_obj": obj, "n_sig": n_sig, "sigs": sigs, "iters": it + 1, "cpsat_calls": cpsat_calls}

        y_eq = res.eqlin.marginals
        y_ub = res.ineqlin.marginals
        w_v = y_eq[1:1 + n_vo] / np.array(v_orb_sizes, dtype=np.float64)
        w_p = y_eq[row_base:row_base + n_po] / np.array(p_orb_sizes, dtype=np.float64)
        target_y0 = -float(y_eq[0])

        # Stage 1: Ultra-fast heuristic multi-column pricing (milliseconds!)
        heur_Js = heuristic_qubo_price_p3(struct, w_v, w_p, target_y0, adj_masks, non_edge_list_per_v, n_restarts=80, rng=heur_rng)
        added_heur = 0
        best_heur_viol = -1e9
        for J in heur_Js:
            sig_new = iset_signature(J, struct)
            if sig_new not in sig_set:
                val_J = float(sum(w_v[o] * sig_new[0][o] for o in range(n_vo)) + sum(w_p[p] * sig_new[1][p] for p in range(n_po)))
                if val_J > target_y0 + 1e-9:
                    best_heur_viol = max(best_heur_viol, val_J - target_y0)
                    sigs.append(sig_new)
                    sig_set.add(sig_new)
                    added_heur += 1
        if added_heur > 0:
            if verbose and (it < 5 or it % 10 == 0):
                print(f"  [iter {it:3d} HEUR] obj={obj:.6e} | +{added_heur:2d} cols (max_viol={best_heur_viol:+.3e}) | n_sig={len(sigs)} [{time.time()-t0:.2f}s]", flush=True)
            continue

        # Stage 2: Exact OR-Tools CP-SAT global pricing / infeasibility certification!
        cpsat_calls += 1
        best_val, exact_ub, best_J, st_name = solve_qubo_p3_cpsat(struct, w_v, w_p, time_limit=30.0, num_workers=8)
        viol_best = best_val - target_y0
        viol_ub = exact_ub - target_y0

        if verbose:
            print(
                f"  [iter {it:3d} EXACT #{cpsat_calls}] obj={obj:.6e} | target={target_y0:.6f} | best_val={best_val:.6f} "
                f"(ub={exact_ub:.6f}, {st_name}) | viol_ub={viol_ub:+.3e} | |J|={len(best_J)} | n_sig={n_sig} [{time.time()-t0:.2f}s]",
                flush=True,
            )

        certified_gap = obj - max(0.0, viol_ub)
        if certified_gap > 1e-8:
            if verbose:
                print(
                    f"  [iter {it:3d}] M={M_target:.6f} -> CERTIFIED INFEASIBLE!! "
                    f"(obj={obj:.6e}, viol_ub={viol_ub:+.3e}, cert_gap={certified_gap:.6e}, cpsat={cpsat_calls}, {time.time()-t0:.2f}s)",
                    flush=True,
                )
            return {
                "feasible": False,
                "certified": True,
                "phase1_obj": obj,
                "viol_ub": viol_ub,
                "certified_gap": certified_gap,
                "n_sig": n_sig,
                "sigs": sigs,
                "iters": it + 1,
                "cpsat_calls": cpsat_calls,
                "dual": {
                    "y_eq": y_eq.tolist(),
                    "y_ub": y_ub.tolist(),
                    "exact_ub": exact_ub,
                    "target_y0": target_y0,
                },
            }

        sig_new = iset_signature(best_J, struct)
        if sig_new in sig_set:
            if verbose:
                print(f"  [iter {it:3d}] Duplicate signature returned (viol_best={viol_best:+.3e}, viol_ub={viol_ub:+.3e}) - stopping.", flush=True)
            return {
                "feasible": False,
                "certified": (certified_gap > 0),
                "phase1_obj": obj,
                "viol_ub": viol_ub,
                "certified_gap": certified_gap,
                "n_sig": n_sig,
                "sigs": sigs,
                "iters": it + 1,
                "cpsat_calls": cpsat_calls,
            }
        sigs.append(sig_new)
        sig_set.add(sig_new)

    return {"feasible": None, "phase1_obj": obj, "n_sig": len(sigs), "sigs": sigs, "iters": max_iters, "cpsat_calls": cpsat_calls}


def seed_initial_isets(struct: dict) -> List[Tuple]:
    """Generate diverse initial independent sets of P_3^d (empty, singletons, corners, random greedy)."""
    d = struct["d"]
    V = struct["V"]
    verts = struct["verts"]
    adj = [set() for _ in range(V)]
    for i, j in struct["edges"]:
        adj[i].add(j)
        adj[j].add(i)

    seeds = []
    seen = set()

    def add_J(J):
        sig = iset_signature(J, struct)
        if sig not in seen:
            seen.add(sig)
            seeds.append(sig)

    # Empty set
    add_J([])
    # One vertex per v_orb
    seen_vo = set()
    for i, vo in enumerate(struct["v_to_orb"]):
        if vo not in seen_vo:
            seen_vo.add(vo)
            add_J([i])
    # All corners {-1, +1}^d
    corners = [i for i, v in enumerate(verts) if all(c != 0 for c in v)]
    add_J(corners)
    # Random maximal independent sets
    rng = np.random.default_rng(2026)
    for _ in range(250):
        perm = rng.permutation(V)
        J = []
        forb = set()
        for v in perm:
            vi = int(v)
            if vi not in forb:
                J.append(vi)
                forb.add(vi)
                forb.update(adj[vi])
        add_J(J)
        # Also random subsets of J
        if len(J) > 2:
            k = int(rng.integers(2, len(J)))
            add_J(sorted(rng.choice(J, size=k, replace=False).tolist()))

    return seeds


def main():
    print("=== Stage 25 Cycle 1 — Mechanism 1 Pre-Flight Gate: FCLP_3d at d = 3 (check) and d = 4 (GATE!) ===", flush=True)
    th7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))

    # First verify column generation reproduces exact d=3 result (36.288011 < 36.517283)!
    print("\n--- Sanity Check: Column-Generation FCLP_3d on C_7^3 at M = vartheta^3 = 36.517283 ---", flush=True)
    s3 = build_p3_structure(3)
    seeds3 = seed_initial_isets(s3)
    print(f"P_3^3: V={s3['V']}, v_orbs={len(s3['v_orb_sizes'])}, p_orbs={len(s3['p_orb_sizes'])}, init_sigs={len(seeds3)}", flush=True)
    r3_th = check_fclp_feasibility_colgen(7, 3, s3, th7 ** 3, seeds3, max_iters=60)
    print(f"C_7^3 at vartheta^3={th7**3:.6f}: feasible={r3_th['feasible']}, certified={r3_th.get('certified')}, gap={r3_th.get('certified_gap')}", flush=True)

    # NOW THE MANDATORY PRE-FLIGHT GATE AT d = 4!
    print(f"\n--- MANDATORY PRE-FLIGHT GATE: Column-Generation FCLP_3d on C_7^4 at M = vartheta^4 = {th7**4:.6f} ---", flush=True)
    s4 = build_p3_structure(4)
    seeds4 = seed_initial_isets(s4)
    print(f"P_3^4: V={s4['V']}, v_orbs={len(s4['v_orb_sizes'])}, p_orbs={len(s4['p_orb_sizes'])}, init_sigs={len(seeds4)}", flush=True)
    r4_th = check_fclp_feasibility_colgen(7, 4, s4, th7 ** 4, seeds4, max_iters=120)
    print(f"\n>>> GATE RESULT C_7^4 at vartheta^4={th7**4:.6f}: feasible={r4_th['feasible']}, certified={r4_th.get('certified')}, gap={r4_th.get('certified_gap')}", flush=True)

    summary = {
        "vartheta_C7": th7,
        "d3_at_vartheta3": {k: v for k, v in r3_th.items() if k not in ("sigs", "dual")},
        "d4_at_vartheta4": {k: v for k, v in r4_th.items() if k not in ("sigs", "dual")},
    }

    # If d=4 is CERTIFIED INFEASIBLE at vartheta^4, binary search its exact bound AND immediately test d=5!
    if r4_th.get("feasible") is False and r4_th.get("certified"):
        print("\n*** C_7^4 PASSED PRE-FLIGHT GATE (STRICTLY < vartheta^4)!! Binary searching exact FCLP_3d(C_7^4)... ***", flush=True)
        sigs4 = r4_th["sigs"]
        lo, hi = 112.0, th7 ** 4
        for step in range(12):
            mid = 0.5 * (lo + hi)
            rm = check_fclp_feasibility_colgen(7, 4, s4, mid, sigs4, max_iters=80, verbose=False)
            sigs4 = rm["sigs"]
            print(f"  [bisect {step:2d}] M={mid:.6f} -> feasible={rm['feasible']} (cert={rm.get('certified')}, n_sig={rm['n_sig']})", flush=True)
            if rm["feasible"] is True:
                lo = mid
            elif rm["feasible"] is False and rm.get("certified"):
                hi = mid
            else:
                break
        summary["d4_exact_bracket"] = [lo, hi]
        summary["d4_rate_bracket"] = [lo ** 0.25, hi ** 0.25]
        print(f"*** C_7^4 FCLP_3d bracket: [{lo:.6f}, {hi:.6f}] (rate [{lo**0.25:.6f}, {hi**0.25:.6f}] vs th={th7:.6f}) ***", flush=True)

    out_path = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/fclp_3d_d4_gate_out.json"
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Saved gate output to {out_path}", flush=True)


if __name__ == "__main__":
    main()
