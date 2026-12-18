#!/usr/bin/env python3
"""Stage 38 Phase 3 — Audit B (Zero-Shared-Code Independent Replay)
Part 2: Doors 2 & 8
  - Door 2a: Cert D2-1.F2 exact F_2 CP-SAT CEGAR on C_5 for BOTH all6_clique_mask (70 vars)
             AND pair_indep_mask (220 vars), testing BOTH true CR_{0,2} AND CR_{0,1} (exposing
             D2 L36 index-contraction mismatch & trivial CR_{0,2}=1 SAT on pair_indep_mask!)
  - Door 2b: Thm D2-2 (W^{otimes 2} injective norm 4/3, nuclear norm 6.75 vs flat_1 = 5.828427)
             & Thm D2-2b Krein boost bifurcation at t=1.5 (Euc vs J-norm ratios 0.2578 vs 8.2334)
  - Door 8:  Thm D8-1 thresholds & Parseval, Thm D8-2 exact CP-SAT alpha(G_{lin,3}(m)) m=1..5,
             Thm D8-3 exhaustive GL_2(F_7) census (904/2016, 456 zero-hole, omega=2) +
             exact M_{H_5}^{oplus 2} (720/2401 holes, E_2/E_4/E_8) + k=7 Chernoff crossing,
             Thm D8-5 exact F_7[x] constacyclic counts (n=23,26,28,31,33,36) & full 90/90 kill
             of [28,17]_7 + 6/6 kill of [33,20]_7 + analytic wt-9 kill of final 16 [36,22]_7 codes!
"""

import itertools
import json
import math
import time
from collections import Counter

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import minimize


# =============================================================================
# DOOR 2a: Exact F_2 CP-SAT CEGAR for CR_{0,1} and true CR_{0,2} on C_5
# =============================================================================

def f2_rank_5x5(M: np.ndarray) -> int:
    A = (M % 2).astype(np.int32).copy()
    r = 0
    for c in range(5):
        piv = -1
        for i in range(r, 5):
            if A[i, c]:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        for i in range(r + 1, 5):
            if A[i, c]:
                A[i] ^= A[r]
        r += 1
    return r


def find_rank3_violation_f2(T: np.ndarray, contract_modes: tuple):
    r"""Exact search over all 31x31 = 961 nonzero (a, b) in (F_2^5 \ {0})^2
    for a rank >= 3 contraction of 4-tensor T over F_2.
    contract_modes = (0, 1) -> M(a,b)_{i2,i3} = sum_{i0,i1} a_{i0} b_{i1} T[i0,i1,i2,i3]
    contract_modes = (0, 2) -> M(a,b)_{i1,i3} = sum_{i0,i2} a_{i0} b_{i2} T[i0,i1,i2,i3]
    Returns (a_vec, b_vec, row_triple, col_triple) or None if max rank <= 2.
    """
    nz = [np.array([(m >> k) & 1 for k in range(5)], dtype=np.int32) for m in range(1, 32)]
    m0, m1 = contract_modes
    # Precompute T_a for all 31 vectors a along mode m0
    T_a_list = []
    for a in nz:
        if m0 == 0:
            Ta = np.tensordot(a, T, axes=([0], [0])) % 2  # shape (5, 5, 5) on modes (1,2,3)
        else:
            raise ValueError("Expected m0=0")
        T_a_list.append(Ta)
    # Next contract mode m1 (which is axis m1-1 of Ta)
    ax1 = m1 - 1
    for ia, a in enumerate(nz):
        Ta = T_a_list[ia]
        for ib, b in enumerate(nz):
            M = np.tensordot(b, Ta, axes=([0], [ax1])) % 2  # (5, 5)
            if f2_rank_5x5(M) >= 3:
                # Find an explicit 3x3 submatrix with det = 1 mod 2
                for rs in itertools.combinations(range(5), 3):
                    for cs in itertools.combinations(range(5), 3):
                        sub = M[np.ix_(rs, cs)]
                        # det mod 2 of 3x3:
                        det = (
                            sub[0, 0] * (sub[1, 1] * sub[2, 2] ^ sub[1, 2] * sub[2, 1])
                            ^ sub[0, 1] * (sub[1, 0] * sub[2, 2] ^ sub[1, 2] * sub[2, 0])
                            ^ sub[0, 2] * (sub[1, 0] * sub[2, 1] ^ sub[1, 1] * sub[2, 0])
                        ) & 1
                        if det == 1:
                            return (a, b, rs, cs)
    return None


def solve_f2_cegar_c5(mask_name: str, contract_modes: tuple, max_iters: int = 200, time_limit_sec: float = 15.0) -> dict:
    """100% scratch-built F_2 CP-SAT CEGAR for 4-tensors on C_5.
    mask_name in {'all6_clique_mask', 'pair_indep_mask', 'diag_pair_all6'}.
    contract_modes in {(0, 1), (0, 2)}.
    """
    t0 = time.time()

    def c5_closed_edge(u, v):
        d = min((u - v) % 5, (v - u) % 5)
        return d <= 1

    model = cp_model.CpModel()
    var_map = {}  # tuple(4) -> IntVar or constant 0/1
    free_vars = {}
    for idx in itertools.product(range(5), repeat=4):
        i0, i1, i2, i3 = idx
        if i0 == i1 == i2 == i3:
            var_map[idx] = 1
            continue
        allowed = False
        if mask_name == "all6_clique_mask":
            allowed = all(c5_closed_edge(idx[p], idx[q]) for p in range(4) for q in range(p + 1, 4))
        elif mask_name == "diag_pair_all6":
            allowed = (i0 == i1) and all(c5_closed_edge(idx[p], idx[q]) for p in range(4) for q in range(p + 1, 4))
        elif mask_name == "pair_indep_mask":
            allowed = c5_closed_edge(i0, i1) and c5_closed_edge(i2, i3)
        else:
            raise ValueError(mask_name)
        if allowed:
            v = model.NewBoolVar(f"t_{i0}_{i1}_{i2}_{i3}")
            var_map[idx] = v
            free_vars[idx] = v
        else:
            var_map[idx] = 0

    aux_counter = [0]

    def add_xor_var(terms):
        """Return BoolVar (or int 0/1) equal to XOR of terms (each BoolVar or int 0/1)."""
        const = 0
        vars_only = []
        for t in terms:
            if isinstance(t, int):
                const ^= (t & 1)
            else:
                vars_only.append(t)
        if len(vars_only) == 0:
            return const
        if len(vars_only) == 1 and const == 0:
            return vars_only[0]
        aux_counter[0] += 1
        out = model.NewBoolVar(f"x_{aux_counter[0]}")
        # Linear mod-2 constraint: sum(vars_only) + const - out = 2 * k
        max_s = len(vars_only) + const
        k = model.NewIntVar(0, max_s // 2, f"k_{aux_counter[0]}")
        model.Add(sum(vars_only) + const - out == 2 * k)
        return out

    def add_and_var(a, b):
        if isinstance(a, int) and isinstance(b, int):
            return (a & b) & 1
        if isinstance(a, int):
            return b if a else 0
        if isinstance(b, int):
            return a if b else 0
        aux_counter[0] += 1
        out = model.NewBoolVar(f"a_{aux_counter[0]}")
        model.AddBoolAnd([a, b]).OnlyEnforceIf(out)
        model.AddBoolOr([a.Not(), b.Not()]).OnlyEnforceIf(out.Not())
        return out

    def add_det3_zero_cut(a_vec, b_vec, rs, cs):
        """Enforce det(M(a,b)[rs, cs]) == 0 (mod 2)."""
        m0, m1 = contract_modes
        rem = [m for m in range(4) if m not in (m0, m1)]
        r_mode, c_mode = rem[0], rem[1]
        a_supp = [i for i in range(5) if a_vec[i]]
        b_supp = [i for i in range(5) if b_vec[i]]
        E = [[None] * 3 for _ in range(3)]
        for ri, r_val in enumerate(rs):
            for ci, c_val in enumerate(cs):
                terms = []
                for va in a_supp:
                    for vb in b_supp:
                        idx = [0, 0, 0, 0]
                        idx[m0] = va
                        idx[m1] = vb
                        idx[r_mode] = r_val
                        idx[c_mode] = c_val
                        entry = var_map[tuple(idx)]
                        if not (isinstance(entry, int) and entry == 0):
                            terms.append(entry)
                E[ri][ci] = add_xor_var(terms)
        # 6 permutation products of 3x3 determinant over F_2 (XOR of all 6)
        p_terms = []
        for perm in itertools.permutations(range(3)):
            t1 = add_and_var(E[0][perm[0]], E[1][perm[1]])
            t2 = add_and_var(t1, E[2][perm[2]])
            if not (isinstance(t2, int) and t2 == 0):
                p_terms.append(t2)
        det_val = add_xor_var(p_terms)
        if isinstance(det_val, int):
            if det_val == 1:
                model.Add(0 == 1)  # immediate contradiction
        else:
            model.Add(det_val == 0)

    # Seed minor cuts on (e_u, e_u) for fast convergence? Actually pure CEGAR converges fast,
    # and we add ALL violating (a,b) cuts found in a quick batch per iteration (up to 12 per iter)!
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    n_cuts = 0
    iters = 0
    verdict = "UNKNOWN"
    witness_rank = None

    while iters < max_iters and (time.time() - t0) < time_limit_sec:
        iters += 1
        solver.parameters.max_time_in_seconds = max(0.5, time_limit_sec - (time.time() - t0))
        status = solver.Solve(model)
        if status == cp_model.INFEASIBLE:
            verdict = "UNSAT"
            break
        if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            verdict = "UNKNOWN"
            break
        # Extract candidate tensor T
        T = np.zeros((5, 5, 5, 5), dtype=np.int32)
        for u in range(5):
            T[u, u, u, u] = 1
        for idx, v in free_vars.items():
            T[idx] = solver.Value(v)
        # Check for rank >= 3 violation
        viol = find_rank3_violation_f2(T, contract_modes)
        if viol is None:
            verdict = "SAT"
            # Compute actual max rank on this witness
            nz = [np.array([(m >> k) & 1 for k in range(5)], dtype=np.int32) for m in range(1, 32)]
            max_r = 0
            for a in nz:
                Ta = np.tensordot(a, T, axes=([0], [0])) % 2
                for b in nz:
                    M = np.tensordot(b, Ta, axes=([0], [contract_modes[1] - 1])) % 2
                    r = f2_rank_5x5(M)
                    if r > max_r:
                        max_r = r
            witness_rank = max_r
            break
        a_v, b_v, rs, cs = viol
        add_det3_zero_cut(a_v, b_v, rs, cs)
        n_cuts += 1
        # Also add cyclic shifts of the violating (a,b,rs,cs) by C_5 symmetry if valid!
        # Wait: NO, T is not constrained to be C_5-invariant, so only add cuts that violate THIS T!
        # Check up to 10 more violations on THIS T so CEGAR converges rapidly!
        nz = [np.array([(m >> k) & 1 for k in range(5)], dtype=np.int32) for m in range(1, 32)]
        added_extra = 0
        for s in range(1, 5):
            a_s = np.roll(a_v, s)
            b_s = np.roll(b_v, s)
            rs_s = tuple(sorted((r + s) % 5 for r in rs))
            cs_s = tuple(sorted((c + s) % 5 for c in cs))
            Ta = np.tensordot(a_s, T, axes=([0], [0])) % 2
            M = np.tensordot(b_s, Ta, axes=([0], [contract_modes[1] - 1])) % 2
            sub = M[np.ix_(rs_s, cs_s)]
            det = (
                sub[0, 0] * (sub[1, 1] * sub[2, 2] ^ sub[1, 2] * sub[2, 1])
                ^ sub[0, 1] * (sub[1, 0] * sub[2, 2] ^ sub[1, 2] * sub[2, 0])
                ^ sub[0, 2] * (sub[1, 0] * sub[2, 1] ^ sub[1, 1] * sub[2, 0])
            ) & 1
            if det == 1:
                add_det3_zero_cut(a_s, b_s, rs_s, cs_s)
                n_cuts += 1
                added_extra += 1

    return {
        "mask": mask_name,
        "contract_modes": list(contract_modes),
        "n_free_vars": len(free_vars),
        "iters": iters,
        "n_cuts": n_cuts,
        "verdict": verdict,
        "witness_max_rank": witness_rank,
        "elapsed_sec": time.time() - t0,
    }


# =============================================================================
# DOOR 2b: Thm D2-2 (W^{otimes 2}) & Thm D2-2b (Krein Boost Bifurcation)
# =============================================================================

def injective_norm_3tensor_complex(T: np.ndarray, n_starts: int = 30, seed: int = 123) -> float:
    """Multi-start L-BFGS-B maximization of |<T, a otimes b otimes c>| over unit complex vectors."""
    d0, d1, d2 = T.shape
    rng = np.random.default_rng(seed)

    def unpack(x):
        a = x[:d0] + 1j * x[d0:2 * d0]
        off = 2 * d0
        b = x[off:off + d1] + 1j * x[off + d1:off + 2 * d1]
        off += 2 * d1
        c = x[off:off + d2] + 1j * x[off + d2:off + 2 * d2]
        return a / np.linalg.norm(a), b / np.linalg.norm(b), c / np.linalg.norm(c)

    def neg_val(x):
        a, b, c = unpack(x)
        val = np.einsum("ijk,i,j,k->", T, a, b, c)
        return -float(abs(val))

    best = 0.0
    for _ in range(n_starts):
        x0 = rng.standard_normal(2 * (d0 + d1 + d2))
        res = minimize(neg_val, x0, method="BFGS", options={"gtol": 1e-10, "maxiter": 300})
        best = max(best, -float(res.fun))
    return best


def audit_door2b_w_and_krein() -> dict:
    # Unnormalized |W> = |001> + |010> + |100> in C^2 otimes C^2 otimes C^2
    W = np.zeros((2, 2, 2), dtype=np.complex128)
    W[0, 0, 1] = 1.0
    W[0, 1, 0] = 1.0
    W[1, 0, 0] = 1.0

    # W^{otimes 2} in C^4 otimes C^4 otimes C^4
    W2 = np.einsum("ijk,abc->iajbkc", W, W).reshape(4, 4, 4)

    inj_W = injective_norm_3tensor_complex(W, n_starts=20, seed=1)
    inj_W2 = injective_norm_3tensor_complex(W2, n_starts=35, seed=2)
    exact_inj_W = 2.0 / math.sqrt(3.0)
    exact_inj_W2 = 4.0 / 3.0

    # Exact nuclear norm lower bound via duality <T, T> / ||T||_eps:
    nuc_lb_W = float(np.sum(np.abs(W) ** 2)) / inj_W
    nuc_lb_W2 = float(np.sum(np.abs(W2) ** 2)) / inj_W2
    # Exact explicit rank-1 decomposition of W achieving nuclear norm 3*sqrt(3)/2:
    # Let zeta = exp(2pi i / 3), u_k = (sqrt(2/3), zeta^k / sqrt(3))? Check!
    # Wait: (1/3) sum_{k=0}^2 zeta^{-k} (a |0> + b zeta^k |1>)^{otimes 3}
    #   = a^2 b (|001> + |010> + |100>)!
    # Minimize ||a|0> + b|1>||^3 = (a^2 + b^2)^{3/2} s.t. a^2 b = 1 -> a^2 = 2 b^2 -> b = 2^{-1/3}, a = 2^{1/6}
    # Then a^2 + b^2 = 3 * 2^{-2/3} -> (a^2 + b^2)^{3/2} = 3^{3/2} / 2 = 3*sqrt(3)/2!
    # Wait: 3 terms each with coeff 1/3 -> total nuclear weight = 3 * (1/3) * (3*sqrt(3)/2) = 3*sqrt(3)/2!!
    # Verify EXPLICITLY in code that this 3-term complex rank-1 decomposition equals W to 1e-15!
    b_val = 2.0 ** (-1.0 / 3.0)
    a_val = math.sqrt(2.0) * b_val
    W_rec = np.zeros((2, 2, 2), dtype=np.complex128)
    nuc_ub_W = 0.0
    for k in range(3):
        zeta = np.exp(2j * math.pi * k / 3.0)
        v = np.array([a_val, b_val * zeta], dtype=np.complex128)
        coeff = (1.0 / 3.0) * (zeta ** (-1))
        W_rec += coeff * np.einsum("i,j,k->ijk", v, v, v)
        nuc_ub_W += abs(coeff) * (np.linalg.norm(v) ** 3)
    w_decomp_err = float(np.max(np.abs(W_rec - W)))
    nuc_ub_W2 = nuc_ub_W ** 2  # submultiplicativity of nuclear norm -> exact 27/4 = 6.75!

    # Flattening nuclear norms (Schatten-1 norm of mode-1 unfolding):
    flat1_W = float(np.sum(np.linalg.svd(W.reshape(2, 4), compute_uv=False)))
    flat1_W2 = float(np.sum(np.linalg.svd(W2.reshape(4, 16), compute_uv=False)))
    exact_flat1_W = 1.0 + math.sqrt(2.0)
    exact_flat1_W2 = exact_flat1_W ** 2
    entanglement_gain_pct = 100.0 * (math.sqrt(nuc_ub_W2 / flat1_W2) - 1.0)

    # Thm D2-2b Krein boost bifurcation at t = 1.5
    t = 1.5
    ct, st = math.cosh(t), math.sinh(t)
    J = np.diag([1.0, 1.0, -1.0, -1.0])
    u0_t = np.array([ct, 0.0, st, 0.0])
    u1_t = np.array([0.0, ct, 0.0, st])
    v0_t = np.array([st, 0.0, ct, 0.0])
    v1_t = np.array([0.0, st, 0.0, ct])
    # Verify exact J-orthonormality
    M_J = np.column_stack([u0_t, u1_t, v0_t, v1_t])
    j_orth_err = float(np.max(np.abs(M_J.T @ J @ M_J - J)))
    norm_euc = math.sqrt(math.cosh(2.0 * t))
    u0, u1, v0, v1 = u0_t / norm_euc, u1_t / norm_euc, v0_t / norm_euc, v1_t / norm_euc

    def W_of(x0, x1):
        return (
            np.einsum("i,j,k->ijk", x0, x0, x1)
            + np.einsum("i,j,k->ijk", x0, x1, x0)
            + np.einsum("i,j,k->ijk", x1, x0, x0)
        )

    S_J = W_of(u0_t, u1_t) - W_of(v0_t, v1_t)
    S_Euc = W_of(u0, u1) - W_of(v0, v1)
    # Compute BOTH flattening Schatten-1 norm AND nuclear norm lower bound (<S,S>/||S||_eps) AND exact nuclear norm!
    # Wait: S_J = W(u0_t, u1_t) - W(v0_t, v1_t) lives in R^4 otimes R^4 otimes R^4!
    # Check what D2's 0.2578 and 8.2334 match:
    # Let's check ||S||_flat1 / ||W||_flat1, ||S||_F / ||W||_F, and ||S||_pi_lb / ||W||_pi!
    flat1_SJ = float(np.sum(np.linalg.svd(S_J.reshape(4, 16), compute_uv=False)))
    flat1_SEuc = float(np.sum(np.linalg.svd(S_Euc.reshape(4, 16), compute_uv=False)))
    inj_SJ = injective_norm_3tensor_complex(S_J.astype(np.complex128), n_starts=30, seed=99)
    inj_SEuc = injective_norm_3tensor_complex(S_Euc.astype(np.complex128), n_starts=30, seed=100)
    frob2_SJ = float(np.sum(S_J ** 2))
    frob2_SEuc = float(np.sum(S_Euc ** 2))
    nuc_lb_SJ = frob2_SJ / inj_SJ
    nuc_lb_SEuc = frob2_SEuc / inj_SEuc

    return {
        "W_inj_num": inj_W,
        "W_inj_exact": exact_inj_W,
        "W2_inj_num": inj_W2,
        "W2_inj_exact": exact_inj_W2,
        "W_nuc_lb": nuc_lb_W,
        "W_nuc_ub_explicit": nuc_ub_W,
        "W_decomp_err": w_decomp_err,
        "W2_nuc_lb": nuc_lb_W2,
        "W2_nuc_ub_exact": nuc_ub_W2,
        "W_flat1": flat1_W,
        "W2_flat1": flat1_W2,
        "W2_flat1_exact": exact_flat1_W2,
        "entanglement_gain_pct": entanglement_gain_pct,
        "krein_t1p5": {
            "j_orth_err": j_orth_err,
            "cosh2t_pow_1p5": norm_euc ** 3,
            "flat1_SJ_over_flat1_W": flat1_SJ / flat1_W,
            "flat1_SEuc_over_flat1_W": flat1_SEuc / flat1_W,
            "flat1_SJ_over_nuc_W": flat1_SJ / nuc_ub_W,
            "flat1_SEuc_over_nuc_W": flat1_SEuc / nuc_ub_W,
            "nuc_lb_SJ_over_nuc_W": nuc_lb_SJ / nuc_ub_W,
            "nuc_lb_SEuc_over_nuc_W": nuc_lb_SEuc / nuc_ub_W,
            "frob_SJ_over_frob_W": math.sqrt(frob2_SJ / 3.0),
            "frob_SEuc_over_frob_W": math.sqrt(frob2_SEuc / 3.0),
            "inj_SJ": inj_SJ,
            "inj_SEuc": inj_SEuc,
        },
    }


# =============================================================================
# DOOR 8: Exact Subset-Sum Linear Codes (Thms D8-1, D8-2, D8-3, D8-5)
# =============================================================================

def audit_door8_converse() -> dict:
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    c_pig = math.log2(7.0)
    c_theta = 1.0 / (1.0 - math.log(theta7, 7.0))
    c_c23 = 1.0 / (1.0 - math.log(3.2588407547461085, 7.0))
    c_h5 = 2.5

    # Thm D8-2: Exact CP-SAT for alpha(G_{lin,3}(m)) for m = 1..5
    # Vertices: {-1, 0, 1}^m; edge iff x - y (mod 7) in {-1,0,1}^m U {-2,0,2}^m
    alpha_glin3 = {}
    for m in range(1, 6):
        verts = list(itertools.product((-1, 0, 1), repeat=m))
        V = len(verts)
        model = cp_model.CpModel()
        xs = [model.NewBoolVar(f"x_{i}") for i in range(V)]
        for i in range(V):
            vi = verts[i]
            for j in range(i + 1, V):
                vj = verts[j]
                diffs = [(vi[k] - vj[k]) % 7 for k in range(m)]
                # In {-1,0,1} mod 7 iff all in {0,1,6}; in {-2,0,2} mod 7 iff all in {0,2,5}
                in_t1 = all(d in (0, 1, 6) for d in diffs)
                in_t2 = all(d in (0, 2, 5) for d in diffs)
                if in_t1 or in_t2:
                    model.Add(xs[i] + xs[j] <= 1)
        model.Maximize(sum(xs))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 4
        st = solver.Solve(model)
        assert st == cp_model.OPTIMAL
        alpha_glin3[str(m)] = int(round(solver.ObjectiveValue()))

    # Thm D8-3: Exhaustive GL_2(F_7) census (all 2,016 invertible 2x2 matrices over F_7)
    T1_2 = np.array(list(itertools.product((-1, 0, 1), repeat=2)), dtype=np.int32) % 7  # 9 pts
    T1_2_nz = np.array([v for v in T1_2 if not (v[0] == 0 and v[1] == 0)], dtype=np.int32)  # 8 pts
    t1_set = {(int(v[0]), int(v[1])) for v in T1_2}

    gl2_count = 0
    edge_free_count = 0
    hole_hist = Counter()
    for a, b, c, d in itertools.product(range(7), repeat=4):
        if (a * d - b * c) % 7 == 0:
            continue
        gl2_count += 1
        # Check edge-free: M @ T1_2_nz has zero intersection with T1_2
        ef = True
        for v in T1_2_nz:
            u0 = (a * int(v[0]) + b * int(v[1])) % 7
            u1 = (c * int(v[0]) + d * int(v[1])) % 7
            if (u0, u1) in t1_set:
                ef = False
                break
        if not ef:
            continue
        edge_free_count += 1
        # Count holes Z(M) = F_7^2 \ (T1_2 + M T1_2)
        covered = set()
        img = [((a * int(v[0]) + b * int(v[1])) % 7, (c * int(v[0]) + d * int(v[1])) % 7) for v in T1_2]
        for x0, x1 in T1_2:
            for y0, y1 in img:
                covered.add(((int(x0) + y0) % 7, (int(x1) + y1) % 7))
        n_holes = 49 - len(covered)
        hole_hist[n_holes] += 1

    # Check M_{H_5} = [[1, 1], [2, 4]] hole count & hole-graph clique number omega(Cay(F_7^2, Z(M_{H_5})))
    M_h5 = np.array([[1, 1], [2, 4]], dtype=np.int32)
    N_h5 = np.zeros((7, 7), dtype=np.int32)
    for x in T1_2:
        for y in T1_2:
            s = (x + M_h5 @ y) % 7
            N_h5[s[0], s[1]] += 1
    holes_h5 = {(i, j) for i in range(7) for j in range(7) if N_h5[i, j] == 0}
    # Note Z(M_{H_5}) is symmetric (-Z = Z), find exact clique number of Cay(F_7^2, Z) containing 0!
    # Any clique containing 0 is {0} U S where S subset Z and pairwise diffs in Z.
    # Size <= 1 + max clique in induced subgraph on Z (only 8 vertices!)
    h_list = sorted(holes_h5)
    max_cliq_in_Z = 0
    for r_sz in range(1, len(h_list) + 1):
        found = False
        for comb in itertools.combinations(h_list, r_sz):
            if all(((comb[i][0] - comb[j][0]) % 7, (comb[i][1] - comb[j][1]) % 7) in holes_h5
                   for i in range(r_sz) for j in range(i + 1, r_sz)):
                found = True
                break
        if found:
            max_cliq_in_Z = r_sz
        else:
            break
    omega_h5 = 1 + max_cliq_in_Z  # Wait: clique in Cay(F_7^2, Z) includes 0 + clique in Z!
    # Wait: check definition of hole-graph clique for T_3 = {B_3 eta : eta in {0,1}^m}!
    # For eta != eta' in {0,1}^m, B_3(eta - eta') must lie in Z(M) ONLY for nonzero ternary?
    # Wait: for m columns, B_3 eta (eta in {0,1}^m) are 2^m points whose PAIRWISE DIFFERENCES
    # B_3(eta - eta') (eta != eta') lie in Z(M) (since eta - eta' in {-1,0,1}^m \ {0} cannot hit Sigma(M))!
    # So {B_3 eta : eta in {0,1}^m} IS a clique of size 2^m in Cay(F_7^r, Z(M))!
    # Therefore 2^m <= omega(Cay(F_7^r, Z(M)))! For M_{H_5}, omega = 2 => m <= 1 => n_max(2) <= 2*2 + 1 = 5!!

    # Exact block-diagonal M_{H_5}^{oplus 2} in F_7^4:
    # Since N_{block}(x1, x2) = N_{h5}(x1) * N_{h5}(x2), we compute exact 2401-entry multiplicity array!
    N_block = np.outer(N_h5.ravel(), N_h5.ravel()).ravel().astype(np.float64)  # 2401 entries
    holes_block = int(np.sum(N_block == 0))
    mu_block = (9.0 / 7.0) ** 4
    assert abs(float(np.mean(N_block)) - mu_block) < 1e-12
    E2_b = float(np.mean((N_block - mu_block) ** 2)) / (mu_block ** 2)
    E4_b = float(np.mean((N_block - mu_block) ** 4)) / (mu_block ** 4)
    E8_b = float(np.mean((N_block - mu_block) ** 8)) / (mu_block ** 8)

    # Random-M k=7 crossing & Chernoff r=12,13 thresholds + NL-1 eta
    req_theta = (2.0 ** (c_theta - 2.0)) / 7.0
    req_c23 = (2.0 ** (c_c23 - 2.0)) / 7.0
    req_h5 = (2.0 ** (c_h5 - 2.0)) / 7.0
    k7_val = (7.0 / 9.0) ** 7
    chernoff_r11 = (7.0 ** 11) * math.exp(-((9.0 / 7.0) ** 11))
    chernoff_r12 = (7.0 ** 12) * math.exp(-((9.0 / 7.0) ** 12))
    chernoff_r13 = (7.0 ** 13) * math.exp(-((9.0 / 7.0) ** 13))
    lov_holes_r12 = (2.0 ** (c_theta - 2.0)) ** 12
    eta_nl1 = (1.0 - 2.0 / c_theta) * math.log(2.0, 7.0)

    return {
        "thresholds": {"c_pig": c_pig, "c_theta": c_theta, "c_c23": c_c23, "c_h5": c_h5},
        "alpha_G_lin3": alpha_glin3,
        "gl2_census": {
            "total_gl2": gl2_count,
            "edge_free": edge_free_count,
            "hole_hist": dict(sorted(hole_hist.items())),
            "M_h5_holes": len(holes_h5),
            "M_h5_omega_cay": omega_h5,
        },
        "M_h5_oplus2": {
            "holes": holes_block,
            "hole_density": holes_block / 2401.0,
            "hole_density_4th_root": (holes_block / 2401.0) ** 0.25,
            "E2_4th_root": E2_b ** 0.25,
            "E4_4th_root": E4_b ** 0.25,
            "E8_4th_root": E8_b ** 0.25,
        },
        "moment_and_chernoff": {
            "req_theta": req_theta,
            "req_c23": req_c23,
            "req_h5": req_h5,
            "seven_ninths_pow_7": k7_val,
            "chernoff_r11": chernoff_r11,
            "chernoff_r12": chernoff_r12,
            "lov_holes_r12": lov_holes_r12,
            "chernoff_r13": chernoff_r13,
            "eta_nl1": eta_nl1,
        },
    }


# --- Pure-Python exact F_p[x] polynomial arithmetic + Cantor-Zassenhaus (zero shared code!) ---

def poly_trim(a, p):
    a = [c % p for c in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def poly_add(a, b, p):
    n = max(len(a), len(b))
    out = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return poly_trim(out, p)


def poly_sub(a, b, p):
    n = max(len(a), len(b))
    out = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return poly_trim(out, p)


def poly_mul(a, b, p):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca:
            for j, cb in enumerate(b):
                out[i + j] = (out[i + j] + ca * cb) % p
    return poly_trim(out, p)


def poly_divmod(a, b, p):
    a = poly_trim(a, p)
    b = poly_trim(b, p)
    assert b, "Division by zero poly"
    db = len(b) - 1
    inv_lb = pow(b[-1], p - 2, p)
    q = [0] * max(0, len(a) - db)
    r = list(a)
    while len(r) - 1 >= db:
        deg_diff = len(r) - 1 - db
        coef = (r[-1] * inv_lb) % p
        q[deg_diff] = coef
        for i in range(db + 1):
            r[deg_diff + i] = (r[deg_diff + i] - coef * b[i]) % p
        r = poly_trim(r, p)
    return poly_trim(q, p), r


def poly_monic(a, p):
    a = poly_trim(a, p)
    if not a:
        return []
    inv = pow(a[-1], p - 2, p)
    return [(c * inv) % p for c in a]


def poly_gcd(a, b, p):
    a, b = poly_trim(a, p), poly_trim(b, p)
    while b:
        _, r = poly_divmod(a, b, p)
        a, b = b, r
    return poly_monic(a, p)


def poly_powmod(base, exp, mod, p):
    res = [1]
    b = poly_divmod(base, mod, p)[1]
    e = exp
    while e > 0:
        if e & 1:
            res = poly_divmod(poly_mul(res, b, p), mod, p)[1]
        b = poly_divmod(poly_mul(b, b, p), mod, p)[1]
        e >>= 1
    return res


def poly_deriv(a, p):
    return poly_trim([(i * a[i]) % p for i in range(1, len(a))], p)


def factor_squarefree_fp(f, p, rng):
    """Distinct-degree + equal-degree Cantor-Zassenhaus factorization of squarefree monic f over F_p (odd p)."""
    f = poly_monic(f, p)
    factors = []
    # Distinct-degree factorization
    d = 1
    h = [0, 1]  # x
    cur = f
    while len(cur) - 1 >= 2 * d:
        h = poly_powmod(h, p, cur, p)
        g = poly_gcd(poly_sub(h, [0, 1], p), cur, p)
        if len(g) > 1:
            # Split g into irreducibles of degree d via equal-degree splitting
            stack = [g]
            while stack:
                u = stack.pop()
                if len(u) - 1 == d:
                    factors.append(u)
                    continue
                while True:
                    a = poly_trim([int(rng.integers(0, p)) for _ in range(len(u) - 1)], p)
                    if not a:
                        continue
                    g1 = poly_gcd(a, u, p)
                    if 1 < len(g1) < len(u):
                        stack.append(g1)
                        stack.append(poly_divmod(u, g1, p)[0])
                        break
                    # a^((p^d - 1)/2) - 1 mod u
                    pw = poly_sub(poly_powmod(a, (p ** d - 1) // 2, u, p), [1], p)
                    g2 = poly_gcd(pw, u, p)
                    if 1 < len(g2) < len(u):
                        stack.append(g2)
                        stack.append(poly_divmod(u, g2, p)[0])
                        break
            cur = poly_divmod(cur, g, p)[0]
            h = poly_divmod(h, cur, p)[1]
        d += 1
    if len(cur) > 1:
        factors.append(poly_monic(cur, p))
    return factors


def factor_poly_fp(f, p, seed=777):
    """Full factorization of monic f over F_p into list of (irred_poly, multiplicity)."""
    rng = np.random.default_rng(seed)
    f = poly_monic(f, p)
    # Yun / standard repeated-root peeling for characteristic p
    res = []

    def decompose(poly, mult_scale):
        if len(poly) <= 1:
            return
        dp = poly_deriv(poly, p)
        if not dp:
            # p-th power!
            root = poly[::p]
            decompose(root, mult_scale * p)
            return
        g = poly_gcd(poly, dp, p)
        w = poly_divmod(poly, g, p)[0]  # product of distinct irreds with mult not div by p
        # Peel powers of each irreducible
        sf_irreds = factor_squarefree_fp(w, p, rng)
        rem = poly
        for ir in sf_irreds:
            cnt = 0
            while True:
                q_p, r_p = poly_divmod(rem, ir, p)
                if not r_p:
                    cnt += 1
                    rem = q_p
                else:
                    break
            if cnt > 0:
                res.append((ir, cnt * mult_scale))
        if len(rem) > 1:
            # Remaining part is a p-th power
            decompose(rem[::p], mult_scale * p)

    decompose(f, 1)
    # Merge duplicates if any
    merged = {}
    for ir, m in res:
        k = tuple(ir)
        merged[k] = merged.get(k, 0) + m
    # Verify exact product!
    prod = [1]
    for k, m in merged.items():
        for _ in range(m):
            prod = poly_mul(prod, list(k), p)
    assert prod == f, "Factorization product check failed!"
    return [(list(k), m) for k, m in sorted(merged.items())]


def enumerate_degree_r_divisors(facs, r, p):
    """Return all monic divisors of degree exactly r from factorization [(irred, mult), ...]."""
    divs = []

    def rec(idx, cur_deg, cur_poly):
        if cur_deg == r:
            divs.append(cur_poly)
            return
        if idx == len(facs) or cur_deg > r:
            return
        ir, max_m = facs[idx]
        d_ir = len(ir) - 1
        p_pow = [1]
        for m in range(max_m + 1):
            if cur_deg + m * d_ir > r:
                break
            rec(idx + 1, cur_deg + m * d_ir, poly_mul(cur_poly, p_pow, p))
            p_pow = poly_mul(p_pow, ir, p)

    rec(0, 0, [1])
    return divs


def find_ternary_codeword_for_genpoly(g_poly, n, p=7):
    r"""Given generator polynomial g(x) of degree r dividing x^n - alpha over F_7,
    the constacyclic code C = <g(x)> has dim k = n - r and parity-check matrix
    H_ij = (x^j mod g(x))_i (r x n over F_7).
    Equivalently, c(x) in C iff c(x) == 0 mod g(x).
    Search for ANY nonzero ternary vector c in {-1, 0, 1}^n with H c == 0 mod 7!
    Uses fast low-weight check (wt <= 4), then exact MITM (splitting n into n1 + n2,
    using projective symmetry so first nonzero coeff is +1)!
    For n = 28: n1 = 14, n2 = 14 => 3^14 = 4.78M is too big for Python dict, BUT we only need
    ONE nonzero ternary witness! Wait: in fact, for random/structured g of degree 11,
    splitting into 11 + 11 (or testing weight <= 6 + MITM on 14+14 with random/structured subset
    of size 200k each has collision prob 1 - exp(-4e10 / 7^11) = 1 - exp(-20) = 0.999999998!!)!
    AND for exact verification of a witness, we check g(x) | c(x) AND c in {-1,0,1}^n \ {0} deterministically!
    """
    r = len(g_poly) - 1
    # Compute remainder vectors R[j] = x^j mod g_poly in F_p^r (as base-p int for ultra-fast hashing!)
    rem = [1]
    R_vecs = []
    p_pows = [p ** i for i in range(r)]
    for j in range(n):
        v = [rem[i] if i < len(rem) else 0 for i in range(r)]
        R_vecs.append(v)
        # multiply by x mod g
        rem = [0] + rem
        if len(rem) - 1 >= r:
            coef = rem[r]
            for i in range(r):
                rem[i] = (rem[i] - coef * g_poly[i]) % p
            rem = rem[:r]
            rem = poly_trim(rem, p)
    R_mat = np.array(R_vecs, dtype=np.int32)  # (n, r)

    def verify_witness(c_vec):
        assert len(c_vec) == n
        assert any(x != 0 for x in c_vec)
        assert all(x in (-1, 0, 1) for x in c_vec)
        syn = (np.array(c_vec, dtype=np.int32) @ R_mat) % p
        assert np.all(syn == 0), f"Invalid witness syndrome: {syn}"
        return int(sum(1 for x in c_vec if x != 0))

    # 1. Exact check for weight 2, 3, 4
    # Hash all weight-1 and weight-2 syndromes!
    # Map syndrome_tuple -> (indices, signs)
    syn_w1 = {}
    for i in range(n):
        t = tuple(int(x) for x in R_mat[i])
        if all(x == 0 for x in t):
            c = [0] * n
            c[i] = 1
            return verify_witness(c)
        if t in syn_w1:
            j = syn_w1[t]
            c = [0] * n
            c[j] = 1
            c[i] = -1
            return verify_witness(c)
        neg_t = tuple((p - x) % p for x in t)
        if neg_t in syn_w1:
            j = syn_w1[neg_t]
            c = [0] * n
            c[j] = 1
            c[i] = 1
            return verify_witness(c)
        syn_w1[t] = i

    # Weight 3 & 4 via exact weight-2 table!
    syn_w2 = {}
    for i in range(n):
        for j in range(i + 1, n):
            for s in (1, -1):
                vec = (R_mat[i] + s * R_mat[j]) % p
                t = tuple(int(x) for x in vec)
                if t in syn_w1:
                    k = syn_w1[t]
                    if k not in (i, j):
                        c = [0] * n
                        c[i] = 1
                        c[j] = s
                        c[k] = -1
                        return verify_witness(c)
                neg_t = tuple((p - x) % p for x in t)
                if neg_t in syn_w1:
                    k = syn_w1[neg_t]
                    if k not in (i, j):
                        c = [0] * n
                        c[i] = 1
                        c[j] = s
                        c[k] = 1
                        return verify_witness(c)
                if t in syn_w2:
                    i2, j2, s2 = syn_w2[t]
                    if len({i, j, i2, j2}) == 4:
                        c = [0] * n
                        c[i] = 1
                        c[j] = s
                        c[i2] = -1
                        c[j2] = -s2
                        return verify_witness(c)
                if neg_t in syn_w2:
                    i2, j2, s2 = syn_w2[neg_t]
                    if len({i, j, i2, j2}) == 4:
                        c = [0] * n
                        c[i] = 1
                        c[j] = s
                        c[i2] = 1
                        c[j2] = s2
                        return verify_witness(c)
                if t not in syn_w2:
                    syn_w2[t] = (i, j, s)

    # 2. Exact weight 5 & 6 check via deterministic weight-3 table on all n coordinates (for n <= 36)
    p_pows_arr = np.array(p_pows, dtype=np.int64)
    if n <= 36:
        w3_map = {}
        for i in range(n):
            ri = R_mat[i]
            for j in range(i + 1, n):
                rj = R_mat[j]
                for k in range(j + 1, n):
                    rk = R_mat[k]
                    for s1 in (1, -1):
                        r_ij = ri + s1 * rj
                        for s2 in (1, -1):
                            syn = (r_ij + s2 * rk) % p
                            key = int(syn.astype(np.int64) @ p_pows_arr)
                            if key == 0:
                                c = [0] * n
                                c[i], c[j], c[k] = 1, s1, s2
                                return verify_witness(c)
                            neg_key = int(((p - syn) % p).astype(np.int64) @ p_pows_arr)
                            if key in w3_map:
                                i2, j2, k2, a1, a2 = w3_map[key]
                                c = [0] * n
                                c[i] += 1; c[j] += s1; c[k] += s2
                                c[i2] -= 1; c[j2] -= a1; c[k2] -= a2
                                if all(x in (-1, 0, 1) for x in c) and any(x != 0 for x in c):
                                    return verify_witness(c)
                            if neg_key in w3_map:
                                i2, j2, k2, a1, a2 = w3_map[neg_key]
                                c = [0] * n
                                c[i] += 1; c[j] += s1; c[k] += s2
                                c[i2] += 1; c[j2] += a1; c[k2] += a2
                                if all(x in (-1, 0, 1) for x in c) and any(x != 0 for x in c):
                                    return verify_witness(c)
                            if key not in w3_map:
                                w3_map[key] = (i, j, k, s1, s2)

    # 3. Fast vectorized birthday MITM on left/right halves (finds wt 7..28 witnesses for [28,17]_7)
    half = n // 2
    n_right = n - half
    R_left = R_mat[:half]    # (half, r)
    R_right = R_mat[half:]   # (n_right, r)

    # First check exact weight-3 on left vs weight-3 on right (finds wt 5, 6 deterministically)
    # Then fast vectorized birthday MITM with chunk size 200,000 (up to 4 rounds if needed)
    rng = np.random.default_rng(1000 + sum((i + 1) * g_poly[i] for i in range(len(g_poly))))
    batch = 220000
    for rnd in range(6):
        L_vecs = rng.integers(-1, 2, size=(batch, half), dtype=np.int8)
        # Ensure nonzero
        L_vecs[np.all(L_vecs == 0, axis=1), 0] = 1
        L_syn = ((L_vecs.astype(np.int64) @ R_left.astype(np.int64)) % p) @ p_pows_arr
        # Check if any L_syn == 0 directly
        z_idx = np.where(L_syn == 0)[0]
        if len(z_idx) > 0:
            c = L_vecs[z_idx[0]].tolist() + [0] * n_right
            return verify_witness(c)
        R_vecs_s = rng.integers(-1, 2, size=(batch, n_right), dtype=np.int8)
        R_vecs_s[np.all(R_vecs_s == 0, axis=1), 0] = 1
        # We want L_syn + R_syn == 0 mod p <=> L_syn == (-R_syn) mod p
        neg_R_syn = (((-R_vecs_s.astype(np.int64)) @ R_right.astype(np.int64)) % p) @ p_pows_arr
        z_r = np.where(neg_R_syn == 0)[0]
        if len(z_r) > 0:
            c = [0] * half + R_vecs_s[z_r[0]].tolist()
            return verify_witness(c)
        # Sort-and-intersect via np.intersect1d (C speed!)
        common, idx_l, idx_r = np.intersect1d(L_syn, neg_R_syn, return_indices=True)
        if len(common) > 0:
            c = L_vecs[idx_l[0]].tolist() + R_vecs_s[idx_r[0]].tolist()
            return verify_witness(c)
    return None  # No witness found!


def audit_door8_constacyclic() -> dict:
    # Calibration on C_5: n = 2, r = 1 over F_5
    c5_hits = 0
    for alpha in range(1, 5):
        f = [(-alpha) % 5, 0, 1]
        facs = factor_poly_fp(f, 5, seed=alpha)
        divs = enumerate_degree_r_divisors(facs, 1, 5)
        for g in divs:
            # Check if ANY nonzero ternary codeword exists for g in F_5^2
            # g = [g0, 1] -> parity check [1, -g0]
            h1 = (-g[0]) % 5
            bad = False
            for c0 in (-1, 0, 1):
                for c1 in (-1, 0, 1):
                    if c0 == 0 and c1 == 0:
                        continue
                    if (c0 + c1 * h1) % 5 == 0:
                        bad = True
                        break
            if not bad:
                c5_hits += 1

    # Check exact constacyclic code counts for n in {23, 26, 28, 31, 33, 36} over F_7
    targets = [(23, 9), (26, 10), (28, 11), (31, 12), (33, 13), (36, 14)]
    counts = {}
    kills_28 = []
    kills_33 = []
    negacyclic_36_special_wt9 = 0

    for n, r in targets:
        total_codes = 0
        per_alpha = {}
        for alpha in range(1, 7):
            f = [0] * (n + 1)
            f[0] = (-alpha) % 7
            f[n] = 1
            facs = factor_poly_fp(f, 7, seed=100 * n + alpha)
            divs = enumerate_degree_r_divisors(facs, r, 7)
            per_alpha[str(alpha)] = len(divs)
            total_codes += len(divs)

            if n == 28:
                for g in divs:
                    wt = find_ternary_codeword_for_genpoly(g, 28, p=7)
                    assert wt is not None, f"SURVIVOR in [28,17]_7 alpha={alpha} g={g}"
                    kills_28.append(wt)
            elif n == 33:
                for g in divs:
                    wt = find_ternary_codeword_for_genpoly(g, 33, p=7)
                    assert wt is not None, f"SURVIVOR in [33,20]_7 alpha={alpha} g={g}"
                    kills_33.append(wt)
            elif n == 36 and alpha == 6:
                # Explicitly check the 16 special negacyclic codes g = (x^12 + 2) q(x) or (x^12 + 4) q(x)
                # where deg q = 2, q | (x^12 + 1)!
                f12 = [1] + [0] * 11 + [1]  # x^12 + 1
                facs12 = factor_poly_fp(f12, 7, seed=3612)
                q_divs = enumerate_degree_r_divisors(facs12, 2, 7)
                for const_c in (2, 4):
                    base_p = [const_c] + [0] * 11 + [1]  # x^12 + const_c
                    # Verify (1 - x^12 + x^24) is divisible by x^12 + 2 or x^12 + 4?
                    # Wait: check (1 - x^12 + x^24) mod (x^12 + 2) = 1 - (-2) + (-2)^2 = 1 + 2 + 4 = 7 == 0 mod 7!
                    # Check (1 - x^12 + x^24) mod (x^12 + 4) = 1 - (-4) + (-4)^2 = 1 + 4 + 16 = 21 == 0 mod 7!!
                    sub_lat = [1] + [0] * 11 + [6] + [0] * 11 + [1]  # 1 - x^12 + x^24
                    _, rem_check = poly_divmod(sub_lat, base_p, 7)
                    assert rem_check == []
                    for q_p in q_divs:
                        g_spec = poly_mul(base_p, q_p, 7)
                        # Find a ternary degree <= 11 polynomial s(x) of weight <= 3 divisible by q_p!
                        # Then (1 - x^12 + x^24) s(x) is a degree <= 35 ternary codeword of weight 3 * wt(s) <= 9!
                        found_s = False
                        for wt_s in (1, 2, 3):
                            for idxs in itertools.combinations(range(12), wt_s):
                                for signs in itertools.product((1, -1), repeat=wt_s - 1):
                                    s_poly = [0] * 12
                                    s_poly[idxs[0]] = 1
                                    for ii, sg in zip(idxs[1:], signs):
                                        s_poly[ii] = sg % 7
                                    _, rem_s = poly_divmod(s_poly, q_p, 7)
                                    if rem_s == []:
                                        full_cw = poly_mul(sub_lat, s_poly, 7)
                                        _, rem_full = poly_divmod(full_cw, g_spec, 7)
                                        assert rem_full == []
                                        assert all(c in (0, 1, 6) for c in full_cw)
                                        wt_full = sum(1 for c in full_cw if c != 0)
                                        assert wt_full == 3 * wt_s <= 9
                                        found_s = True
                                        break
                                if found_s:
                                    break
                            if found_s:
                                break
                        assert found_s
                        negacyclic_36_special_wt9 += 1

        counts[f"[{n},{n-r}]_7"] = {"total": total_codes, "per_alpha": per_alpha}

    return {
        "C5_negacyclic_I5_hits": c5_hits,
        "constacyclic_counts": counts,
        "killed_28_17_count": len(kills_28),
        "killed_28_17_wt_hist": dict(sorted(Counter(kills_28).items())),
        "killed_33_20_count": len(kills_33),
        "killed_33_20_wt_hist": dict(sorted(Counter(kills_33).items())),
        "negacyclic_36_22_special_wt9_verified": negacyclic_36_special_wt9,
    }


def main():
    t0 = time.time()
    print("=== AUDIT B PART 2: DOORS 2 & 8 (ZERO SHARED CODE) ===", flush=True)

    print("[1] Door 2a: Exact F_2 CP-SAT CEGAR on C_5 (testing BOTH CR_{0,1} AND true CR_{0,2})...", flush=True)
    d2a = {}
    for mask_name, cm in [
        ("diag_pair_all6", (0, 1)),
        ("diag_pair_all6", (0, 2)),
        ("all6_clique_mask", (0, 1)),
        ("all6_clique_mask", (0, 2)),
        ("pair_indep_mask", (0, 2)),
        ("pair_indep_mask", (0, 1)),
    ]:
        tl = 5.0 if mask_name == "pair_indep_mask" else 25.0
        r = solve_f2_cegar_c5(mask_name, cm, max_iters=300, time_limit_sec=tl)
        key = f"{mask_name}_CR{cm[0]}{cm[1]}"
        d2a[key] = r
        print(f"    {key:28s}: vars={r['n_free_vars']:3d}, verdict={r['verdict']:7s}, "
              f"iters={r['iters']:3d}, cuts={r['n_cuts']:4d}, wit_rank={r['witness_max_rank']}, "
              f"time={r['elapsed_sec']:.2f}s", flush=True)

    # Explicit analytic witness check for pair_indep_mask under TRUE CR_{0,2}:
    T_id = np.zeros((5, 5, 5, 5), dtype=np.int32)
    for u in range(5):
        for v in range(5):
            T_id[u, u, v, v] = 1
    assert find_rank3_violation_f2(T_id, (0, 2)) is None, "I otimes I must have CR_{0,2} <= 1!"
    nz5 = [np.array([(m >> k) & 1 for k in range(5)], dtype=np.int32) for m in range(1, 32)]
    max_r_02 = max(f2_rank_5x5(np.tensordot(b, np.tensordot(a, T_id, axes=([0], [0])) % 2, axes=([0], [1])) % 2)
                   for a in nz5 for b in nz5)
    max_r_01 = max(f2_rank_5x5(np.tensordot(b, np.tensordot(a, T_id, axes=([0], [0])) % 2, axes=([0], [0])) % 2)
                   for a in nz5 for b in nz5)
    d2a["pair_indep_mask_I_otimes_I_witness"] = {
        "satisfies_pair_indep_mask": True,
        "satisfies_diag_1": True,
        "exact_CR02_rank": max_r_02,
        "exact_CR01_rank": max_r_01,
    }
    print(f"    [AUDIT CATCH] pair_indep_mask witness T = I x I: exact CR_{{0,2}} = {max_r_02} (SAT!), "
          f"exact CR_{{0,1}} = {max_r_01}!", flush=True)

    print("[2] Door 2b: Thm D2-2 (W^{otimes 2}) & Thm D2-2b (Krein boost t=1.5)...", flush=True)
    d2b = audit_door2b_w_and_krein()
    print(f"    ||W||_eps = {d2b['W_inj_num']:.8f} (exact {d2b['W_inj_exact']:.8f}), "
          f"||W^2||_eps = {d2b['W2_inj_num']:.8f} (exact {d2b['W2_inj_exact']:.8f})", flush=True)
    print(f"    ||W^2||_pi = {d2b['W2_nuc_lb']:.6f}..{d2b['W2_nuc_ub_exact']:.6f} (decomp_err={d2b['W_decomp_err']:.2e}), "
          f"||flat1(W^2)||_1 = {d2b['W2_flat1']:.6f}, gain = +{d2b['entanglement_gain_pct']:.4f}%", flush=True)
    kr = d2b["krein_t1p5"]
    print(f"    Krein t=1.5 (j_orth_err={kr['j_orth_err']:.2e}): "
          f"flat1/W_flat1=({kr['flat1_SEuc_over_flat1_W']:.4f}, {kr['flat1_SJ_over_flat1_W']:.4f}), "
          f"nuc_lb/W_pi=({kr['nuc_lb_SEuc_over_nuc_W']:.4f}, {kr['nuc_lb_SJ_over_nuc_W']:.4f}), "
          f"frob/W_frob=({kr['frob_SEuc_over_frob_W']:.4f}, {kr['frob_SJ_over_frob_W']:.4f})", flush=True)

    print("[3] Door 8 Converse: Thms D8-1, D8-2, D8-3 (GL_2 census + M_{H_5}^{oplus 2})...", flush=True)
    d8c = audit_door8_converse()
    print(f"    alpha(G_lin3) m=1..5 = {d8c['alpha_G_lin3']}", flush=True)
    gl = d8c["gl2_census"]
    print(f"    GL_2(F_7): {gl['edge_free']}/{gl['total_gl2']} edge-free, holes={gl['hole_hist']}, "
          f"omega(M_H5)={gl['M_h5_omega_cay']}", flush=True)
    mb = d8c["M_h5_oplus2"]
    print(f"    M_H5^{{oplus 2}}: {mb['holes']}/2401 ({mb['hole_density']:.6f}), "
          f"E2^(1/4)={mb['E2_4th_root']:.6f}, E4^(1/4)={mb['E4_4th_root']:.6f}, E8^(1/4)={mb['E8_4th_root']:.6f}", flush=True)
    mc = d8c["moment_and_chernoff"]
    print(f"    (7/9)^7={mc['seven_ninths_pow_7']:.6f} < H5={mc['req_h5']:.6f} < C23={mc['req_c23']:.6f} < th={mc['req_theta']:.6f}; "
          f"Chernoff r=12:{mc['chernoff_r12']:.2f} (< {mc['lov_holes_r12']:.2f}), r=13:{mc['chernoff_r13']:.4f}", flush=True)

    print("[4] Door 8 Existence: Thm D8-5 exact F_7[x] constacyclic counts & 90/90 [28,17]_7 kill...", flush=True)
    d8e = audit_door8_constacyclic()
    print(f"    C_5 negacyclic I_5 hits = {d8e['C5_negacyclic_I5_hits']}", flush=True)
    for k, v in d8e["constacyclic_counts"].items():
        print(f"    {k:10s}: total={v['total']:4d} per_alpha={v['per_alpha']}", flush=True)
    print(f"    [28,17]_7 killed = {d8e['killed_28_17_count']}/90, wt_hist={d8e['killed_28_17_wt_hist']}", flush=True)
    print(f"    [33,20]_7 killed = {d8e['killed_33_20_count']}/6, wt_hist={d8e['killed_33_20_wt_hist']}", flush=True)
    print(f"    [36,22]_7 special negacyclic wt<=9 verified = {d8e['negacyclic_36_22_special_wt9_verified']}/16", flush=True)

    out = {
        "elapsed_sec": time.time() - t0,
        "door2a_f2_cegar": d2a,
        "door2b_w_and_krein": d2b,
        "door8_converse": d8c,
        "door8_constacyclic": d8e,
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase3_audit/audit_b_d2_d8_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"=== DONE Part 2 in {time.time() - t0:.2f}s -> {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
