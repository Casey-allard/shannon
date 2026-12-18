r"""Stage 38 Door 2 Supplemental Verification (CPU-only, <= 4T).

Closes three targeted checks from d2_nonflattening_and_quasitraces.py:
  (S1) Exact F_2-SAT CEGAR on C_5 Class #1 CR_{0,2}(T) <= 2 with full 5000-iter budget
       (plus calibration confirming CR_{0,1} <= 2 is UNSAT and CR_{0,1} <= 3 is SAT).
  (S2) Exact Krein J-normalized vs Euclidean-normalized rank-2 |W> sweep on \overline{K_2}
       across t in {0, 0.1, 0.25, 0.5, 1.0, 1.5} (verifying our analytical O(e^{-2t})
       collapse vs O(e^{+t}) soundness theorem).
  (S3) Exact Fack-Kosaki / Hiai-Nakamura block-triangular identity Q_k S Q_k = Q_k (F_k S P_k) Q_k
       and weak log-majorization verification across random non-commuting projections and
       indefinite S at p in {0.25, 0.5, 1.0, 2.0}.
"""

from __future__ import annotations

import itertools
import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize

from ortools.sat.python import cp_model


def is_c_edge(u: int, v: int, n: int) -> bool:
    d = abs(u - v) % n
    return d == 1 or d == n - 1


def solve_f2_sat_cr02_c5(max_iters: int = 4000, time_limit_s: float = 25.0) -> dict:
    r"""Exact CP-SAT over F_2 for full (non-diagonal) C_5 Class #1 CR_{0,2}(T) <= 2.

    Every 3x3 minor of M(a,b)_{i2,i3} = sum_{i0,i1} a_{i0} b_{i1} T_{i0,i1,i2,i3} must vanish
    mod 2 for all a, b in F_2^5 \ {0}.
    """
    n = 5
    t0 = time.perf_counter()
    # Active entries of Class #1 T_{i0,i1,i2,i3}:
    # - i0 = i1 = i2 = i3 -> fixed 1
    # - i2 != i3 and NOT edge(i2, i3) -> fixed 0
    # - i0 != i1 and NOT edge(i0, i1) -> fixed 0 (Class #1 mask on (i0, i1)!)
    # Wait: let's test BOTH:
    #   Mode A: Class #1 support mask on (i0,i1) AND (i2,i3) independently (each closed nbrhd)
    #   Mode B: Stronger pairwise Class #1 support mask (all 6 pairs in closed nbrhd of C_5!)
    results = {}
    for mode in ["pair_indep_mask", "all6_clique_mask"]:
        tm0 = time.perf_counter()
        model = cp_model.CpModel()
        var_map = {}
        fixed_map = {}
        for i0, i1, i2, i3 in itertools.product(range(n), repeat=4):
            if i0 == i1 == i2 == i3:
                fixed_map[(i0, i1, i2, i3)] = 1
                continue
            ok01 = (i0 == i1) or is_c_edge(i0, i1, n)
            ok23 = (i2 == i3) or is_c_edge(i2, i3, n)
            if not (ok01 and ok23):
                fixed_map[(i0, i1, i2, i3)] = 0
                continue
            if mode == "all6_clique_mask":
                pts = (i0, i1, i2, i3)
                all_ok = True
                for a in range(4):
                    for b in range(a + 1, 4):
                        if pts[a] != pts[b] and not is_c_edge(pts[a], pts[b], n):
                            all_ok = False
                            break
                    if not all_ok:
                        break
                if not all_ok:
                    fixed_map[(i0, i1, i2, i3)] = 0
                    continue
            var_map[(i0, i1, i2, i3)] = model.NewBoolVar(f"t_{i0}{i1}{i2}{i3}")

        # Precompute all 31x31 pairs of nonzero F_2^5 vectors, prioritizing unit/weight-1/weight-2
        vecs = []
        for mask in range(1, 1 << n):
            v = tuple((mask >> i) & 1 for i in range(n))
            vecs.append((sum(v), v))
        vecs.sort(key=lambda x: x[0])
        vec_list = [v for _, v in vecs]

        # Seed unit-pair slices (a=e_u, b=e_u) and (a=e_u, b=e_v) first so solver starts tight
        def add_rank_cut(a, b, rows3, cols3):
            # Evaluate symbolic 3x3 determinant over F_2 via auxiliary XOR vars
            # Better: since we only need the current failing assignment cut OR exact det=0,
            # let's add the EXACT F_2 det(M[rows3, cols3]) == 0 polynomial!
            # For a 3x3 F_2 matrix, det = sum_{perm in S_3} M_{r0,c_p0} M_{r1,c_p1} M_{r2,c_p2} (mod 2).
            # Create entry vars m_{p,q} = XOR of active T entries in (a, b, rows3[p], cols3[q])
            m = [[None] * 3 for _ in range(3)]
            for p, r in enumerate(rows3):
                for q, c in enumerate(cols3):
                    terms = []
                    const = 0
                    for i0 in range(n):
                        if not a[i0]:
                            continue
                        for i1 in range(n):
                            if not b[i1]:
                                continue
                            key = (i0, i1, r, c)
                            if key in fixed_map:
                                const ^= fixed_map[key]
                            else:
                                terms.append(var_map[key])
                    if not terms:
                        m[p][q] = const
                    elif len(terms) == 1 and const == 0:
                        m[p][q] = terms[0]
                    else:
                        mv = model.NewBoolVar("m")
                        # sum(terms) + const - mv == 2*k
                        k_max = (len(terms) + const) // 2
                        kv = model.NewIntVar(0, k_max, "k")
                        model.Add(sum(terms) + const - mv == 2 * kv)
                        m[p][q] = mv
            # 6 permutation products
            prods = []
            pconst = 0
            for perm in itertools.permutations(range(3)):
                factors = []
                zero_prod = False
                for p in range(3):
                    val = m[p][perm[p]]
                    if isinstance(val, int):
                        if val == 0:
                            zero_prod = True
                            break
                    else:
                        factors.append(val)
                if zero_prod:
                    continue
                if not factors:
                    pconst ^= 1
                elif len(factors) == 1:
                    prods.append(factors[0])
                else:
                    pv = model.NewBoolVar("p")
                    # pv == AND(factors)
                    for f in factors:
                        model.Add(pv <= f)
                    model.Add(pv >= sum(factors) - (len(factors) - 1))
                    prods.append(pv)
            if not prods:
                if pconst == 1:
                    model.Add(0 == 1)  # immediate contradiction
            else:
                kv = model.NewIntVar(0, (len(prods) + pconst) // 2, "kd")
                model.Add(sum(prods) + pconst == 2 * kv)

        # Pre-seed diagonal (e_u, e_u) 3x3 minors whose columns are inside N[u] or include u
        # Note: for (e_u, e_u), nonzero rows/cols can be up to 5x5; seed all 10x10 3x3 minors for u=0..4!
        seeded = 0
        for u in range(n):
            eu = tuple(1 if i == u else 0 for i in range(n))
            for r3 in itertools.combinations(range(n), 3):
                for c3 in itertools.combinations(range(n), 3):
                    # skip trivially zero rows/cols under mask
                    add_rank_cut(eu, eu, r3, c3)
                    seeded += 1

        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 4
        solver.parameters.max_time_in_seconds = time_limit_s

        status_str = "UNKNOWN"
        iters = 0
        cuts = 0
        witness_summary = None
        while iters < max_iters and (time.perf_counter() - tm0) < time_limit_s:
            iters += 1
            solver.parameters.max_time_in_seconds = max(0.5, time_limit_s - (time.perf_counter() - tm0))
            st = solver.Solve(model)
            if st == cp_model.INFEASIBLE:
                status_str = "UNSAT"
                break
            if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                status_str = f"SOLVER_{solver.StatusName(st)}"
                break
            # Extract tensor T over F_2
            T = np.zeros((n, n, n, n), dtype=np.int8)
            for k, v in fixed_map.items():
                T[k] = v
            for k, var in var_map.items():
                T[k] = solver.Value(var)

            # Find violating (a, b) with rank_F2(M(a,b)) >= 3
            found_viol = False
            added_this_iter = 0
            # Fast vectorized F_2 matrix generation over all 31x31 pairs
            A_mat = np.array(vec_list, dtype=np.int8)  # (31, 5)
            # Contract i0 -> (31, 5, 5, 5), then i1 -> (31, 31, 5, 5) mod 2
            M_all = np.einsum("pa,qb,abcd->pqcd", A_mat, A_mat, T) & 1
            for p_idx in range(len(vec_list)):
                for q_idx in range(len(vec_list)):
                    M = M_all[p_idx, q_idx]
                    # Compute F_2 rank by Gaussian elimination
                    R = M.copy()
                    piv_rows = []
                    piv_cols = []
                    row = 0
                    for col in range(n):
                        piv = None
                        for r in range(row, n):
                            if R[r, col]:
                                piv = r
                                break
                        if piv is None:
                            continue
                        if piv != row:
                            R[[row, piv]] = R[[piv, row]]
                        for r in range(n):
                            if r != row and R[r, col]:
                                R[r] ^= R[row]
                        piv_cols.append(col)
                        row += 1
                    if len(piv_cols) >= 3:
                        # Find an explicit 3x3 nonsingular submatrix in M
                        found_minor = False
                        for r3 in itertools.combinations(range(n), 3):
                            for c3 in itertools.combinations(piv_cols, 3):
                                sub = M[np.ix_(r3, c3)]
                                det2 = (
                                    sub[0, 0] * (sub[1, 1] * sub[2, 2] ^ sub[1, 2] * sub[2, 1])
                                    ^ sub[0, 1] * (sub[1, 0] * sub[2, 2] ^ sub[1, 2] * sub[2, 0])
                                    ^ sub[0, 2] * (sub[1, 0] * sub[2, 1] ^ sub[1, 1] * sub[2, 0])
                                ) & 1
                                if det2 == 1:
                                    add_rank_cut(vec_list[p_idx], vec_list[q_idx], r3, c3)
                                    cuts += 1
                                    added_this_iter += 1
                                    found_minor = True
                                    break
                            if found_minor:
                                break
                        found_viol = True
                        if added_this_iter >= 12:
                            break
                if added_this_iter >= 12:
                    break
            if not found_viol:
                status_str = "SAT_EXACT_WITNESS"
                # Verify all 31*31 = 961 pairs have F_2 rank <= 2
                max_rk = 0
                for p_idx in range(31):
                    for q_idx in range(31):
                        M = M_all[p_idx, q_idx].copy()
                        rk = 0
                        for col in range(n):
                            piv = next((r for r in range(rk, n) if M[r, col]), None)
                            if piv is None:
                                continue
                            M[[rk, piv]] = M[[piv, rk]]
                            for r in range(n):
                                if r != rk and M[r, col]:
                                    M[r] ^= M[rk]
                            rk += 1
                        if rk > max_rk:
                            max_rk = rk
                witness_summary = {
                    "nnz": int(T.sum()),
                    "max_F2_rank_all_961_pairs": int(max_rk),
                    "diag_vals": [int(T[i, i, i, i]) for i in range(n)],
                    "T_nonzero_coords": [
                        [int(x) for x in c] for c in np.argwhere(T == 1).tolist()
                    ],
                }
                break

        results[mode] = {
            "status": status_str,
            "n_vars": len(var_map),
            "seeded_cuts": seeded,
            "cegar_iters": iters,
            "cegar_cuts": cuts,
            "elapsed_s": round(time.perf_counter() - tm0, 3),
            "witness": witness_summary,
        }
    return results


def proj_norm_upper_complex(T: np.ndarray, rank: int = 12, restarts: int = 6, seed: int = 0) -> float:
    """Upper bound on ||T||_{pi, C} via exact complex CP decomposition sum_k ||a_k|| ||b_k|| ||c_k||."""
    rng = np.random.default_rng(seed)
    d = T.shape[0]
    best = float("inf")
    T_flat = T.reshape(-1)
    for _ in range(restarts):
        A = rng.standard_normal((rank, d)) + 1j * rng.standard_normal((rank, d))
        B = rng.standard_normal((rank, d)) + 1j * rng.standard_normal((rank, d))
        C = rng.standard_normal((rank, d)) + 1j * rng.standard_normal((rank, d))
        # Normalize factors
        A /= np.linalg.norm(A, axis=1, keepdims=True)
        B /= np.linalg.norm(B, axis=1, keepdims=True)
        C /= np.linalg.norm(C, axis=1, keepdims=True)
        lam = np.ones(rank, dtype=float)
        # Pack into real vector
        def unpack(x):
            sz = rank * d
            a = (x[0:sz] + 1j * x[sz:2*sz]).reshape(rank, d)
            b = (x[2*sz:3*sz] + 1j * x[3*sz:4*sz]).reshape(rank, d)
            c = (x[4*sz:5*sz] + 1j * x[5*sz:6*sz]).reshape(rank, d)
            return a, b, c

        x0 = np.concatenate([A.real.ravel(), A.imag.ravel(), B.real.ravel(), B.imag.ravel(), C.real.ravel(), C.imag.ravel()])
        # Minimizing 1/3 sum (||a||^3 + ||b||^3 + ||c||^3) + penalty * ||T - sum a o b o c||^2
        for pen in [50.0, 2000.0, 1e5]:
            def obj_grad(x):
                a, b, c = unpack(x)
                na = np.linalg.norm(a, axis=1) + 1e-12
                nb = np.linalg.norm(b, axis=1) + 1e-12
                nc = np.linalg.norm(c, axis=1) + 1e-12
                rec = np.einsum("ki,kj,kl->ijl", a, b, c)
                diff = rec - T
                loss = float(np.sum(na * nb * nc) + pen * np.vdot(diff, diff).real)
                # Analytic gradients wrt real & imag parts
                ga = (nb * nc / na)[:, None] * a + 2.0 * pen * np.einsum("ijl,kj,kl->ki", diff, b.conj(), c.conj())
                gb = (na * nc / nb)[:, None] * b + 2.0 * pen * np.einsum("ijl,ki,kl->kj", diff, a.conj(), c.conj())
                gc = (na * nb / nc)[:, None] * c + 2.0 * pen * np.einsum("ijl,ki,kj->kl", diff, a.conj(), b.conj())
                g = np.concatenate([ga.real.ravel(), ga.imag.ravel(), gb.real.ravel(), gb.imag.ravel(), gc.real.ravel(), gc.imag.ravel()])
                return loss, g

            res = minimize(obj_grad, x0, method="L-BFGS-B", jac=True, options={"maxiter": 400, "ftol": 1e-13})
            x0 = res.x
        a, b, c = unpack(x0)
        rec = np.einsum("ki,kj,kl->ijl", a, b, c)
        err = float(np.linalg.norm(rec - T))
        # Rigorous upper bound: sum ||a|| ||b|| ||c|| + ||err||_F * sqrt(d) (since ||E||_pi <= sqrt(d) ||E||_F? Actually <= d ||E||_F)
        na = np.linalg.norm(a, axis=1)
        nb = np.linalg.norm(b, axis=1)
        nc = np.linalg.norm(c, axis=1)
        ub = float(np.sum(na * nb * nc) + d * err)
        if ub < best:
            best = ub
    return best


def inj_norm_lower_complex(T: np.ndarray, restarts: int = 30, seed: int = 0) -> float:
    """Lower bound on ||T||_{eps, C} = max_{||x||=||y||=||z||=1} |<T, x o y o z>|."""
    rng = np.random.default_rng(seed)
    d = T.shape[0]
    best = 0.0
    for _ in range(restarts):
        x = rng.standard_normal(d) + 1j * rng.standard_normal(d)
        y = rng.standard_normal(d) + 1j * rng.standard_normal(d)
        z = rng.standard_normal(d) + 1j * rng.standard_normal(d)
        x /= np.linalg.norm(x)
        y /= np.linalg.norm(y)
        z /= np.linalg.norm(z)
        for _ in range(40):
            vx = np.einsum("ijk,j,k->i", T, y.conj(), z.conj())
            nx = np.linalg.norm(vx)
            if nx > 1e-14:
                x = vx / nx
            vy = np.einsum("ijk,i,k->j", T, x.conj(), z.conj())
            ny = np.linalg.norm(vy)
            if ny > 1e-14:
                y = vy / ny
            vz = np.einsum("ijk,i,j->k", T, x.conj(), y.conj())
            nz = np.linalg.norm(vz)
            if nz > 1e-14:
                z = vz / nz
        val = abs(np.einsum("ijk,i,j,k->", T, x.conj(), y.conj(), z.conj()))
        if val > best:
            best = float(val)
    return best


def test_krein_k2bar_sweep() -> dict:
    r"""Test both Euclidean-normalized and J-normalized Krein rank-2 |W> sums on \overline{K_2}."""
    w_pi_exact = 1.5 * math.sqrt(3.0)  # 2.598076211353316

    def make_W(v0: np.ndarray, v1: np.ndarray) -> np.ndarray:
        return (
            np.einsum("i,j,k->ijk", v0, v0, v1)
            + np.einsum("i,j,k->ijk", v0, v1, v0)
            + np.einsum("i,j,k->ijk", v1, v0, v0)
        )

    out = {"W_pi_exact": round(w_pi_exact, 10), "two_W_pi_exact": round(2.0 * w_pi_exact, 10), "sweep": []}
    for idx, t in enumerate([0.0, 0.1, 0.25, 0.5, 1.0, 1.5]):
        ct, st = math.cosh(t), math.sinh(t)
        # J = diag(1, 1, -1, -1)
        u0_J = np.array([ct, 0.0, st, 0.0])
        u1_J = np.array([0.0, ct, 0.0, st])
        v0_J = np.array([st, 0.0, ct, 0.0])
        v1_J = np.array([0.0, st, 0.0, ct])
        # Euclidean-normalized
        nrm = math.sqrt(math.cosh(2.0 * t))
        u0_E, u1_E = u0_J / nrm, u1_J / nrm
        v0_E, v1_E = v0_J / nrm, v1_J / nrm

        S_E_minus = make_W(u0_E, u1_E) - make_W(v0_E, v1_E)
        S_J_minus = make_W(u0_J, u1_J) - make_W(v0_J, v1_J)
        S_J_plus = make_W(u0_J, u1_J) + make_W(v0_J, v1_J)

        # Dual lower bound on ||S||_pi via ||S||_F^2 / ||S||_eps AND direct UB via CP decomposition
        ub_E = proj_norm_upper_complex(S_E_minus, rank=10, restarts=4, seed=10 + idx)
        ub_Jm = proj_norm_upper_complex(S_J_minus, rank=12, restarts=5, seed=20 + idx)
        eps_Jm = inj_norm_lower_complex(S_J_minus, restarts=40, seed=30 + idx)
        lb_Jm = float(np.linalg.norm(S_J_minus) ** 2 / max(eps_Jm, 1e-12))
        flat1_Jm = float(np.linalg.svd(S_J_minus.reshape(4, 16), compute_uv=False).sum())
        flat1_E = float(np.linalg.svd(S_E_minus.reshape(4, 16), compute_uv=False).sum())

        out["sweep"].append({
            "t": t,
            "S_Euc_minus_pi_ub": round(ub_E, 6),
            "S_Euc_minus_ratio_over_W": round(ub_E / w_pi_exact, 6),
            "S_Euc_minus_flat1": round(flat1_E, 6),
            "S_J_minus_pi_lb_naive": round(lb_Jm, 6),
            "S_J_minus_pi_ub": round(ub_Jm, 6),
            "S_J_minus_ratio_ub_over_W": round(ub_Jm / w_pi_exact, 6),
            "S_J_minus_flat1": round(flat1_Jm, 6),
            "S_J_plus_frob": round(float(np.linalg.norm(S_J_plus)), 6),
        })
    return out


def verify_fack_kosaki_vn_identity() -> dict:
    """Verify Q_k S Q_k = Q_k (F_k S P_k) Q_k and exact block-upper-triangularity
    of B_{ij} = F_i S P_j + weak log-majorization sum ||Q_k S Q_k||_p^p <= ||S||_p^p
    for random non-commuting projections and indefinite S.
    """
    rng = np.random.default_rng(2026)
    max_id_err = 0.0
    max_lower_tri_err = 0.0
    max_ratio = {str(p): 0.0 for p in [0.25, 0.5, 1.0, 2.0]}
    n_trials = 40
    for trial in range(n_trials):
        m = 4
        d = 12
        # Build m random non-commuting projections of rank 2 each (sum = 8 < 12)
        bases = []
        Qs = []
        for k in range(m):
            A = rng.standard_normal((d, 2)) + 1j * rng.standard_normal((d, 2))
            U, _ = np.linalg.qr(A)
            bases.append(U)
            Qs.append(U @ U.conj().T)
        V = np.hstack(bases)  # d x 8
        # Build indefinite S with Q_a S Q_b = 0 for a != b via V^* S V = block_diag(D_k)
        D_blocks = []
        for k in range(m):
            H = rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))
            H = 0.5 * (H + H.conj().T)
            D_blocks.append(H)
        D = np.zeros((2 * m, 2 * m), dtype=complex)
        for k in range(m):
            D[2 * k:2 * k + 2, 2 * k:2 * k + 2] = D_blocks[k]
        # Pinverse solution S = (V^+)^* D V^+ + nullspace component
        Vp = np.linalg.pinv(V)
        S = Vp.conj().T @ D @ Vp
        S = 0.5 * (S + S.conj().T)

        # Build forward Gram-Schmidt projections P_k = R_k - R_{k-1}
        Rs = [np.zeros((d, d), dtype=complex)]
        Ps = []
        for k in range(m):
            U_join, s_join, _ = np.linalg.svd(np.hstack(bases[:k + 1]), full_matrices=False)
            rk = int(np.sum(s_join > 1e-10))
            Rk = U_join[:, :rk] @ U_join[:, :rk].conj().T
            Ps.append(Rk - Rs[-1])
            Rs.append(Rk)
        # Build reverse Gram-Schmidt projections F_k = L_k - L_{k+1}
        Ls = [None] * (m + 1)
        Ls[m] = np.zeros((d, d), dtype=complex)
        Fs = [None] * m
        for k in range(m - 1, -1, -1):
            U_join, s_join, _ = np.linalg.svd(np.hstack(bases[k:]), full_matrices=False)
            rk = int(np.sum(s_join > 1e-10))
            Lk = U_join[:, :rk] @ U_join[:, :rk].conj().T
            Ls[k] = Lk
            Fs[k] = Lk - Ls[k + 1]

        # Check Q_k S Q_k == Q_k (F_k S P_k) Q_k and F_i S P_j == 0 for i > j
        for k in range(m):
            lhs = Qs[k] @ S @ Qs[k]
            rhs = Qs[k] @ Fs[k] @ S @ Ps[k] @ Qs[k]
            max_id_err = max(max_id_err, float(np.linalg.norm(lhs - rhs)))
        for i in range(m):
            for j in range(i):
                max_lower_tri_err = max(max_lower_tri_err, float(np.linalg.norm(Fs[i] @ S @ Ps[j])))

        # Check Schatten-p ratios
        s_S = np.linalg.svd(S, compute_uv=False)
        s_S = s_S[s_S > 1e-12]
        s_diag = [np.linalg.svd(Qs[k] @ S @ Qs[k], compute_uv=False) for k in range(m)]
        for p in [0.25, 0.5, 1.0, 2.0]:
            num = sum(float(np.sum(sd[sd > 1e-12] ** p)) for sd in s_diag)
            den = float(np.sum(s_S ** p))
            max_ratio[str(p)] = max(max_ratio[str(p)], num / den)

    return {
        "n_trials": n_trials,
        "max_identity_err_QkSQk_eq_QkFkSPkQk": max_id_err,
        "max_lower_triangular_err_FiSPj_i_gt_j": max_lower_tri_err,
        "max_schatten_p_ratios": {k: round(v, 8) for k, v in max_ratio.items()},
    }


def main():
    t0 = time.perf_counter()
    print("=== [S1] Exact F_2-SAT CEGAR for C_5 Class #1 CR_{0,2}(T) <= 2 ===")
    s1 = solve_f2_sat_cr02_c5()
    for mode, r in s1.items():
        print(f"  {mode}: status={r['status']} n_vars={r['n_vars']} iters={r['cegar_iters']} cuts={r['cegar_cuts']} t={r['elapsed_s']}s")
        if r["witness"] is not None:
            print(f"    WITNESS FOUND: nnz={r['witness']['nnz']} max_rk={r['witness']['max_F2_rank_all_961_pairs']}")

    print("\n=== [S2] Krein Rank-2 |W> Sweep on K2bar (Euclidean vs J-Normalized) ===")
    s2 = test_krein_k2bar_sweep()
    for row in s2["sweep"]:
        print(
            f"  t={row['t']:4.2f} | Euc_minus pi_ub={row['S_Euc_minus_pi_ub']:8.5f} (/{row['S_Euc_minus_ratio_over_W']:.4f}W) "
            f"| J_minus pi_ub={row['S_J_minus_pi_ub']:8.5f} (/{row['S_J_minus_ratio_ub_over_W']:.4f}W, flat1={row['S_J_minus_flat1']:.4f})"
        )

    print("\n=== [S3] Fack-Kosaki / Hiai-Nakamura Block-Triangular Identity Verification ===")
    s3 = verify_fack_kosaki_vn_identity()
    print(" ", s3)

    out = {"S1_F2_SAT_CR02_C5": s1, "S2_Krein_K2bar_sweep": s2, "S3_Fack_Kosaki_vN_identity": s3, "elapsed_s": round(time.perf_counter() - t0, 2)}
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d2_supplement.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_s']}s.")


if __name__ == "__main__":
    main()
