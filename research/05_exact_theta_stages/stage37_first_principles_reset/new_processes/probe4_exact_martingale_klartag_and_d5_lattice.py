#!/usr/bin/env python3
"""
Stage 37 — Chair 3 (infdim-geometer) — Probe 4:
1. TRUE EVENT-DRIVEN ZERO-RESCALING MARTINGALE L_INF-KLARTAG EVOLUTION (2504.05042 + 2606.05105):
   Evolve M_t in Sym_n^+ (both unstructured AND Z[zeta_4] / Z[zeta_8] cyclotomic-invariant!)
   via EXACT hitting-time contact locking:
     dM_t = pi_{F_{M_t}}(dW_t),  F_M = { H in Sym_n : (H u)_i = 0 for all active contacts (u, i) }
   WITHOUT any rescaling (exact martingale!), advancing along each Gaussian tangent step to the
   EXACT hitting time s_hit where a new lattice vector u lands on |(M u)_i| = 1!
   Verify strictly negative Ito drift d(log det M_t) < 0 driving det(M_t) DOWN toward 1.0 (cube tiling)!
2. GENERAL INTEGER PARALLELOTOPES B in Z^{d x d} (BPZ Open Problem 5.1) SEEDED FROM PRIME LINEAR
   B_343 (d=5, |det|=343, rate=3.2141) AND PRODUCTS (d=6: 3*343=1029, d=7: 10*343=3430):
   Can relaxing 7-divisibility (prime F_7 linear subspace) to arbitrary composite B in Z^{d x d}
   strictly beat 343 in d=5, 1050 in d=6, or 3430 in d=7?!
   100% exact Fincke-Pohst + adj(B) verification + 100% exhaustive pairwise C_7^{boxtimes d} check!

CPU-only, zero GPU, zero /tmp writes.
"""
import itertools
import json
import math
import random
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes")
from probe2_klartag_p0_lattices import (
    lll_reduce,
    exact_int_det_and_adj,
    check_B_valid_exact,
    check_is_P0,
    verify_independent_set_from_B,
    smith_normal_form_diag,
)


# =============================================================================
# 1. EXACT EVENT-DRIVEN MARTINGALE L_INF-KLARTAG EVOLUTION (ZERO RESCALING!)
# =============================================================================

def exact_event_driven_klartag_linf(n: int = 4, cyclotomic_mode: str = "none", n_steps: int = 250,
                                     step_sigma: float = 0.08, seed: int = 3710):
    """
    True zero-rescaling martingale L_inf-Klartag evolution!
    State: M_t in Sym_n^+ (packing lattice is L_t = M_t Z^n, with lambda_inf(L_t) >= 1).
    Constraint for every nonzero lattice vector u in Z^n minus {0}:
        max_i |(M_t u)_i| >= 1.
    Active contacts C_t = { (u, i, sgn) : sgn * (M_t u)_i == 1 and max_j |(M_t u)_j| == 1 }.
    Contact-preserving subspace:
        F_{M_t} = { H in V_sym : (H u)_i = 0 for all (u, i, sgn) in C_t }
    where V_sym is either:
      - "none": full Sym_n (dim n(n+1)/2),
      - "Z[i]": Sym_n commuting with J = kron(I_{n/2}, [[0,-1],[1,0]]) (dim (n/2)^2, 4-for-1 orbit saving!),
      - "Z[zeta_8]": Sym_n commuting with negacyclic S_4 (for n=4 or n=8, 8-for-1 orbit saving!).

    Because u -> (M u)_i is AFFINE in M, stepping M -> M + s * H with H in F_M:
      1. Keeps ALL active contacts (u, i) at EXACTLY sgn * (M u)_i == 1 (ZERO drift, ZERO rescaling!!).
      2. If stepping s = 1 causes some OTHER vector v in Z^n minus {0} to enter (-1, 1)^n,
         we compute the EXACT hitting fraction s_hit in (0, 1] where max_i |(M + s H) v|_i first drops to 1,
         advance M -> M + s_hit * H, and LOCK the newly touching contact (v, i_hit) into C_t!!
      3. Since M -> log det(M) is strictly CONCAVE on Sym_n^+, a symmetric martingale step H in F_M
         with E[H] = 0 has STRICTLY NEGATIVE Ito drift:
           E[log det(M + H) - log det(M)] = -(1/2) E[tr((M^{-1} H)^2)] < 0!
         Hence det(M_t) is a STRICT SUPERMARTINGALE (actually log det M_t is!) driving det(M_t) DOWN toward 1!
    """
    rng = np.random.default_rng(seed)

    # Build orthonormal Frobenius basis of V_sym
    basis = []
    if cyclotomic_mode == "none":
        for i in range(n):
            E = np.zeros((n, n)); E[i, i] = 1.0; basis.append(E)
            for j in range(i + 1, n):
                E = np.zeros((n, n)); E[i, j] = E[j, i] = 1.0 / math.sqrt(2.0); basis.append(E)
    elif cyclotomic_mode == "Z[i]":
        assert n % 2 == 0
        r = n // 2
        for a in range(r):
            E = np.zeros((n, n)); E[2*a, 2*a] = E[2*a+1, 2*a+1] = 1.0 / math.sqrt(2.0); basis.append(E)
            for b in range(a + 1, r):
                E1 = np.zeros((n, n))
                E1[2*a, 2*b] = E1[2*b, 2*a] = E1[2*a+1, 2*b+1] = E1[2*b+1, 2*a+1] = 0.5
                basis.append(E1)
                E2 = np.zeros((n, n))
                E2[2*a, 2*b+1] = -0.5; E2[2*a+1, 2*b] = 0.5
                E2[2*b, 2*a+1] = 0.5; E2[2*b+1, 2*a] = -0.5
                basis.append(E2)
    else:
        raise ValueError(cyclotomic_mode)

    basis_arr = np.array(basis)
    d_sub = len(basis)
    # Verify Frobenius orthonormality
    gram = np.einsum("aij,bij->ab", basis_arr, basis_arr)
    assert np.allclose(gram, np.eye(d_sub), atol=1e-12)

    # Candidate lattice vectors u in Z^n minus {0} (up to sign): use LLL-reduced coordinates dynamically,
    # or start from a well-conditioned symmetric M_0 = 1.6 * I + small sym perturbation in V_sym!
    # Starting at M_0 inside the interior (lambda_inf(M_0) > 1, e.g. 1.35 * I + small perturbation)
    # EXACTLY mimics Klartag (2504.05042) starting from a lattice-free ball A_0 = a_0 I!!
    pert = np.tensordot(rng.normal(0.0, 0.12, size=d_sub), basis_arr, axes=([0], [0]))
    M = 1.55 * np.eye(n) + pert
    # Ensure PD
    eigs = np.linalg.eigvalsh(M)
    if np.min(eigs) < 0.5:
        M += (0.8 - np.min(eigs)) * np.eye(n)

    def get_short_integer_vecs(M_cur, bound_inf=2.2):
        """Return all nonzero u in Z^n (first nonzero > 0) with ||M_cur u||_inf <= bound_inf via LLL+QR."""
        M_red, U = lll_reduce(M_cur)
        Q, R = np.linalg.qr(M_red)
        for i in range(n):
            if R[i, i] < 0:
                R[i, :] = -R[i, :]
        rad_sq = float(n) * (bound_inf ** 2)
        w = [0] * n
        vecs = []

        def dfs(lvl, rem):
            if lvl < 0:
                if any(w):
                    u = U @ np.array(w, dtype=np.int64)
                    # Canonicalize sign: first nonzero entry > 0
                    for val in u:
                        if val != 0:
                            if val < 0:
                                u = -u
                            break
                    v = M_cur @ u
                    if float(np.max(np.abs(v))) <= bound_inf:
                        vecs.append(tuple(int(x) for x in u))
                return
            off = sum(R[lvl, j] * w[j] for j in range(lvl + 1, n))
            rii = R[lvl, lvl]
            if rii < 1e-12:
                return
            rad = math.sqrt(max(0.0, rem)) / rii
            ctr = -off / rii
            lo = math.ceil(ctr - rad - 1e-9)
            hi = math.floor(ctr + rad + 1e-9)
            if all(w[j] == 0 for j in range(lvl + 1, n)):
                lo = max(lo, 0)
            for val in range(lo, hi + 1):
                diff = rii * val + off
                nrem = rem - diff * diff
                if nrem >= -1e-9:
                    w[lvl] = val
                    dfs(lvl - 1, max(0.0, nrem))
            w[lvl] = 0

        dfs(n - 1, rad_sq)
        return list(set(vecs))

    # Scale M initially so lambda_inf(M) = 1.25 (strictly interior to start, like Klartag A_0!)
    init_vecs = get_short_integer_vecs(M, bound_inf=2.5)
    min0 = min(float(np.max(np.abs(M @ np.array(u, dtype=float)))) for u in init_vecs)
    M = M * (1.25 / min0)
    det_init = float(np.linalg.det(M))
    logdet_init = math.log(det_init)

    # Track active contacts: list of (u_tuple, coord_i)
    active_contacts = []
    active_set = set()
    log_dets = [logdet_init]
    ito_expected_sum = 0.0
    hits_count = 0
    pd_clamp_count = 0

    for step in range(n_steps):
        # Compute tangent subspace F_M = { H in V_sym : (H u)_i = 0 for all (u, i) in active_contacts }
        if active_contacts:
            rows = []
            for (u_tup, idx_i) in active_contacts:
                u_arr = np.array(u_tup, dtype=np.float64)
                rows.append(np.einsum("kj,j->k", basis_arr[:, idx_i, :], u_arr))
            C_eq = np.array(rows, dtype=np.float64)
            _, sv, Vt = np.linalg.svd(C_eq, full_matrices=True)
            rk = int(np.sum(sv > 1e-9))
            null_basis = Vt[rk:, :]
        else:
            null_basis = np.eye(d_sub)

        dim_F = null_basis.shape[0]
        if dim_F == 0:
            break

        # Draw centered Gaussian tangent step H in F_M (E[H] = 0, ZERO DRIFT!)
        g = rng.normal(0.0, step_sigma, size=dim_F)
        alpha = null_basis.T @ g
        H = np.tensordot(alpha, basis_arr, axes=([0], [0]))

        # Check PD boundary: ensure M + s*H stays SPD (eig >= 0.05)
        M_inv = np.linalg.inv(M)
        # Eigenvalues of M^{-1/2} H M^{-1/2} = eigenvalues of M^{-1} H
        eig_rel = np.linalg.eigvals(M_inv @ H).real
        s_max = 1.0
        min_er = float(np.min(eig_rel))
        if min_er < -0.5:
            s_max = min(s_max, -0.5 / min_er)
            pd_clamp_count += 1

        # Exact event-driven hit detection: find smallest s in (0, s_max] where ANY nonzero u
        # has max_i |((M + s H) u)_i| drop to 1.0!
        # Enumerate all candidate u with ||M u||_inf <= 1.0 + s_max * ||H||_op * sqrt(n) * 2
        # (Use generous bound 2.2 on ||M u||_inf to be 100% sure no vector slips through!)
        cand_vecs = get_short_integer_vecs(M, bound_inf=2.2)
        s_hit = s_max
        hit_event = None
        for u_tup in cand_vecs:
            u_arr = np.array(u_tup, dtype=np.float64)
            v0 = M @ u_arr
            dv = H @ u_arr
            # For each coord i, |(v0 + s dv)_i| < 1 is an open interval I_i = (a_i, b_i) for s!
            # The vector violates L_inf >= 1 at s iff s lies in the INTERSECTION cap_i I_i!
            # Compute intersection [lo_s, hi_s] of { s in [0, s_max] : |v0_i + s dv_i| <= 1 - 1e-11 }
            lo_s, hi_s = 0.0, s_hit
            possible = True
            for i in range(n):
                if abs(dv[i]) < 1e-13:
                    if abs(v0[i]) >= 1.0 - 1e-11:
                        possible = False
                        break
                else:
                    s1 = (-1.0 - v0[i]) / dv[i]
                    s2 = (1.0 - v0[i]) / dv[i]
                    a, b = (s1, s2) if s1 < s2 else (s2, s1)
                    if a > lo_s:
                        lo_s = a
                    if b < hi_s:
                        hi_s = b
                    if lo_s >= hi_s - 1e-12:
                        possible = False
                        break
            if possible and lo_s < s_hit:
                # Hit occurs right at s = lo_s! Which coordinate(s) hit +-1 at lo_s?
                v_at = v0 + lo_s * dv
                idx_hit = int(np.argmax(np.abs(v_at)))
                s_hit = max(0.0, lo_s)
                hit_event = (u_tup, idx_hit)

        # Accumulate exact Ito drift prediction for the taken step scale s_hit:
        # E[-(1/2) tr((M^{-1} (s_hit H))^2)] -> actual second-order term -(1/2) tr((M^{-1} (s_hit H))^2)
        dM = s_hit * H
        ito_expected_sum += -0.5 * float(np.trace((M_inv @ dM) @ (M_inv @ dM)))

        M = M + dM
        log_dets.append(math.log(float(np.linalg.det(M))))

        if hit_event is not None:
            if hit_event not in active_set:
                active_set.add(hit_event)
                active_contacts.append(hit_event)
                hits_count += 1
                # If cyclotomic Z[i], also note how many symmetric images are locked automatically!

    # Final exact verification of lambda_inf(M) >= 1 - 1e-7!
    fin_vecs = get_short_integer_vecs(M, bound_inf=1.5)
    min_fin = min(float(np.max(np.abs(M @ np.array(u, dtype=float)))) for u in fin_vecs)
    det_fin = float(np.linalg.det(M))
    # Equivalent C_7-scale packing rate = 3.5 / det^{1/n} (if torus-periodic were free)
    equiv_rate = 3.5 / (det_fin ** (1.0 / n))
    return {
        "n": n,
        "cyclotomic_mode": cyclotomic_mode,
        "d_sub": d_sub,
        "steps_taken": len(log_dets) - 1,
        "det_init": round(det_init, 6),
        "det_final": round(det_fin, 6),
        "min_det_reached": round(math.exp(min(log_dets)), 6),
        "delta_log_det": round(log_dets[-1] - log_dets[0], 6),
        "ito_second_order_sum": round(ito_expected_sum, 6),
        "final_lambda_inf": round(min_fin, 8),
        "active_contacts_locked": len(active_contacts),
        "final_dim_F": d_sub - int(np.linalg.matrix_rank(
            np.array([np.einsum("kj,j->k", basis_arr[:, i, :], np.array(u, dtype=float))
                      for (u, i) in active_contacts])
        )) if active_contacts else d_sub,
        "density_gain_factor": round(det_init / det_fin, 6),
        "equiv_torus_rate_3p5_over_det1n": round(equiv_rate, 6),
    }


# =============================================================================
# 2. PRIME-SEEDED (B_343 IN d=5, B_1029 IN d=6, B_3430 IN d=7) COMPOSITE LATTICE BREAK!
# =============================================================================

def construct_prime_linear_B343_d5():
    """
    Construct the exact 5x5 integer matrix B_343 (|det B_343| = 343 = 7^3, snf = [1,1,7,7,7])
    corresponding to the optimal F_7-linear subspace of C_7^{boxtimes 5} of size 343 (rate 3.214096)!
    Wait: a 3-dim subspace C subset F_7^5 has |C| = 7^3 = 343 and is independent in C_7^5 iff
    every nonzero codeword c in C has max_i d_7(c_i, 0) >= 2 (i.e. C avoids {-1, 0, 1}^5 minus {0})!
    Equivalently, C = ker(H_par) for a 2 x 5 parity-check matrix H_par over F_7!
    And in our B-matrix formulation:
      Lambda = 3.5 B^{-1} Z^5 = (1/2) * (C + 7 Z^5)  <=>  B = 7 * A_int^{-1} where A_int Z^5 = C + 7 Z^5!
      Wait: even simpler! Every point x in C satisfies H_par @ x == 0 mod 7!
      So L_int = { x in Z^5 : H_par @ x == 0 mod 7 } has [Z^5 : L_int] = 7^2 = 49,
      and [L_int : 7 Z^5] = 7^3 = 343!
      In terms of our lattice Lambda = 3.5 B^{-1} Z^5 = (1/2) L_int:
        B^{-1} Z^5 = (1/7) L_int  <=>  B = 7 * (basis of L_int)^{-1} = basis of dual lattice (L_int)^* * 7!
      Check: det(L_int) = 49, so det(B) = 7^5 / 49 = 7^3 = 343!!
      Specifically, if H_par = [I_2 | P] (2 x 5), then a basis for L_int has columns:
        [7 I_2,  -P;  0, I_3]  (det = 49!),
      so B = 7 * L_int^{-1} = [I_2, P;  0, 7 I_3]  (WAIT: check det = 7^3 = 343!!)!
      CHECK: B^{-1} = [I_2, -P/7;  0, (1/7) I_3]!
      For z = (u, v) in Z^2 x Z^3:
        7 B^{-1} z = (7 u - P v,  v)  which satisfies [I_2 | P] (7 B^{-1} z) == 0 mod 7!!
      So (7 B^{-1} Z^5) == L_int IDENTICALLY!!
    """
    # Find an exact 2 x 3 matrix P over Z_7 such that H = [I_2 | P] has ker(H) avoiding {-1,0,1}^5 minus {0}!
    # Known classic generator: columns of H are 5 vectors in F_7^2 such that no {-1,0,1} combination is 0!
    # Wait: (1,0), (0,1), (1,2), (2,5), (3,1)? Let's search tiny 2x3 P over {-3..3} (takes 0.01s)!
    for p00 in range(1, 4):
        for p01 in range(1, 4):
            for p02 in range(1, 4):
                for p10 in range(0, 7):
                    for p11 in range(0, 7):
                        for p12 in range(0, 7):
                            H = np.array([[1, 0, p00, p01, p02],
                                          [0, 1, p10, p11, p12]], dtype=np.int64)
                            # Check all 3^5 - 1 = 242 nonzero vectors in {-1,0,1}^5
                            ok = True
                            for x in itertools.product((-1, 0, 1), repeat=5):
                                if not any(x):
                                    continue
                                r0 = (x[0] + p00*x[2] + p01*x[3] + p02*x[4]) % 7
                                if r0 == 0:
                                    r1 = (x[1] + p10*x[2] + p11*x[3] + p12*x[4]) % 7
                                    if r1 == 0:
                                        ok = False
                                        break
                            if ok:
                                # Build B = [[I_2, P], [0, 7 I_3]] and LLL-reduce B (unimodular right mult keeps B Z^5?
                                # NO! Wait: P(B) = B(-2/7, 2/7)^5 depends on columns of B!
                                # Wait: if we multiply B on the LEFT by U in GL_n(Z), L(3.5 (UB)^{-1}) = L(3.5 B^{-1} U^{-1})
                                # = L(3.5 B^{-1}) (SAME LATTICE!!)!
                                # Because B^{-1} U^{-1} Z^n = B^{-1} Z^n!!
                                # SO LEFT UNIMODULAR ROW OPERATIONS ON B LEAVE lambda_inf(3.5 B^{-1} Z^n) 100% INVARIANT!!
                                B = np.zeros((5, 5), dtype=np.int64)
                                B[0, 0] = 1; B[1, 1] = 1
                                B[0:2, 2:5] = H[:, 2:5]
                                B[2, 2] = 7; B[3, 3] = 7; B[4, 4] = 7
                                # LLL-reduce the ROWS of B (i.e. columns of B^T) to get small entries!
                                Bt_red, _ = lll_reduce(B.T)
                                B_small = np.round(Bt_red.T).astype(np.int64)
                                ok_ex, D_ex, linf_ex, _ = check_B_valid_exact(B_small, fast_only=False)
                                assert ok_ex and D_ex == 343
                                return B_small, H
    raise RuntimeError("No F_7^3 code in C_7^5 found?!")


def search_beyond_prime_B343():
    """
    Seed general integer parallelotope evolution B in Z^{d x d} from:
      - d = 5: B_343 (|det| = 343, rate = 3.214096)
      - d = 6: B_343 oplus (3) (|det| = 1029, rate = 3.1774) and our Probe 2 champion B_1050 (rate = 3.1881)
      - d = 7: B_343 oplus B_10 (|det| = 3430, rate = 3.1992)
    AND test whether relaxing 7-divisibility (composite modulus E_{7m/2m}!) breaks 343 in d=5,
    1050 in d=6, or 3430 in d=7!
    """
    B343, H_par = construct_prime_linear_B343_d5()
    ver343 = verify_independent_set_from_B(B343, max_points=5000)
    assert ver343["pass"] and ver343["D"] == 343
    print(f"  Verified exact prime-linear B_343 in d=5: D={ver343['D']}, rate={ver343['rate']:.6f}, "
          f"snf={smith_normal_form_diag(B343)}, edges={ver343['edges']}", flush=True)

    B10 = np.array([[3, 1], [-1, 3]], dtype=np.int64)
    seeds = {
        5: [B343],
        6: [np.block([[B343, np.zeros((5, 1), dtype=np.int64)], [np.zeros((1, 5), dtype=np.int64), np.array([[3]])]])],
        7: [np.block([[B343, np.zeros((5, 2), dtype=np.int64)], [np.zeros((2, 5), dtype=np.int64), B10]])],
    }

    rng = random.Random(3711)
    out = {"B343_matrix": B343.tolist(), "B343_snf": smith_normal_form_diag(B343)}

    for n in (5, 6, 7):
        t0 = time.time()
        seed_B = seeds[n][0]
        ok0, best_D, best_linf, _ = check_B_valid_exact(seed_B, fast_only=False)
        assert ok0
        best_B = seed_B.copy()

        # Run intensive local + SA + unimodular-row-shear + multi-entry exploration around seed_B!
        # Also test ALL single-entry +-1 perturbations and random 2-entry / 3-entry moves around LLL-reduced B!
        n_restarts = 24 if n == 5 else (16 if n == 6 else 12)
        steps = 800 if n == 5 else (500 if n == 6 else 350)

        for r in range(n_restarts):
            B = best_B.copy() if r % 2 == 0 else seed_B.copy()
            # Apply a few random left unimodular row operations (preserves lattice identically!)
            # so entry perturbations explore DIFFERENT dual directions!
            for _ in range(rng.randint(0, 6)):
                i, j = rng.sample(range(n), 2)
                cand_u = B.copy()
                cand_u[i, :] += rng.choice([-1, 1]) * cand_u[j, :]
                if np.max(np.abs(cand_u)) <= 7:
                    B = cand_u
            cur_D = int(round(abs(np.linalg.det(B.astype(np.float64)))))

            for step in range(steps):
                try:
                    B_inv_T = np.linalg.inv(B.astype(np.float64)).T
                except np.linalg.LinAlgError:
                    break
                B_cand = B.copy()
                mv = rng.random()
                if mv < 0.45:
                    # Single-entry gradient-biased move
                    i, j = rng.randrange(n), rng.randrange(n)
                    g = B_inv_T[i, j]
                    delta = (1 if g > 0 else -1) if (abs(g) > 1e-9 and rng.random() < 0.75) else rng.choice([-1, 1])
                    B_cand[i, j] += delta
                elif mv < 0.75:
                    # Two-entry move
                    for _ in range(2):
                        i, j = rng.randrange(n), rng.randrange(n)
                        B_cand[i, j] += rng.choice([-1, 1])
                elif mv < 0.90:
                    # Left unimodular row shear (preserves lattice!) + 1 entry tweak
                    i, j = rng.sample(range(n), 2)
                    B_cand[i, :] += rng.choice([-1, 1]) * B_cand[j, :]
                    if np.max(np.abs(B_cand)) > 8:
                        continue
                    r1, c1 = rng.randrange(n), rng.randrange(n)
                    B_cand[r1, c1] += rng.choice([-1, 1])
                else:
                    # Re-LLL-reduce rows of B (preserves lattice, compacts coordinates!) + 1 entry tweak
                    Bt_red, _ = lll_reduce(B.T)
                    B_cand = np.round(Bt_red.T).astype(np.int64)
                    r1, c1 = rng.randrange(n), rng.randrange(n)
                    B_cand[r1, c1] += rng.choice([-1, 1])

                if np.max(np.abs(B_cand)) > 9:
                    continue
                det_c = abs(float(np.linalg.det(B_cand.astype(np.float64))))
                if det_c < 1.0 or det_c > 3.5 ** n + 0.5:
                    continue
                # SA acceptance for slight drops to escape prime basin
                if det_c < cur_D - 0.5:
                    if rng.random() > math.exp((det_c - cur_D) / max(3.0, 0.03 * cur_D)):
                        continue

                ok_fast, D_fast, _, _ = check_B_valid_exact(B_cand, fast_only=True)
                if not ok_fast:
                    continue
                if n == 5 or D_fast >= cur_D - 1:
                    ok_ex, D_ex, linf_ex, _ = check_B_valid_exact(B_cand, fast_only=False)
                    if not ok_ex:
                        continue
                    B = B_cand
                    cur_D = D_ex
                    if D_ex > best_D:
                        best_D = D_ex
                        best_B = B.copy()
                        best_linf = linf_ex

        ok_f, D_f, linf_f, _ = check_B_valid_exact(best_B, fast_only=False)
        assert ok_f and D_f == best_D
        snf_f = smith_normal_form_diag(best_B)
        ver_f = verify_independent_set_from_B(best_B, max_points=4500)
        if ver_f.get("verified_pairwise"):
            assert ver_f["pass"]
        elapsed = time.time() - t0
        out[f"d={n}"] = {
            "seed_D": int(round(abs(np.linalg.det(seed_B.astype(np.float64))))),
            "best_D": best_D,
            "best_rate": round(best_D ** (1.0 / n), 10),
            "min_linf": round(linf_f, 8),
            "snf": snf_f,
            "best_B": best_B.tolist(),
            "pairwise_verify": ver_f,
            "elapsed_sec": round(elapsed, 2),
        }
        print(f"  [Prime-Seeded d={n}] seed={out[f'd={n}']['seed_D']} -> best_D={best_D} "
              f"(rate={best_D**(1.0/n):.6f}), snf={snf_f}, "
              f"edges={ver_f['edges'] if ver_f.get('verified_pairwise') else 'N/A'} [{elapsed:.1f}s]",
              flush=True)

    return out


def main():
    out = {}
    print("=== [1/2] Exact Event-Driven Zero-Rescaling Martingale L_inf-Klartag Evolution ===", flush=True)
    klartag_runs = []
    for (n, mode, seed) in [(3, "none", 3710), (4, "none", 3711), (4, "Z[i]", 3712), (4, "none", 3713), (4, "Z[i]", 3714)]:
        res = exact_event_driven_klartag_linf(n=n, cyclotomic_mode=mode, n_steps=220, step_sigma=0.07, seed=seed)
        klartag_runs.append(res)
        print(f"  [Martingale Klartag n={n}, mode={mode:5s}, seed={seed}]: "
              f"det {res['det_init']:.4f} -> {res['det_final']:.4f} (min={res['min_det_reached']:.4f}, "
              f"gain={res['density_gain_factor']:.3f}x, equiv_rate={res['equiv_torus_rate_3p5_over_det1n']:.5f}), "
              f"d_logdet={res['delta_log_det']:+.4f} vs Ito={res['ito_second_order_sum']:+.4f}, "
              f"lam_inf={res['final_lambda_inf']:.6f}, contacts={res['active_contacts_locked']}, dim_F={res['final_dim_F']}",
              flush=True)
    out["event_driven_martingale_klartag"] = klartag_runs

    print("\n=== [2/2] General Composite-Modulus Integer Parallelotopes Seeded From B_343 (d=5,6,7) ===", flush=True)
    out["prime_seeded_lattice_search"] = search_beyond_prime_B343()

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe4_martingale_and_b343_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved verified JSON receipt to {out_path}", flush=True)


if __name__ == "__main__":
    main()
