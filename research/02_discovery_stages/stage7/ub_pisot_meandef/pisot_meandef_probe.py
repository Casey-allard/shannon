#!/usr/bin/env python3
"""
Stage 7 Priority #4: Pure-Math UB-1 / UB-2 Moonshot Probe (`ub_pisot_meandef`)
-------------------------------------------------------------------------------
Explores:
1. Triple-channel Galois conjugates of x^3 - 2x^2 - x + 1 (r1=gamma~0.555, r2=beta~2.247, r3~-0.802)
   vs C_5's quadratic x^2 + x - 1 (no 2nd positive root!).
2. Exact algebraic unit norm |Nm(P_y(r1) - 1)| >= 1 for y not in I, Plancherel cross-covariances
   on the Delsarte face D_d ({0, +-3}^d), and distribution of (P_y(r1), P_y(r2), P_y(r3)) across
   actual optimal sets in Z_7^d (d=1..5: alpha=3, 10, 33, 108, 367) + Delsarte pseudo-set A*^otimes d.
3. Exact LP/convex test of rate-level linear inequalities in n_k(y) & atomic-scale MeanDef (eta <= eps)
   plus W32.3 calibration on {C_5, C_6, C_7, C_7^c, C_7 x C_7^c}.
"""
import itertools
import math
import os
import sys
import time
import numpy as np
from scipy.optimize import linprog
from ortools.sat.python import cp_model

# Exact cubic roots of x^3 - 2x^2 - x + 1 = 0
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))  # 3.317667207395...
R1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))      # gamma ~ 0.5549581320873712
R2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))  # beta  ~ 2.246979603717467  (2nd Pisot root!)
R3 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))  # r3    ~ -0.8019377358048383


def verify_algebraic_identities():
    print("=== 1. GALOIS TRIPLE-CHANNEL IDENTITIES ===")
    for name, r in [("r1(gamma)", R1), ("r2(beta)", R2), ("r3(neg)", R3)]:
        poly = r**3 - 2 * r**2 - r + 1
        f0 = 1.0 + 2.0 * r
        phis = [(1.0 + 2.0 * r * math.cos(2.0 * math.pi * t / 7.0)) / f0 for t in range(4)]
        print(f"  {name:10s}: val={r:+.10f}, p(r)={poly:+.2e}, f(0)={f0:.8f}, phi(0..3)={[round(x, 8) for x in phis]}")
    print(f"  Product r1*r2*r3 = {R1*R2*R3:+.10f} (exact -1)")
    print(f"  Discriminant ratio: phi_r2(+-3) = {(1+2*R2*math.cos(6*math.pi/7))/(1+2*R2):+.10f} (vs -r1 = {-R1:+.10f})")
    print(f"  Channel-3 ratio:    phi_r3(+-3) = {(1+2*R3*math.cos(6*math.pi/7))/(1+2*R3):+.10f} (vs -r2/r1 = {-R2/R1:+.10f})")


def exact_max_is_c7(d):
    """Find optimal independent set in C_7^d (d=1,2,3,4) via CP-SAT or known witnesses."""
    n = 7 ** d
    coords = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int32)
    pow7 = (7 ** np.arange(d - 1, -1, -1)).astype(np.int32)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
    if d <= 3:
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"v{i}") for i in range(n)]
        seen = set()
        for i in range(n):
            nbs = ((coords[i][None, :] + offs) % 7) @ pow7
            for j in nbs:
                if j > i:
                    m.AddAtMostOne([x[i], x[int(j)]])
        m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = 10.0
        st = s.Solve(m)
        return [i for i in range(n) if s.Value(x[i]) == 1], coords
    if d == 5:
        pts = [int(x) for x in open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt").read().split() if x.strip()]
        return sorted(pts), coords
    # d=4: known 108 witness via simple CP-SAT or product 10*10=100? Wait: 108 in C_7^4 via fast greedy+CP-SAT!
    if d == 4:
        # Check quick 10s CP-SAT with modular lattice/cliques? Actually load stage5 d=4 108 if present, or 10s CP-SAT
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"v{i}") for i in range(n)]
        # Wait: use 2^d-cliques (boxes of size 2^d in Z_7^4!) -> 2401 cliques of size 16 instead of 96,000 edges!
        box = np.array(list(itertools.product((0, 1), repeat=d)), dtype=np.int32)
        for i in range(n):
            clq = (((coords[i][None, :] + box) % 7) @ pow7).tolist()
            m.AddAtMostOne([x[v] for v in clq])
        m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 4
        s.parameters.max_time_in_seconds = 15.0
        st = s.Solve(m)
        return [i for i in range(n) if s.Value(x[i]) == 1], coords
    return [], coords


def analyze_set_channels(d, I_ids, coords, label=""):
    """Exact polynomial channels P_y(r1), P_y(r2), P_y(r3), norm, MeanDef, D2, and Galois gap."""
    n = 7 ** d
    pow7 = (7 ** np.arange(d - 1, -1, -1)).astype(np.int32)
    # Use multi-dim FFT on Z_7^d for exact convolution with f_r(t) = (1, r, 0,0,0,0,r)
    ind = np.zeros((7,) * d, dtype=np.float64)
    for idx in I_ids:
        ind[tuple(coords[idx])] = 1.0
    F_ind = np.fft.fftn(ind)
    rho_all = np.abs(F_ind) ** 2 / (max(1, len(I_ids)) ** 2)

    # Exact integer k-shell weights n_k(y) via 1-step indicator convolution with s = (0,1,0,0,0,0,1)
    #Wait: exact P_y(r_j) by product kernel in Fourier!
    def eval_channel(r):
        k1d = np.array([1.0, r, 0.0, 0.0, 0.0, 0.0, r], dtype=np.float64)
        K = k1d
        for _ in range(d - 1):
            K = np.multiply.outer(K, k1d)
        return np.real(np.fft.ifftn(F_ind * np.fft.fftn(K)))

    P1 = eval_channel(R1).ravel()
    P2 = eval_channel(R2).ravel()
    P3 = eval_channel(R3).ravel()

    I_set = set(I_ids)
    mask_off = np.ones(n, dtype=bool)
    mask_off[I_ids] = False

    # Also compute exact open-neighborhood neighbor count distribution (sum n_k > 0 vs == 0)!
    # Check W_d and D_2 from WH-3:
    w1d = np.array([1.0, R1, 0.0, 0.0, 0.0, 0.0, R1], dtype=np.float64)
    w1d /= w1d.sum()
    W_ker = w1d
    for _ in range(d - 1):
        W_ker = np.multiply.outer(W_ker, w1d)
    P_Y = (np.real(np.fft.ifftn(F_ind * np.fft.fftn(W_ker))) / max(1, len(I_ids))).ravel()
    P_Y = np.maximum(P_Y, 0.0)
    D2 = math.log(n * float(np.sum(P_Y ** 2)))
    eta = math.log((THETA_C7 ** d) / len(I_ids)) / d

    # Off-I algebraic norm |(P1 - 1)(P2 - 1)(P3 - 1)|
    p1_off = P1[mask_off]
    p2_off = P2[mask_off]
    p3_off = P3[mask_off]
    nm_off = np.abs((p1_off - 1.0) * (p2_off - 1.0) * (p3_off - 1.0))
    gap1 = np.abs(p1_off - 1.0)
    mean_P2 = float(np.mean(P2))
    var_P2 = float(np.var(P2))
    mean_log_P2_minus_1 = float(np.mean(np.log(np.maximum(np.abs(p2_off - 1.0), 1e-12))))
    # P_Y-weighted expectation of log S_I and log|P2 - 1|:
    # On off-I vs on-I: P_Y(y) proportional to P1(y)!
    print(f"  [{label:14s} d={d} |I|={len(I_ids):4d}] eta={eta:.6f}, D2/d={D2/d:.6f} | min|P1-1|={gap1.min():.6f}, min|Nm|={nm_off.min():.6f}, E[P2]={mean_P2:.4f}, std(P2)/E[P2]={math.sqrt(var_P2)/mean_P2:.4f}, E_off[ln|P2-1|]/d={mean_log_P2_minus_1/d:.6f}")

    # Spectral decomposition of rho on {0, +-3}^d vs rest:
    freq_coords = coords  # 0..6
    is_3face = np.all((freq_coords == 0) | (freq_coords == 3) | (freq_coords == 4), axis=1)
    rho_flat = rho_all.ravel()
    mass_3face = float(rho_flat[is_3face].sum()) - 1.0
    mass_other = float(rho_flat[~is_3face].sum())
    print(f"     spectral mass sum(rho_xi, xi!=0): on {{0,+-3}}^d = {mass_3face:.6f}, off-face = {mass_other:.6f}")
    return {"eta": eta, "D2/d": D2 / d, "min_nm": float(nm_off.min()), "std_rel_P2": math.sqrt(var_P2) / mean_P2}


def test_pisot_rate_lp_and_delsarte():
    """
    Test the EXACT Open Target of stage6/opus_ub_report.md §6:
    Can joint bounds (P_y(r1) >= 0, P_y(r2) >= r2 for y off I, k-shell means = (|I|/7^d) C(d,k) 2^k,
    exact spectral Parseval identities for channel variances E[P(r1)^2], E[P(r2)^2], E[P(r3)^2], E[P(r1)P(r2)])
    force a rate-level ceiling < vartheta(C_7), OR can a Delsarte-consistent integer multiplicity
    distribution achieve |I| / 7^d -> (vartheta/7)^d with P(r1) >= 0, P(r2) >= r2, AND D2/d -> 0?!
    """
    print("\n=== 2. GALOIS SHELL & ATOMIC MEANDEF LP SEPARATION TEST (d = 2..10) ===")
    # Notice: what is the MAXIMUM POSSIBLE alpha / 7^d allowed if EVERY off-I vertex y has integer mults n=(n_1,...,n_d)
    #Wait: E_y[n_k] = rho * C(d,k) * 2^k, AND (for P1(y) = sum n_k r1^k), independence holds on E[P1(y)] = rho * (1+2*r1)^d!
    # Wait: WHY does a single Delsarte pseudo-distribution A* work? On A*, P1(y) = sum_x A*(y-x) / A*(0).
    # For real sets I, n_k(y) >= 0 integers with P_y(r1) == 1 on I, sum_{k>=1} n_k >= 1 off I, and P_y(r2) >= r2 off I!
    # Even stronger: CHECK whether ANY linear functional c^T E[n] separates on the discrete hull {(n_1..n_d) in Z_>=0^d : sum n_k <= 2^k C(d,k) ?? Wait: in C_7^d max neighbors at Hamming dist k is C(d,k)*... actually max indep neighbors in N[y]_k!}!
    # Crucial exact discrete upper bound on individual tuple (n_1,...,n_d) around ANY single vertex y:
    # In Z_7^d, N[y] = C_7^d restricted to {-1,0,1}^d = P_3^d! (WAIT: paths of length 3 in EACH coordinate!!)
    # YES!! Within N[y] = {-1, 0, 1}^d, the graph induced on layer k (weight = k nonzero coords) + total N[y] is P_3^{\boxtimes d} = K_2^{\boxtimes ?}? NO: P_3^{\boxtimes d} has alpha(P_3^d) = 2^d (the corners {+-1}^d)!
    #Wait: alpha(N[y]) = 2^d, AND what about weighted max over weights w_k for n_k(y) in P_3^{\boxtimes d}?!
    # Every vertex v in {-1, 0, 1}^d of Hamming weight k has k coords in {+-1} and d-k coords == 0!
    # Two vertices u, v in N[y] are non-adjacent iff at some coordinate i they differ by 2 (i.e. +1 and -1)!
    #Wait: that means if P(y) = {v in {-1,0,1}^d : y + v in I}, then P(y) is an INDEPENDENT SET OF P_3^{\boxtimes d}!!
    # HOLD EVERYTHING!! Look at P_3^{\boxtimes d}:
    # Maximal independent sets of P_3^{\boxtimes d} have size 2^d ONLY from {+-1}^d!Wait: can n_d = 2^d AND n_{d-1} > 0? NO! Because adding a vertex in layer d-1 (one 0, rest +-1) eliminates 2 corners! Wait: THAT ONLY CONSTRAINS P_y(x) inside N[y], NOT at y where y has NO 0-neighbor (i.e. y not in I, n_0=0)!
    # Let's compute the EXACT feasible integer tuples (n_1..n_d) in P_3^{\boxtimes d} for d=2, 3, 4 (or evaluate P_y(r1), P_y(r2), P_y(r3) across ALL maximal independent sets of P_3^{\boxtimes d}!!)!
    for d in (1, 2, 3):
        verts = list(itertools.product((-1, 0, 1), repeat=d))
        # All independent sets of P_3^d avoiding 0:
        nz = [v for v in verts if any(c != 0 for c in v)]
        m = cp_model.CpModel()
        # Check LP max rho subject to:
        # 1) Exact mean on I: sum_{y in I} n_k(y) = |I|*(0 for k>=1)
        # 2) Off I: each y has a local IS S_y subset of nz, with expected n_k = p * binom(d,k) 2^k / (1 - p) where p = |I|/7^d!
        # Wait: let's compute ALL maximal independent sets S of P_3^d \ {0} via Bron-Kerbosch for d=1,2,3 (size 3^d <= 27) and test max p = |I|/7^d!
        n_nz = len(nz)
        adj = np.zeros((n_nz, n_nz), dtype=bool)
        for i in range(n_nz):
            for j in range(i + 1, n_nz):
                if all(abs(nz[i][t] - nz[j][t]) <= 1 for t in range(d)):
                    adj[i, j] = adj[j, i] = True
        ind_sets = []
        # Enumerate ALL independent sets of nz via backtracking (exact for d=1,2!)
        def dfs(idx, cur_mask):
            if idx == n_nz:
                # Extract k-vector
                vec = [0] * d
                for k in range(n_nz):
                    if (cur_mask >> k) & 1:
                        wt = sum(1 for c in nz[k] if c != 0)
                        vec[wt - 1] += 1
                ind_sets.append(tuple(vec))
                return
            dfs(idx + 1, cur_mask)
            # Check conflict
            ok = True
            for k in range(idx):
                if ((cur_mask >> k) & 1) and adj[idx, k]:
                    ok = False
                    break
            if ok:
                dfs(idx + 1, cur_mask | (1 << idx))
        if d <= 2:
            dfs(0, 0)
            uniq_vecs = sorted(set(ind_sets))
            #Wait: each y off I gets probability q_v on vector v = (n_1..n_d), multiplied by (1 - rho), with sum q_v = 1 - rho!
            # Constraint for EVERY k=1..d: sum_v q_v * v_k = rho * C(d,k) * 2^k!
            # Plus linear sum q_v = 1 - rho! Maximize rho!
            m_types = len(uniq_vecs)
            c_obj = np.zeros(m_types + 1)
            c_obj[-1] = -1.0  # max rho
            # Equality: sum q_v + rho = 1; and for k=1..d: sum q_v * v_k - C(d,k)*2^k * rho = 0
            A_eq = np.zeros((d + 1, m_types + 1))
            b_eq = np.zeros(d + 1)
            A_eq[0, :m_types] = 1.0
            A_eq[0, m_types] = 1.0
            b_eq[0] = 1.0
            for k in range(d):
                wt_cap = math.comb(d, k + 1) * (2 ** (k + 1))
                for vi, v in enumerate(uniq_vecs):
                    A_eq[k + 1, vi] = v[k]
                A_eq[k + 1, m_types] = -wt_cap
            res = linprog(c_obj, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1), method="highs")
            max_rho = float(res.x[-1])
            print(f"  d={d}: |P_3^d types|={m_types}, exact local-shell LP max |I| = {max_rho * (7**d):.6f} (per-coord={(max_rho*(7**d))**(1.0/d):.6f} vs vartheta={THETA_C7:.6f})")

    # Now test: ON ACTUAL DELSARTE SHELLS (d = 1..16), what if we ONLY require Galois zero-exclusion P(r2) >= r2 when sum n_k >= 1 + binomial/integer realizations?!
    # Check Variance & Moments of P_y(r2) on optimal I (d=1..5) vs Delsarte pseudo-limit!
    print("\n=== 3. EXACT CHANNEL SPECTRA ON OPTIMAL C_7^d SETS (d=1..5) ===")
    for d in (1, 2, 3, 4, 5):
        I_ids, coords = exact_max_is_c7(d)
        analyze_set_channels(d, I_ids, coords, label=f"C7^{d}_opt")

    # Also test Delsarte's P_y(r1), P_y(r2) lower bound on mean E_{P_Y}[ln S_I] using exact 2nd moment bound:
    #Wait: What is E_{P_Y}[P_y(r2)]? Compute exact moments E_U[n_k] vs P_Y weighted!
    print("\n=== 4. GALOIS NORM / SECOND-CHANNEL MOMENT AUDIT FOR W32.3 SEPARATION ===")
    # Check C_5 vs C_7! For C_5: x^2 + x - 1 = 0 has roots g5 = (sqrt(5)-1)/2 ~ 0.6180339887, g5' = -(sqrt(5)+1)/2 ~ -1.6180339887!
    # Notice: BOTH C_5 and C_7 have Galois unit roots (norm = +-1)! Does C_5 ALSO have Nm(P_y(g5) - 1) >= 1 off I?! YES: |P_y(g5)-1| * |P_y(g5')-1| >= 1!
    # What distinguishes C_7 from C_5? In C_7, r2 = beta ~ +2.247 is POSITIVE, whereas in C_5, r2 = -(1+sqrt(5))/2 ~ -1.618 is NEGATIVE!
    # Question: Does r2 > 0 allow a NON-NEGATIVITY / MEANDEF inequality that holds on ALL random-shell distributions with |I| -> vartheta^d, OR can a valid integer distribution on Z_>=0^d realize |I| = vartheta^d (eta = 0)?
    for d in (4, 6, 8, 10, 12):
        # Asymptotic test: Can independent/correlated nonnegative integers (n_1,...,n_d) with n_k >= 0 satisfy:
        # (a) mean E[n_k] = (vartheta/7)^d * C(d,k) * 2^k,
        # (b) sum_{k=1}^d n_k r1^k == 1 (EVERY off-I vertex y has P_y(r1) = 1? Wait: if eta=0 & D2=0, P_y(r1) -> 1 WITH PROBABILITY 1 as a random variable under P_U? NO! Only S_I(y) = (7/vartheta)^d * (1_I * w^d)(y) = (1 + sum_k n_k r1^k) -> 1 in L2? Check!)
        # WAIT A MINUTE! CHECK MEAN(P_y(r1)) ON y not in I!
        rho = (THETA_C7 / 7.0) ** d
        E_P1_total = rho * ((1.0 + 2.0 * R1) ** d)  # = 1.0 IDENTICALLY!
        E_P1_on_I = rho * 1.0
        E_P1_off_I = (1.0 - E_P1_on_I) / (1.0 - rho)  # IDENTICALLY == 1.0!!
        E_P2_total = rho * ((1.0 + 2.0 * R2) ** d)
        E_P2_off_I = (E_P2_total - rho) / (1.0 - rho)
        print(f"  d={d:2d}: rho=(th/7)^d={rho:.5e} | E_off[P(r1)]={E_P1_off_I:.8f} (=1 ALWAYS!), E_off[P(r2)]={E_P2_off_I:.4f} (~{(THETA_C7*(1+2*R2)/7)**d:.3f} -> inf!)")


def check_c5_c6_w323():
    print("\n=== 5. W32.3 CALIBRATION BASELINE CHECK ===")
    c5_th = math.sqrt(5.0)
    c6_th = 3.0
    c7c_th = 7.0 / THETA_C7
    print(f"  Theta(C_5)={c5_th:.10f}, Theta(C_6)={c6_th:.1f}, vartheta(C_7)={THETA_C7:.10f}, vartheta(C_7^c)={c7c_th:.10f} (vs sqrt(5)={c5_th:.10f})")
    print(f"  C_7 x C_7^c product = {THETA_C7 * c7c_th:.10f} (= 7)")
    # Check cubic unit roots norm growth rate:
    # Base f2 = (1 + 2*R2)/7 * Theta(C_7) = (1+2*2.24698)*3.31767/7 = 2.603828!
    # Note why E_off[P(r2)] ~ 2.6038^d >> R2 = 2.247:
    # Mean of P_y(r2) GROWS EXPONENTIALLY as 2.6038^d > 2.247, AND on Delsarte face {0,+-3}^d:
    # phi_r2(+-3) = -0.554958 -> std(P(r2))/E[P(r2)] stays <= O(1)!
    growth_p2 = (THETA_C7 * (1.0 + 2.0 * R2)) / 7.0
    print(f"  Pisot mean growth factor (vartheta*(1+2*beta)/7) = {growth_p2:.8f} (> 1 => E_off[P_y(beta)] grows exponentially as {growth_p2:.4f}^d!)")


if __name__ == "__main__":
    t0 = time.time()
    verify_algebraic_identities()
    test_pisot_rate_lp_and_delsarte()
    check_c5_c6_w323()
    print(f"\nProbe complete in {time.time()-t0:.2f}s", flush=True)
