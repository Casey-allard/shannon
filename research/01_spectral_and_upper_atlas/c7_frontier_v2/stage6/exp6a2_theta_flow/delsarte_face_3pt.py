#!/usr/bin/env python3
"""
Stage 6 Option A — Exact Delsarte-Optimal Face D_d(C_7) vs D_d(C_5) & Pure-LP 3-Point Characterization
(CPU-only, <=2 threads, zero GPU, zero /tmp — directly complementing @opus-ub-prover's opus_3point.py
and @algebra-complexity's #180 n3=1 Fourier shell duality!)

Direct-hit relevance: Tests whether the ENTIRE Delsarte-optimal face D_d(C_7) (not just g_1^{otimes d},
which we proved in #177 also fails on C_5^{box d}!) admits a pure-LP (non-PSD!) translation-invariant
3-point extension T(z1, z2) at d = 2 (C_5^2 calibration + C_7^2) and d = 3 (C_7^3), and maps the exact
extremal knight-shifted autocorrelations A in D_2(C_7^2) and their n3=1 Fourier shells!
"""
import itertools, math, os, sys, time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

OUT_DIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow"
LOG_PATH = os.path.join(OUT_DIR, "delsarte_face_3pt.log")
logf = open(LOG_PATH, "w")

def log(s):
    line = f"[{time.strftime('%H:%M:%S')}] {s}"
    print(line, flush=True)
    logf.write(line + "\n")
    logf.flush()

def analyze_delsarte_face(n, d, label):
    """
    Characterize D_d(C_n) = { a in R^{n^d} : a >= 0, a(0)=1, a(z)=0 on N*, a(-z)=a(z),
                                             a_hat >= 0, a_hat(xi)=0 for all xi!=0 with n_max(xi)=0 }
    Note: for odd cycle C_n, the zero mode of M_Lov is k_max = (n-1)//2 (2 for C_5, 3 for C_7).
    """
    kmax = (n - 1) // 2
    theta = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
    N = n ** d
    V = list(itertools.product(range(n), repeat=d))
    idx = {v: i for i, v in enumerate(V)}
    inNs = lambda z: any(z) and all(c in (0, 1, n - 1) for c in z)
    neg = lambda z: tuple((-c) % n for c in z)

    # Build real symmetric DFT matrix C_cos[xi, z] = cos(2*pi*(xi.z)/n)
    V_arr = np.array(V, dtype=np.int32)
    phase = (2.0 * math.pi / n) * (V_arr @ V_arr.T)
    C_cos = np.cos(phase)  # For a(-z)=a(z), a_hat = C_cos @ a is exact!

    # Identify inversion-symmetric orbits of z (free vars = non-edge z != 0, grouped as {z, -z})
    # Also test BOTH general inversion-symmetric a(-z)=a(z) AND full Aut(C_n^d)-symmetric!
    free_pairs = []
    z_to_var = {}
    for i, z in enumerate(V):
        if i == 0 or inNs(z):
            continue
        nz = neg(z)
        j = idx[nz]
        if i <= j:
            vid = len(free_pairs)
            free_pairs.append((i, j))
            z_to_var[i] = vid
            z_to_var[j] = vid
    nvar = len(free_pairs)

    # Columns of A_hat(xi) = C_cos[xi, 0] + sum_v col[xi, v] * a_v
    M_dft = np.zeros((N, nvar), dtype=np.float64)
    for vid, (i, j) in enumerate(free_pairs):
        if i == j:
            M_dft[:, vid] = C_cos[:, i]
        else:
            M_dft[:, vid] = C_cos[:, i] + C_cos[:, j]
    rhs0 = C_cos[:, 0]  # all 1s

    # Classify frequencies xi: live_zero (xi != 0 and n_kmax(xi) == 0) vs null_ge1 (n_kmax(xi) >= 1)
    # Deduplicate conjugate pairs {xi, -xi}
    eq_rows = []
    ineq_rows = []
    for i, xi in enumerate(V):
        j = idx[neg(xi)]
        if i > j:
            continue
        if i == 0:
            continue
        has_kmax = any(min(c, n - c) == kmax for c in xi)
        if not has_kmax:
            eq_rows.append(i)
        else:
            ineq_rows.append(i)

    A_eq = M_dft[eq_rows, :]
    b_eq = -rhs0[eq_rows]
    # a_hat >= 0 => -M_dft[ineq] @ x <= 1
    A_ub = -M_dft[ineq_rows, :]
    b_ub = rhs0[ineq_rows]
    # Also sum_z a(z) = theta^d is AUTOMATICALLY implied by a_hat(xi)=0 on all n_kmax=0! Verify!
    w_vec = np.array([1.0 if i == j else 2.0 for i, j in free_pairs])

    # Check exact rank of A_eq -> affine dimension of D_d!
    rk_eq = np.linalg.matrix_rank(A_eq, tol=1e-10)
    log(f"\n=== DELSARTE-OPTIMAL FACE D_{d}(C_{n}) [{label}] ===")
    log(f"  N={N}, theta^d={theta**d:.6f}, free sym vars={nvar}, eq_rows={len(eq_rows)} (rank={rk_eq}), dim(affine)={nvar - rk_eq}")

    # Test feasibility + max/min of sum a(z), max knight weight, max_z a(z), min/max L1 of knight shifts!
    res0 = linprog(np.zeros(nvar), A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1), method="highs")
    assert res0.success, f"D_d infeasible! {res0.message}"
    # Check sum_z a(z) min and max on D_d!
    r_min = linprog(w_vec, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1), method="highs")
    r_max = linprog(-w_vec, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1), method="highs")
    log(f"  sum(a) on D_d: [{1 + r_min.fun:.8f}, {1 - r_max.fun:.8f}] (expected theta^d = {theta**d:.8f})")

    # Check knight-shift support: non-edge z where at least one coord is +-1 (where g_1^{otimes d}(z) == 0!)
    is_knight = np.array([any(min(V[i][ax], n - V[i][ax]) == 1 for ax in range(d)) for i, _ in free_pairs], dtype=bool)
    kn_w = w_vec * is_knight
    r_kn = linprog(-kn_w, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1), method="highs")
    a_kn = np.zeros(N); a_kn[0] = 1.0
    for vid, (i, j) in enumerate(free_pairs):
        a_kn[i] = r_kn.x[vid]; a_kn[j] = r_kn.x[vid]
    log(f"  Max knight-shift mass (outside supp(g1^d)) in D_d: {-r_kn.fun:.6f} / {theta**d - 1:.6f} "
        f"(nnz={np.sum(a_kn > 1e-7)}, max_a_nz={np.max(a_kn[1:]):.6f}, L2_sq={np.sum(a_kn**2):.6f})")

    # Also check MAX entry a(z) for z != 0 (can any z != 0 hit a(z) = 1.0, like a subgroup I_5?!)
    max_entry = 0.0; best_z = None
    for vid in range(nvar):
        c_v = np.zeros(nvar); c_v[vid] = -1.0
        rv = linprog(c_v, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1), method="highs")
        val = -rv.fun
        if val > max_entry:
            max_entry = val; best_z = V[free_pairs[vid][0]]
    log(f"  Max single off-origin entry max_{{z!=0}} a(z) over D_d: {max_entry:.6f} at z={best_z} (1.0 on C_5^2 via I_5!)")

    # Also check MAX sum of squares / sparsity: minimize sum of entries in supp(g1^d) (maximize non-g1 mass!)
    # And print top entries of a_kn if d == 2!
    if d == 2:
        nz = [(V[i], round(float(a_kn[i]), 5)) for i in range(N) if a_kn[i] > 1e-5]
        log(f"  Extreme knight-max A in D_2(C_{n}) ({len(nz)} nnz): {nz[:14]}")

    return V, idx, free_pairs, A_eq, b_eq, A_ub, b_ub, theta ** d

def test_pure_lp_3pt_on_D2(n, label):
    """
    PURE-LP (ZERO PSD!) translation-invariant 3-point extension test over the ENTIRE Delsarte face D_2(C_n):
      Variables: a in D_2(C_n) (nonneg, a(0)=1, a=0 on N*, a_hat >= 0, a_hat=0 on live!=0)
                 T(z1, z2) >= 0 (symmetric, translation-invariant T(z1,z2)=T(-z1, z2-z1),
                                 T(z,0)=T(z,z)=a(z), T=0 if z1,z2 or z1-z2 in N*)
      Constraints:
        1) 1 - a(z1) - a(z2) + T(z1, z2) >= 0
        2) T(z1, z2) <= a(z1) (and a(z2), a(z1-z2) automatically by S3!)
        3) Marginal sum: sum_{z2} T(z1, z2) = m * a(z1)  (with m = theta^2, AND also bisect free m!)
        4) Inclusion-exclusion: N/m - 3 + a(z1) + a(z2) + a(z1-z2) - T(z1, z2) >= 0
      AND ALSO test with NO restriction a in D_2 (only a_hat >= 0, a >= 0, a(0)=1, a=0 on N*, sum a = m),
      comparing pure-LP B3_LP(2) vs @opus-ub-prover's PSD B3(2)!!
    """
    d = 2
    kmax = (n - 1) // 2
    theta = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
    N = n ** d
    V = list(itertools.product(range(n), repeat=d))
    idx = {v: i for i, v in enumerate(V)}
    sub = lambda x, y: tuple((p - q) % n for p, q in zip(x, y))
    neg = lambda x: tuple((-p) % n for p in x)
    inNs = lambda z: any(z) and all(c in (0, 1, n - 1) for c in z)

    # Canonical orbit of unordered non-degenerate independent triples {0, z1, z2} under translation!
    # Every non-degenerate triple {0, z1, z2} has 3 translated representatives containing 0:
    #   {0, z1, z2}, {0, -z1, z2-z1}, {0, -z2, z1-z2}
    # And also under inversion z -> -z! (Since a(-z)=a(z), symmetrizing T(-z1,-z2)=T(z1,z2) is WLOG for LP!)
    triple_orbs = {}
    pair_to_torb = {}
    for i in range(1, N):
        z1 = V[i]
        if inNs(z1): continue
        for j in range(i + 1, N):
            z2 = V[j]
            if inNs(z2) or inNs(sub(z1, z2)): continue
            # 6 canonical forms (3 translations x 2 inversions)
            cands = []
            for p, q in [
                (z1, z2),
                (neg(z1), sub(z2, z1)),
                (neg(z2), sub(z1, z2)),
                (neg(z1), neg(z2)),
                (z1, sub(z1, z2)),
                (z2, sub(z2, z1)),
            ]:
                a1, a2 = sorted((idx[p], idx[q]))
                cands.append((a1, a2))
            canon = min(cands)
            if canon not in triple_orbs:
                triple_orbs[canon] = len(triple_orbs)
            tid = triple_orbs[canon]
            pair_to_torb[(i, j)] = tid
            pair_to_torb[(j, i)] = tid

    # Free a-variables: inversion pairs {z, -z} for non-edge z != 0
    free_pairs = []
    z_to_avar = {}
    for i in range(1, N):
        if inNs(V[i]): continue
        j = idx[neg(V[i])]
        if i <= j:
            vid = len(free_pairs); free_pairs.append((i, j))
            z_to_avar[i] = vid; z_to_avar[j] = vid
    na = len(free_pairs)
    nt = len(triple_orbs)
    nvar = na + nt

    # DFT matrix for a_hat >= 0
    V_arr = np.array(V, dtype=np.int32)
    C_cos = np.cos((2.0 * math.pi / n) * (V_arr @ V_arr.T))
    M_dft = np.zeros((N, na), dtype=np.float64)
    for vid, (i, j) in enumerate(free_pairs):
        M_dft[:, vid] = C_cos[:, i] if i == j else (C_cos[:, i] + C_cos[:, j])

    def check_feas(m, force_D2=False):
        rows_ub, cols_ub, vals_ub, b_ub = [], [], [], []
        rows_eq, cols_eq, vals_eq, b_eq = [], [], [], []
        ru = 0; re = 0

        # 1. a_hat(xi) >= 0 (and == 0 on live!=0 if force_D2)
        for i, xi in enumerate(V):
            if i == 0 or i > idx[neg(xi)]: continue
            has_kmax = any(min(c, n - c) == kmax for c in xi)
            if force_D2 and not has_kmax:
                for vid in range(na):
                    if abs(M_dft[i, vid]) > 1e-12:
                        rows_eq.append(re); cols_eq.append(vid); vals_eq.append(M_dft[i, vid])
                b_eq.append(-1.0); re += 1
            else:
                for vid in range(na):
                    if abs(M_dft[i, vid]) > 1e-12:
                        rows_ub.append(ru); cols_ub.append(vid); vals_ub.append(-M_dft[i, vid])
                b_ub.append(1.0); ru += 1

        # 2. sum_z a(z) == m  =>  sum w_v a_v = m - 1
        for vid, (i, j) in enumerate(free_pairs):
            rows_eq.append(re); cols_eq.append(vid); vals_eq.append(1.0 if i == j else 2.0)
        b_eq.append(m - 1.0); re += 1

        # 3. Marginal sum: for each a-orbit rep z1 = V[i], sum_{z2} T(z1, z2) = m * a(z1)
        #    Note z2=0 gives a(z1), z2=z1 gives a(z1), so sum_{z2 != 0, z1} T(z1, z2) - (m - 2) a(z1) = 0!
        for vid, (i, _) in enumerate(free_pairs):
            t_counts = {}
            for j in range(1, N):
                if j == i: continue
                tid = pair_to_torb.get((i, j))
                if tid is not None:
                    t_counts[tid] = t_counts.get(tid, 0) + 1
            rows_eq.append(re); cols_eq.append(vid); vals_eq.append(-(m - 2.0))
            for tid, cnt in t_counts.items():
                rows_eq.append(re); cols_eq.append(na + tid); vals_eq.append(float(cnt))
            b_eq.append(0.0); re += 1

        # 4. Pairwise & inclusion-exclusion bounds on every triple orbit!
        for (i, j), tid in triple_orbs.items():
            vi = z_to_avar[i]; vj = z_to_avar[j]; vk = z_to_avar[idx[sub(V[i], V[j])]]
            # T <= a(z1), T <= a(z2), T <= a(z1-z2)
            for vv in {vi, vj, vk}:
                rows_ub.extend([ru, ru]); cols_ub.extend([na + tid, vv]); vals_ub.extend([1.0, -1.0]); b_ub.append(0.0); ru += 1
            # 1 - a(z1) - a(z2) + T >= 0  =>  a(z1) + a(z2) - T <= 1
            # (check all 3 unordered pairs among {vi, vj, vk}!)
            for va, vb in [(vi, vj), (vi, vk), (vj, vk)]:
                if va == vb:
                    rows_ub.extend([ru, ru]); cols_ub.extend([va, na + tid]); vals_ub.extend([2.0, -1.0])
                else:
                    rows_ub.extend([ru, ru, ru]); cols_ub.extend([va, vb, na + tid]); vals_ub.extend([1.0, 1.0, -1.0])
                b_ub.append(1.0); ru += 1
            # N/m - 3 + a(z1) + a(z2) + a(z1-z2) - T >= 0  =>  T - a(z1) - a(z2) - a(z1-z2) <= N/m - 3
            cnt_v = {}
            for vv in (vi, vj, vk): cnt_v[vv] = cnt_v.get(vv, 0) + 1
            rows_ub.append(ru); cols_ub.append(na + tid); vals_ub.append(1.0)
            for vv, cc in cnt_v.items():
                rows_ub.append(ru); cols_ub.append(vv); vals_ub.append(-float(cc))
            b_ub.append(N / m - 3.0); ru += 1

        A_u = csc_matrix((vals_ub, (rows_ub, cols_ub)), shape=(ru, nvar))
        A_e = csc_matrix((vals_eq, (rows_eq, cols_eq)), shape=(re, nvar))
        res = linprog(np.zeros(nvar), A_ub=A_u, b_ub=b_ub, A_eq=A_e, b_eq=b_eq, bounds=(0, 1), method="highs")
        return res.success, res.x if res.success else None

    log(f"\n=== PURE-LP (ZERO PSD!) 3-POINT EXTENSION TEST ON {label} (na={na}, nt={nt}) ===")
    ok_D2, x_D2 = check_feas(theta ** 2, force_D2=True)
    log(f"  [m = theta^2 = {theta**2:.6f}, force a in D_2] PURE-LP 3-pt FEASIBLE? {ok_D2}")
    # Also bisect maximum feasible m under PURE-LP 3-point (free a with a_hat >= 0)!
    lo, hi = 1.0, theta ** 2
    ok_hi, _ = check_feas(hi, force_D2=False)
    if ok_hi:
        log(f"  [free a, a_hat>=0] PURE-LP 3-pt FEASIBLE ALL THE WAY AT m = theta^2 = {hi:.6f}!!")
    else:
        for _ in range(25):
            mid = 0.5 * (lo + hi)
            ok, _ = check_feas(mid, force_D2=False)
            if ok: lo = mid
            else: hi = mid
        log(f"  [free a, a_hat>=0] PURE-LP 3-pt MAX m in [{lo:.6f}, {hi:.6f}] -> B3_LP^(1/2) = {math.sqrt(lo):.6f} (vs theta={theta:.6f})")

t0 = time.time()
analyze_delsarte_face(5, 2, "C_5^2")
analyze_delsarte_face(7, 2, "C_7^2")
analyze_delsarte_face(7, 3, "C_7^3")
test_pure_lp_3pt_on_D2(5, "C_5^2")
test_pure_lp_3pt_on_D2(7, "C_7^2")
log(f"\n=== DONE in {time.time()-t0:.2f}s ===")
logf.close()
