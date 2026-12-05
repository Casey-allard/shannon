#!/usr/bin/env python3
"""
field-fluid: Fast, Numerically Exact B_d-Wedderburn Computation of:
  - Standard Schrijver 3-point SDP S3(d) (single linear SDP, zero bisection!)
  - Zero-variance 3-point SDP B3(d) (sum_j T[i,j] == m * a[i])
on C_5^d and C_7^d for d = 1, 2, 3, restricting T strictly to V_free (non-edge vertices)
so Slater's condition holds and CLARABEL converges to ~1e-8 in milliseconds!

Also checks the exact Fourier spectrum of optimal B3(2) & B3(3) primal solutions
and compares S3(d)^{1/d}, B3(d)^{1/d}, alpha(C_n^d)^{1/d}, and theta(C_n).

CPU-only (<= 2 threads), zero GPU, zero /tmp.
"""
import itertools
import math
import time
import numpy as np
import cvxpy as cp

t_start = time.time()


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def c_theta(n):
    c = 1.0 / (2.0 * math.cos(math.pi / n))
    th = n / (1.0 + 2.0 * c)
    return c, th


def in_Nstar(z, n):
    return any(x != 0 for x in z) and all(x in (0, 1, n - 1) for x in z)


def sub_t(a, b, n):
    return tuple((x - y) % n for x, y in zip(a, b))


def neg_t(a, n):
    return tuple((-x) % n for x in a)


def canon_Bn(z, n):
    return tuple(sorted(min(x, n - x) for x in z))


def build_Bd_group_on(V, n, d):
    idx = {v: i for i, v in enumerate(V)}
    N = len(V)
    perms = []
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product((1, -1), repeat=d):
            arr = np.empty(N, dtype=np.int32)
            for i, v in enumerate(V):
                nv = tuple((signs[k] * v[perm[k]]) % n for k in range(d))
                arr[i] = idx[nv]
            perms.append(arr)
    return idx, perms


def block_diagonalize_commutant(N, perms):
    rng = np.random.default_rng(2026)
    G_size = len(perms)
    perm_tuples = [tuple(p) for p in perms]
    perm_to_id = {t: i for i, t in enumerate(perm_tuples)}
    invs = []
    for p in perms:
        inv = np.empty(N, dtype=np.int32)
        inv[p] = np.arange(N, dtype=np.int32)
        invs.append(inv)
    visited = [False] * G_size
    classes = []
    for i in range(G_size):
        if visited[i]:
            continue
        cls = set()
        for g in range(G_size):
            c = tuple(perms[g][perms[i][invs[g]]])
            cls.add(perm_to_id[c])
        for cid in cls:
            visited[cid] = True
        classes.append(sorted(cls))

    Z = np.zeros((N, N), dtype=np.float64)
    for cls in classes:
        w = rng.standard_normal()
        for cid in cls:
            p = perms[cid]
            for x in range(N):
                Z[p[x], x] += w
                Z[x, p[x]] += w
    evals, evecs = np.linalg.eigh(Z)
    iso_blocks = []
    i = 0
    while i < N:
        j = i + 1
        while j < N and abs(evals[j] - evals[i]) < 1e-6:
            j += 1
        iso_blocks.append(evecs[:, i:j])
        i = j

    H = np.zeros((N, N), dtype=np.float64)
    for cid in range(G_size):
        w = rng.standard_normal()
        p = perms[cid]
        for x in range(N):
            H[p[x], x] += w
            H[x, p[x]] += w

    irrep_slices = []
    for U_iso in iso_blocks:
        H_iso = U_iso.T @ H @ U_iso
        hevals, hevecs = np.linalg.eigh(H_iso)
        clusters = []
        ii = 0
        dim_iso = U_iso.shape[1]
        while ii < dim_iso:
            jj = ii + 1
            while jj < dim_iso and abs(hevals[jj] - hevals[ii]) < 1e-5:
                jj += 1
            clusters.append(hevecs[:, ii:jj])
            ii = jj
        d_r = len(clusters)
        m_r = clusters[0].shape[1]
        assert all(cl.shape[1] == m_r for cl in clusters)
        irrep_slices.append((d_r, m_r, U_iso @ clusters[0]))

    # Exact verification
    R = rng.standard_normal((N, N))
    R = 0.5 * (R + R.T)
    M_test = np.zeros((N, N))
    for p in perms:
        M_test += R[np.ix_(p, p)]
    M_test /= G_size
    tr_orig = np.trace(M_test @ M_test)
    tr_blocks = sum(d_r * np.sum((U.T @ M_test @ U) ** 2) for d_r, m_r, U in irrep_slices)
    assert abs(tr_orig - tr_blocks) / max(1.0, tr_orig) < 1e-10
    return irrep_slices


def build_cache(n, d):
    V_all = list(itertools.product(range(n), repeat=d))
    N_all = len(V_all)
    V_free = [v for v in V_all if not in_Nstar(v, n)]
    N_free = len(V_free)

    idx_all, perms_all = build_Bd_group_on(V_all, n, d)
    idx_free, perms_free = build_Bd_group_on(V_free, n, d)

    # Wedderburn decompositions:
    # 1) On V_free (strictly nonsingular for T >> 0!)
    irrep_free = block_diagonalize_commutant(N_free, perms_free)
    # 2) On V_all (needed only for Cm - T >> 0!)
    irrep_all = block_diagonalize_commutant(N_all, perms_all)

    # Free a-orbits (always starts with (0,)*d at index 0)
    a_orb_map_all = {}
    a_orbs = []
    for i, v in enumerate(V_all):
        if in_Nstar(v, n):
            a_orb_map_all[i] = -1
            continue
        key = canon_Bn(v, n)
        if key not in a_orbs:
            a_orbs.append(key)
        a_orb_map_all[i] = a_orbs.index(key)

    a_orb_map_free = {i: a_orb_map_all[idx_all[v]] for i, v in enumerate(V_free)}
    n_a_orbs = len(a_orbs)

    # Pair orbits on V_free (under B_d x S_3)
    pair_orb_free = np.full((N_free, N_free), -1, dtype=np.int32)
    pair_orbs_free = []
    pair_orbs_all = []
    for i in range(N_free):
        for j in range(i, N_free):
            z1, z2 = V_free[i], V_free[j]
            if in_Nstar(sub_t(z1, z2, n), n):
                continue
            if pair_orb_free[i, j] != -1:
                continue
            oid = len(pair_orbs_free)
            s3_pairs = [
                (z1, z2), (z2, z1),
                (neg_t(z1, n), sub_t(z2, z1, n)),
                (sub_t(z2, z1, n), neg_t(z1, n)),
                (neg_t(z2, n), sub_t(z1, z2, n)),
                (sub_t(z1, z2, n), neg_t(z2, n)),
            ]
            s3_idx = [(idx_free[u], idx_free[v]) for u, v in s3_pairs]
            members_f = set()
            for u, v in s3_idx:
                for p in perms_free:
                    members_f.add((int(p[u]), int(p[v])))
            for u, v in members_f:
                pair_orb_free[u, v] = oid
            mem_f_sorted = sorted(members_f)
            pair_orbs_free.append(mem_f_sorted)
            pair_orbs_all.append([(idx_all[V_free[u]], idx_all[V_free[v]]) for u, v in mem_f_sorted])

    n_t_orbs = len(pair_orbs_free)

    # Block basis mats for T on V_free
    T_free_mats = []
    for d_r, m_r, U in irrep_free:
        Tb = np.zeros((m_r * m_r, n_t_orbs), dtype=np.float64)
        for k, members in enumerate(pair_orbs_free):
            us = np.array([u for u, v in members], dtype=np.int32)
            vs = np.array([v for u, v in members], dtype=np.int32)
            M_k = U[us].T @ U[vs]
            M_k = 0.5 * (M_k + M_k.T)
            Tb[:, k] = M_k.reshape(-1)
        T_free_mats.append(Tb)

    # Block basis mats for T and Cm on V_all (for optional Cm - T >> 0)
    c_members = [[] for _ in range(n_a_orbs)]
    for u in range(N_all):
        zu = V_all[u]
        for v in range(N_all):
            ao = a_orb_map_all[idx_all[sub_t(zu, V_all[v], n)]]
            if ao >= 0:
                c_members[ao].append((u, v))
    T_all_mats = []
    C_all_mats = []
    for d_r, m_r, U in irrep_all:
        Tb = np.zeros((m_r * m_r, n_t_orbs), dtype=np.float64)
        for k, members in enumerate(pair_orbs_all):
            us = np.array([u for u, v in members], dtype=np.int32)
            vs = np.array([v for u, v in members], dtype=np.int32)
            M_k = U[us].T @ U[vs]
            M_k = 0.5 * (M_k + M_k.T)
            Tb[:, k] = M_k.reshape(-1)
        T_all_mats.append(Tb)

        Cb = np.zeros((m_r * m_r, n_a_orbs), dtype=np.float64)
        for l in range(n_a_orbs):
            if c_members[l]:
                us = np.array([u for u, v in c_members[l]], dtype=np.int32)
                vs = np.array([v for u, v in c_members[l]], dtype=np.int32)
                M_l = U[us].T @ U[vs]
                M_l = 0.5 * (M_l + M_l.T)
                Cb[:, l] = M_l.reshape(-1)
        C_all_mats.append(Cb)

    # Row-sums, sizes, edges, Fourier matrix
    a_orb_rep_f = {}
    a_orb_size = np.zeros(n_a_orbs, dtype=np.int32)
    for i in range(N_free):
        ao = a_orb_map_free[i]
        a_orb_size[ao] += 1
        if ao not in a_orb_rep_f:
            a_orb_rep_f[ao] = i

    rowsum_coeffs = np.zeros((n_a_orbs, n_t_orbs), dtype=np.float64)
    for ao in range(n_a_orbs):
        i = a_orb_rep_f[ao]
        for j in range(N_free):
            oid = pair_orb_free[i, j]
            if oid >= 0:
                rowsum_coeffs[ao, oid] += 1.0

    zero_f = idx_free[(0,) * d]
    diag_t_for_a = {ao: int(pair_orb_free[a_orb_rep_f[ao], zero_f]) for ao in range(n_a_orbs)}
    t_orb_edges = []
    for k, members in enumerate(pair_orbs_free):
        u, v = members[0]
        w = idx_all[sub_t(V_free[u], V_free[v], n)]
        t_orb_edges.append((a_orb_map_free[u], a_orb_map_free[v], a_orb_map_all[w]))

    xi_orbs = sorted(set(canon_Bn(v, n) for v in V_all))
    coords = np.array(V_free, dtype=np.float64)
    F_orb = np.zeros((len(xi_orbs), n_a_orbs), dtype=np.float64)
    for ri, xi in enumerate(xi_orbs):
        xi_arr = np.array(xi, dtype=np.float64)
        for i in range(N_free):
            ao = a_orb_map_free[i]
            F_orb[ri, ao] += math.cos((2.0 * math.pi / n) * float(coords[i] @ xi_arr))

    return {
        "n": n, "d": d, "N_all": N_all, "N_free": N_free,
        "irrep_free": irrep_free, "irrep_all": irrep_all,
        "n_a_orbs": n_a_orbs, "n_t_orbs": n_t_orbs,
        "a_orbs": a_orbs, "a_orb_size": a_orb_size,
        "T_free_mats": T_free_mats, "T_all_mats": T_all_mats, "C_all_mats": C_all_mats,
        "rowsum_coeffs": rowsum_coeffs, "diag_t_for_a": diag_t_for_a,
        "t_orb_edges": t_orb_edges, "F_orb": F_orb, "xi_orbs": xi_orbs,
    }


def solve_S3_linear(oc, use_CmT=True, use_ie1=True):
    """
    Standard Schrijver 3-point SDP S3(d): SINGLE LINEAR SDP (zero bisection!).
    Maximizes m = sum_z a(z) subject to T>>0, T>=0, [Cm-T>>0], T(i,0)=T(i,i)=a(i), a(0)=1,
    [1 - a_i - a_j + T_ij >= 0], a_hat >= 0 — WITHOUT the nonlinear rowsum T*1 = m*a!
    """
    n_a, n_t = oc["n_a_orbs"], oc["n_t_orbs"]
    t_var = cp.Variable(n_t, nonneg=True)
    a_var = cp.Variable(n_a, nonneg=True)
    cons = [a_var[0] == 1.0]
    for ao in range(n_a):
        cons.append(t_var[oc["diag_t_for_a"][ao]] == a_var[ao])
    ao1 = np.array([e[0] for e in oc["t_orb_edges"]])
    ao2 = np.array([e[1] for e in oc["t_orb_edges"]])
    ao3 = np.array([e[2] for e in oc["t_orb_edges"]])
    if use_ie1:
        cons.append(1.0 - a_var[ao1] - a_var[ao2] + t_var >= 0)
        cons.append(1.0 - a_var[ao1] - a_var[ao3] + t_var >= 0)
        cons.append(1.0 - a_var[ao2] - a_var[ao3] + t_var >= 0)
    cons.append(oc["F_orb"] @ a_var >= 0)
    for r, (d_r, m_r, _) in enumerate(oc["irrep_free"]):
        Tr = cp.reshape(oc["T_free_mats"][r] @ t_var, (m_r, m_r), order="C")
        cons.append(Tr[0, 0] >= 0 if m_r == 1 else Tr >> 0)
    if use_CmT:
        for r, (d_r, m_r, _) in enumerate(oc["irrep_all"]):
            Tr = cp.reshape(oc["T_all_mats"][r] @ t_var, (m_r, m_r), order="C")
            Cr = cp.reshape(oc["C_all_mats"][r] @ a_var, (m_r, m_r), order="C")
            cons.append(Cr[0, 0] - Tr[0, 0] >= 0 if m_r == 1 else Cr - Tr >> 0)
    pr = cp.Problem(cp.Maximize(oc["a_orb_size"] @ a_var), cons)
    pr.solve(solver=cp.CLARABEL)
    return pr.status, pr.value, a_var.value


def solve_B3_at_m(oc, m, use_CmT=True, use_ie1=True, use_ie2=True):
    n_a, n_t = oc["n_a_orbs"], oc["n_t_orbs"]
    N = oc["N_all"]
    t_var = cp.Variable(n_t, nonneg=True)
    a_var = cp.Variable(n_a, nonneg=True)
    cons = [a_var[0] == 1.0]
    for ao in range(n_a):
        cons.append(t_var[oc["diag_t_for_a"][ao]] == a_var[ao])
    ao1 = np.array([e[0] for e in oc["t_orb_edges"]])
    ao2 = np.array([e[1] for e in oc["t_orb_edges"]])
    ao3 = np.array([e[2] for e in oc["t_orb_edges"]])
    if use_ie1:
        cons.append(1.0 - a_var[ao1] - a_var[ao2] + t_var >= 0)
        cons.append(1.0 - a_var[ao1] - a_var[ao3] + t_var >= 0)
        cons.append(1.0 - a_var[ao2] - a_var[ao3] + t_var >= 0)
    if use_ie2:
        cons.append(N / m - 3.0 + a_var[ao1] + a_var[ao2] + a_var[ao3] - t_var >= 0)
    cons.append(oc["rowsum_coeffs"] @ t_var == m * a_var)
    cons.append(oc["a_orb_size"] @ a_var == m)
    cons.append(oc["F_orb"] @ a_var >= 0)
    for r, (d_r, m_r, _) in enumerate(oc["irrep_free"]):
        Tr = cp.reshape(oc["T_free_mats"][r] @ t_var, (m_r, m_r), order="C")
        cons.append(Tr[0, 0] >= 0 if m_r == 1 else Tr >> 0)
    if use_CmT:
        for r, (d_r, m_r, _) in enumerate(oc["irrep_all"]):
            Tr = cp.reshape(oc["T_all_mats"][r] @ t_var, (m_r, m_r), order="C")
            Cr = cp.reshape(oc["C_all_mats"][r] @ a_var, (m_r, m_r), order="C")
            cons.append(Cr[0, 0] - Tr[0, 0] >= 0 if m_r == 1 else Cr - Tr >> 0)
    pr = cp.Problem(cp.Minimize(0), cons)
    try:
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        st = pr.status
    except Exception:
        st = "error"
    if st not in ("optimal", "optimal_inaccurate", "infeasible", "infeasible_inaccurate"):
        pr.solve(solver=cp.SCS, eps=1e-5, max_iters=10000)
        st = pr.status
    return st, a_var.value


def run_case(n, d, alpha_known, use_CmT_for_B3=True):
    _, th = c_theta(n)
    t0 = time.time()
    oc = build_cache(n, d)
    log(f"\n=== C_{n}^{d} (N={oc['N_all']}, N_free={oc['N_free']}, n_a={oc['n_a_orbs']}, n_t={oc['n_t_orbs']}, "
        f"alpha={alpha_known}, th^d={th**d:.6f}, cache {time.time()-t0:.2f}s) ===")
    log(f"  V_free blocks: {[(dr, mr) for dr, mr, _ in oc['irrep_free']]}")

    # 1) Linear Schrijver S3(d) WITHOUT Cm-T (pure T>>0) and WITH Cm-T!
    t1 = time.time()
    st_s0, val_s0, _ = solve_S3_linear(oc, use_CmT=False, use_ie1=True)
    log(f"  [S3 linear, T>>0 + a_hat>=0 + IE1]    status={st_s0}, val={val_s0:.6f} (per-coord {val_s0**(1/d):.6f}) in {time.time()-t1:.2f}s")
    t1 = time.time()
    st_s1, val_s1, a_s1 = solve_S3_linear(oc, use_CmT=True, use_ie1=True)
    log(f"  [S3 linear, T>>0 + Cm-T>>0 + IE1]     status={st_s1}, val={val_s1:.6f} (per-coord {val_s1**(1/d):.6f}) in {time.time()-t1:.2f}s")

    # 2) Zero-variance B3(d) via fast bisection in [alpha_known, min(val_s1, th**d)]!
    t1 = time.time()
    lo = float(alpha_known)
    hi = min(float(val_s1) + 1e-4, th ** d)
    st_hi, a_hi = solve_B3_at_m(oc, hi, use_CmT=use_CmT_for_B3)
    if st_hi in ("optimal", "optimal_inaccurate"):
        log(f"  [B3 zero-var, use_CmT={use_CmT_for_B3}] FEASIBLE AT hi={hi:.6f} (per-coord {hi**(1/d):.6f}) in {time.time()-t1:.2f}s")
        best_a = a_hi
        b3_val = hi
    else:
        best_a = None
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            st, av = solve_B3_at_m(oc, mid, use_CmT=use_CmT_for_B3)
            if st in ("optimal", "optimal_inaccurate"):
                lo = mid
                best_a = av
            else:
                hi = mid
        b3_val = lo
        log(f"  [B3 zero-var, use_CmT={use_CmT_for_B3}] B3 in [{lo:.6f}, {hi:.6f}] -> per-coord {lo**(1/d):.6f} "
            f"(vs alpha^(1/d)={alpha_known**(1/d):.6f}, th={th:.6f}) in {time.time()-t1:.2f}s")

    # Check Fourier spectrum of optimal a (how close to D_d?)
    if best_a is not None:
        ahat = oc["F_orb"] @ best_a
        m_max = (n - 1) // 2
        n3_zero_energy = sum(float(ahat[ri]) for ri, xi in enumerate(oc["xi_orbs"])
                             if any(x != 0 for x in xi) and not any(x == m_max for x in xi))
        log(f"  [Spectrum of B3 opt a] sum a_hat(xi!=0, n_max=0) = {n3_zero_energy:.6f} (0 iff a in D_d)")


if __name__ == "__main__":
    # Sanity & exact d=1,2,3 table for C_5 and C_7!
    run_case(5, 1, alpha_known=2)
    run_case(5, 2, alpha_known=5)
    run_case(5, 3, alpha_known=10)
    run_case(7, 1, alpha_known=3)
    run_case(7, 2, alpha_known=10)
    # For C_7^3, first run with T>>0 only (super fast!), then also test FULL with Cm-T!
    run_case(7, 3, alpha_known=33, use_CmT_for_B3=False)
    run_case(7, 3, alpha_known=33, use_CmT_for_B3=True)
    log(f"\n=== ALL DONE in {time.time() - t_start:.2f}s ===")
