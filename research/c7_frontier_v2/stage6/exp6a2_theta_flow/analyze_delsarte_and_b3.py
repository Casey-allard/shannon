#!/usr/bin/env python3
"""
field-fluid: Stage 6 Option A Complete Analysis of:
  1. Linear Kernel Inclusion ker(Cm) <= ker(T) on D_d(C_n) (d=2,3)
  2. Exact B_2-Symmetry-Reduced Constraint Ablation of B3(2) on C_7^2 and C_5^2
     (isolating EXACTLY which constraint drops 11.0069 -> 10.2596!)
  3. Exact B_3-Symmetry Wedderburn Block-Diagonalized B3(3) on C_5^3 and C_7^3!
  4. Exact D_d-restricted B3 test & additive-energy ceiling on D_2(C_7) vs D_2(C_5).

CPU-only (<= 2 threads), zero GPU, zero /tmp.
"""
import itertools
import math
import time
from collections import defaultdict
import numpy as np
from scipy.optimize import linprog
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


def build_M_eqs(n, d):
    N = n ** d
    V = list(itertools.product(range(n), repeat=d))
    coords = np.array(V, dtype=np.float64)
    m_max = (n - 1) // 2
    rows = [np.ones(N)]
    rhs = [1.0]
    seen = set()
    for xi in V:
        if all(x == 0 for x in xi):
            continue
        if any(min(x, n - x) == m_max for x in xi):
            continue
        key = min(xi, neg_t(xi, n))
        if key in seen:
            continue
        seen.add(key)
        phase = (2.0 * math.pi / n) * (coords @ np.array(key, dtype=np.float64))
        rows.append(np.cos(phase))
        rhs.append(0.0)
        rows.append(np.sin(phase))
        rhs.append(0.0)
    return V, np.array(rows), np.array(rhs)


def part1_kernel_inclusion(n, d):
    c, th = c_theta(n)
    N = n ** d
    V, A_eq, b_eq = build_M_eqs(n, d)
    idx = {v: i for i, v in enumerate(V)}
    Nstar_idx = [i for i, v in enumerate(V) if in_Nstar(v, n)]
    orbits = defaultdict(list)
    for v in V:
        if any(x != 0 for x in v) and not in_Nstar(v, n):
            orbits[canon_Bn(v, n)].append(v)

    log(f"\n=== PART 1: LINEAR KERNEL INCLUSION ker(Cm)<=ker(T) ON D_{d}(C_{n}) (N={N}, th^d={th**d:.6f}) ===")
    hit_1 = []
    dead = []
    for orb in sorted(orbits.keys()):
        z1 = orbits[orb][0]
        i0 = idx[(0,) * d]
        i1 = idx[z1]
        zero_set = set(Nstar_idx)
        for v in V:
            if in_Nstar(sub_t(v, z1, n), n):
                zero_set.add(idx[v])
        bounds = []
        for i in range(N):
            if i == i0:
                bounds.append((th ** (-d), th ** (-d)))
            elif i in zero_set:
                bounds.append((0.0, 0.0))
            else:
                bounds.append((0.0, None))
        obj = np.zeros(N)
        obj[i1] = -1.0
        res = linprog(obj, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        if res.success:
            ratio = (-res.fun) * (th ** d)
            nnz = int(np.sum(res.x > 1e-8))
            if ratio >= 1.0 - 1e-6:
                hit_1.append(orb)
        else:
            dead.append(orb)
    log(f"  SURVIVING orbits (hit x(z1)=th^-d): {len(hit_1)}/{len(orbits)} -> {hit_1}")
    log(f"  DEAD orbits (NO x in M_d vanishes on N*(0) U N*(z1)): {len(dead)}/{len(orbits)} -> {dead}")
    return hit_1, dead


def build_Bd_group(n, d):
    V = list(itertools.product(range(n), repeat=d))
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
    return V, idx, perms


def block_diagonalize_commutant(N, perms):
    rng = np.random.default_rng(12345)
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

    # Exact verification on random commutant matrix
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


def build_sym_cache(n, d):
    V, idx, perms = build_Bd_group(n, d)
    N = len(V)
    irrep_slices = block_diagonalize_commutant(N, perms)

    a_orb_map = {}
    a_orbs = []
    for i, v in enumerate(V):
        if in_Nstar(v, n):
            a_orb_map[i] = -1
            continue
        key = canon_Bn(v, n)
        if key not in a_orbs:
            a_orbs.append(key)
        a_orb_map[i] = a_orbs.index(key)

    pair_orb = np.full((N, N), -1, dtype=np.int32)
    pair_orbs_list = []
    zero_idx = idx[(0,) * d]
    for i in range(N):
        if a_orb_map[i] == -1:
            continue
        for j in range(i, N):
            if a_orb_map[j] == -1:
                continue
            z1, z2 = V[i], V[j]
            if in_Nstar(sub_t(z1, z2, n), n):
                continue
            if pair_orb[i, j] != -1:
                continue
            oid = len(pair_orbs_list)
            s3_pairs = [
                (z1, z2), (z2, z1),
                (neg_t(z1, n), sub_t(z2, z1, n)),
                (sub_t(z2, z1, n), neg_t(z1, n)),
                (neg_t(z2, n), sub_t(z1, z2, n)),
                (sub_t(z1, z2, n), neg_t(z2, n)),
            ]
            s3_idx = [(idx[u], idx[v]) for u, v in s3_pairs]
            members = set()
            for u, v in s3_idx:
                for p in perms:
                    members.add((int(p[u]), int(p[v])))
            for u, v in members:
                pair_orb[u, v] = oid
            pair_orbs_list.append(sorted(members))

    n_t_orbs = len(pair_orbs_list)
    n_a_orbs = len(a_orbs)

    # Precompute block basis matrices for T and Cm
    T_block_mats = []
    C_block_mats = []
    c_members = [[] for _ in range(n_a_orbs)]
    for u in range(N):
        zu = V[u]
        for v in range(N):
            ao = a_orb_map[idx[sub_t(zu, V[v], n)]]
            if ao >= 0:
                c_members[ao].append((u, v))

    for d_r, m_r, U in irrep_slices:
        Tb = np.zeros((m_r * m_r, n_t_orbs), dtype=np.float64)
        for k, members in enumerate(pair_orbs_list):
            us = np.array([u for u, v in members], dtype=np.int32)
            vs = np.array([v for u, v in members], dtype=np.int32)
            M_k = U[us].T @ U[vs]
            M_k = 0.5 * (M_k + M_k.T)
            Tb[:, k] = M_k.reshape(-1)
        T_block_mats.append(Tb)

        Cb = np.zeros((m_r * m_r, n_a_orbs), dtype=np.float64)
        for l in range(n_a_orbs):
            if c_members[l]:
                us = np.array([u for u, v in c_members[l]], dtype=np.int32)
                vs = np.array([v for u, v in c_members[l]], dtype=np.int32)
                M_l = U[us].T @ U[vs]
                M_l = 0.5 * (M_l + M_l.T)
                Cb[:, l] = M_l.reshape(-1)
        C_block_mats.append(Cb)

    a_orb_rep = {}
    a_orb_size = np.zeros(n_a_orbs, dtype=np.int32)
    for i in range(N):
        ao = a_orb_map[i]
        if ao >= 0:
            a_orb_size[ao] += 1
            if ao not in a_orb_rep:
                a_orb_rep[ao] = i

    rowsum_coeffs = np.zeros((n_a_orbs, n_t_orbs), dtype=np.float64)
    for ao in range(n_a_orbs):
        i = a_orb_rep[ao]
        for j in range(N):
            oid = pair_orb[i, j]
            if oid >= 0:
                rowsum_coeffs[ao, oid] += 1.0

    diag_t_for_a = {ao: int(pair_orb[a_orb_rep[ao], zero_idx]) for ao in range(n_a_orbs)}
    t_orb_edges = []
    for k, members in enumerate(pair_orbs_list):
        u, v = members[0]
        w = idx[sub_t(V[u], V[v], n)]
        t_orb_edges.append((a_orb_map[u], a_orb_map[v], a_orb_map[w]))

    # Also precompute Fourier matrix for a_hat >= 0 (only needed if Cm-T>>0 is disabled)
    # Using cos(2pi/n * xi . z) on each B_d orbit of xi:
    xi_orbs = sorted(set(canon_Bn(v, n) for v in V))
    coords = np.array(V, dtype=np.float64)
    F_orb = np.zeros((len(xi_orbs), n_a_orbs), dtype=np.float64)
    for ri, xi in enumerate(xi_orbs):
        xi_arr = np.array(xi, dtype=np.float64)
        for i in range(N):
            ao = a_orb_map[i]
            if ao >= 0:
                F_orb[ri, ao] += math.cos((2.0 * math.pi / n) * float(coords[i] @ xi_arr))

    return {
        "n": n, "d": d, "V": V, "N": N, "irrep_slices": irrep_slices,
        "n_a_orbs": n_a_orbs, "n_t_orbs": n_t_orbs,
        "a_orbs": a_orbs, "a_orb_size": a_orb_size,
        "T_block_mats": T_block_mats, "C_block_mats": C_block_mats,
        "rowsum_coeffs": rowsum_coeffs, "diag_t_for_a": diag_t_for_a,
        "t_orb_edges": t_orb_edges, "F_orb": F_orb, "xi_orbs": xi_orbs,
    }


def solve_b3_sym(oc, m, use_T_psd=True, use_CmT_psd=True, use_ie1=True, use_ie2=True, use_ker_only=False):
    N = oc["N"]
    n_a = oc["n_a_orbs"]
    n_t = oc["n_t_orbs"]
    irrep_slices = oc["irrep_slices"]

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

    if use_T_psd or use_CmT_psd:
        for r, (d_r, m_r, _) in enumerate(irrep_slices):
            Tr = cp.reshape(oc["T_block_mats"][r] @ t_var, (m_r, m_r), order="C")
            Cr = cp.reshape(oc["C_block_mats"][r] @ a_var, (m_r, m_r), order="C")
            if m_r == 1:
                if use_T_psd:
                    cons.append(Tr[0, 0] >= 0)
                if use_CmT_psd:
                    cons.append(Cr[0, 0] - Tr[0, 0] >= 0)
            else:
                if use_T_psd:
                    cons.append(Tr >> 0)
                if use_CmT_psd:
                    cons.append(Cr - Tr >> 0)

    pr = cp.Problem(cp.Minimize(0), cons)
    st = "error"
    try:
        pr.solve(solver=cp.CLARABEL)
        st = pr.status
    except Exception:
        st = "error"
    if st not in ("optimal", "infeasible", "infeasible_inaccurate"):
        try:
            pr.solve(solver=cp.SCS, eps=1e-7, max_iters=200000)
            st = pr.status
        except Exception:
            st = "error"
    return st, (a_var.value, t_var.value)


def bisect_sym(oc, label, **kwargs):
    n, d = oc["n"], oc["d"]
    _, th = c_theta(n)
    hi = th ** d
    st, vals = solve_b3_sym(oc, hi, **kwargs)
    if st in ("optimal", "optimal_inaccurate"):
        log(f"  [{label}] FEASIBLE AT m = th^{d} = {hi:.6f} (NO DROP!)")
        return hi, vals[0]
    lo = 1.0
    best_a = None
    for _ in range(20):
        mid = 0.5 * (lo + hi)
        st, vals = solve_b3_sym(oc, mid, **kwargs)
        if st in ("optimal", "optimal_inaccurate"):
            lo = mid
            best_a = vals[0]
        else:
            hi = mid
    log(f"  [{label}] B3 = [{lo:.6f}, {hi:.6f}] -> per-coord {lo**(1/d):.6f} (vs th={th:.6f})")
    return lo, best_a


if __name__ == "__main__":
    # Part 1: Quick recap of Part 1 on C_5^2, C_7^2, C_7^3
    part1_kernel_inclusion(5, 2)
    part1_kernel_inclusion(7, 2)
    part1_kernel_inclusion(7, 3)

    # Part 2: Exact B_2-symmetry-reduced ablation on C_7^2 and C_5^2!
    log("\n=== PART 2: EXACT B_2-SYMMETRY-REDUCED ABLATION OF B3(2) ON C_7^2 & C_5^2 ===")
    t0 = time.time()
    oc72 = build_sym_cache(7, 2)
    log(f"  C_7^2 cache built in {time.time()-t0:.2f}s: n_a={oc72['n_a_orbs']}, n_t={oc72['n_t_orbs']}, blocks={[(dr, mr) for dr, mr, _ in oc72['irrep_slices']]}")
    b_full, a_full = bisect_sym(oc72, "C_7^2 FULL B3(2) [T>>0, Cm-T>>0, IE1, IE2]", use_T_psd=True, use_CmT_psd=True, use_ie1=True, use_ie2=True)
    bisect_sym(oc72, "C_7^2 NO IE2 [drop N/m-3+...>=0]", use_T_psd=True, use_CmT_psd=True, use_ie1=True, use_ie2=False)
    bisect_sym(oc72, "C_7^2 PURE PSD [T>>0, Cm-T>>0, T>=0, NO IE1/IE2]", use_T_psd=True, use_CmT_psd=True, use_ie1=False, use_ie2=False)
    bisect_sym(oc72, "C_7^2 ONLY T>>0 [drop Cm-T>>0, keep a_hat>=0, IE1, IE2]", use_T_psd=True, use_CmT_psd=False, use_ie1=True, use_ie2=True)
    bisect_sym(oc72, "C_7^2 ONLY Cm-T>>0 [drop T>>0, keep IE1, IE2]", use_T_psd=False, use_CmT_psd=True, use_ie1=True, use_ie2=True)
    bisect_sym(oc72, "C_7^2 PURE LP [drop T>>0 and Cm-T>>0, keep a_hat>=0, IE1, IE2]", use_T_psd=False, use_CmT_psd=False, use_ie1=True, use_ie2=True)
    if a_full is not None:
        log(f"  C_7^2 FULL B3(2) optimal a-orbits: {[(oc72['a_orbs'][i], round(float(a_full[i]), 5)) for i in range(oc72['n_a_orbs'])]}")

    oc52 = build_sym_cache(5, 2)
    bisect_sym(oc52, "SANITY C_5^2 FULL B3(2)", use_T_psd=True, use_CmT_psd=True, use_ie1=True, use_ie2=True)

    # Part 3: EXACT B_3-symmetry-reduced B3(3) on C_5^3 and C_7^3!
    log("\n=== PART 3: EXACT B_3-SYMMETRY WEDDERBURN BLOCK-DIAGONALIZED B3(3) ON C_5^3 & C_7^3 ===")
    t0 = time.time()
    oc53 = build_sym_cache(5, 3)
    log(f"  C_5^3 cache built in {time.time()-t0:.2f}s: n_a={oc53['n_a_orbs']}, n_t={oc53['n_t_orbs']}, blocks={[(dr, mr) for dr, mr, _ in oc53['irrep_slices']]}")
    bisect_sym(oc53, "C_5^3 FULL B3(3)", use_T_psd=True, use_CmT_psd=True, use_ie1=True, use_ie2=True)

    t0 = time.time()
    oc73 = build_sym_cache(7, 3)
    log(f"  C_7^3 cache built in {time.time()-t0:.2f}s: n_a={oc73['n_a_orbs']}, n_t={oc73['n_t_orbs']}, blocks={[(dr, mr) for dr, mr, _ in oc73['irrep_slices']]}")
    b73, a73 = bisect_sym(oc73, "C_7^3 FULL B3(3)", use_T_psd=True, use_CmT_psd=True, use_ie1=True, use_ie2=True)
    bisect_sym(oc73, "C_7^3 PURE PSD [NO IE1/IE2]", use_T_psd=True, use_CmT_psd=True, use_ie1=False, use_ie2=False)
    if a73 is not None:
        nz = [(oc73["a_orbs"][i], round(float(a73[i]), 5)) for i in range(oc73["n_a_orbs"]) if a73[i] > 1e-4]
        log(f"  C_7^3 FULL B3(3) optimal a-orbits: {nz}")

    log(f"\n=== ALL DONE in {time.time() - t_start:.2f}s ===")
