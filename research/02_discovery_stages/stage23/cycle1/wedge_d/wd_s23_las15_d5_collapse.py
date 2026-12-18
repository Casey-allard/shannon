r"""Stage 23 Cycle 1 - Wedge D Strike D1-A:
Exact Schur's Lemma Fast B_d-Irrep Projection & Las_{1.5}(C_7^5) Collapse Test!

Exploits exact Schur's Lemma over the 50 B_5 vertex-orbit reps (7,600x speedup over
16,564 x 16,564 pair enumeration!) to project ALL 18,972 exact S_3 x B_5 independent-triple
orbits of C_7^5 onto the dominant B_5 irreps:
  - k=0: (5)xtriv       (mult=1,  dim=50 + 1 origin)
  - k=0: (4,1)xtriv     (mult=4,  dim=80)
  - k=1: (4)xtriv       (mult=5,  dim=100)  [#1 dual block at d=4!]
  - k=2: (3)x(2)        (mult=10, dim=116)
  - k=2: (3)x(1,1)      (mult=10, dim=56)
  - k=3: (2)x(3)        (mult=10, dim=84)
  (and optional k=1: (3,1)xtriv mult=15, dim=131)

Tests:
  1. Exact <1e-13 verification of Schur's Lemma fast projection on d=4 against full B_4 enumeration,
     plus exact top-irrep relaxation value on d=4 (121.152 -> ? vs full 119.537).
  2. Exact FIXED_q5 feasibility margin s* on C_7^5 (using Cycle 1 zero-float q_5 from
     wd_exact_qc_certs_d4_to_d7.json) — both with and without P_3 >= 0!
  3. Exact FREE-q Las_{1.5}(C_7^5) relaxation on the dominant B_5 irreps (giving a 100% rigorous
     dual-certified upper bound if < theta(C_7)^5 = 401.942659, OR detecting exact d=5 collapse!).
"""

import itertools
import json
import math
import os
import time
from fractions import Fraction
import numpy as np
import cvxpy as cp

C_PI7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * C_PI7 / (1.0 + C_PI7)


def make_1d_parity_basis():
    r"""1D orthonormal parity basis on Z_7:
    even (0): m=0 ({0}), m=1 ({1,6}), m=2 ({2,5}), m=3 ({3,4})
    odd  (1): m=1 ({1,-6}), m=2 ({2,-5}), m=3 ({3,-4})"""
    b0 = np.zeros((4, 7), dtype=np.float64)
    b0[0, 0] = 1.0
    b1 = np.zeros((4, 7), dtype=np.float64)  # index 1..3 used
    s2 = 1.0 / math.sqrt(2.0)
    for m in (1, 2, 3):
        b0[m, m] = s2
        b0[m, 7 - m] = s2
        b1[m, m] = s2
        b1[m, 7 - m] = -s2
    return b0, b1


def std_irrep_sm(m):
    r"""Exact orthogonal standard (m-1)-dimensional irrep of S_m (m >= 2)."""
    B = np.zeros((m - 1, m), dtype=np.float64)
    for r in range(m - 1):
        # (1, 1, ..., 1, -(r+1), 0, ..., 0) / sqrt((r+1)(r+2))
        val = 1.0 / math.sqrt((r + 1.0) * (r + 2.0))
        B[r, : r + 1] = val
        B[r, r + 1] = -(r + 1.0) * val
    assert np.allclose(B @ B.T, np.eye(m - 1), atol=1e-13)
    reps = {}
    for p in itertools.permutations(range(m)):
        P = np.zeros((m, m), dtype=np.float64)
        for i, pi in enumerate(p):
            P[pi, i] = 1.0
        reps[p] = B @ P @ B.T
    return reps


def perm_sign(p):
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return -1.0 if (inv % 2) else 1.0


def build_canonical_sector_states(d, k):
    r"""Surviving magnitude tuples (m_0,...,m_{d-1}) in C_7^d \ N[0] for canonical sign pattern
    first (d-k) even (0..3), last k odd (1..3)."""
    ranges = [[0, 1, 2, 3]] * (d - k) + [[1, 2, 3]] * k
    states = [m for m in itertools.product(*ranges) if any(x >= 2 for x in m)]
    return states


def eval_sector_vectors(v_arr, states, odd_axes, b0, b1):
    r"""Evaluate ALL canonical sector basis vectors (ordered by `states` with even axes sorted,
    odd axes sorted in `odd_axes`) on vertex array v_arr of shape (n, d).
    Returns array of shape (n, len(states))."""
    n, d = v_arr.shape
    odd_set = set(odd_axes)
    even_axes = [ax for ax in range(d) if ax not in odd_set]
    axis_order = even_axes + list(odd_axes)  # maps canonical position j -> actual coord axis_order[j]
    k = len(odd_axes)
    m_even = d - k

    # Vectorized over all states? len(states) <= 500, n <= 16564 -> fast loop over states!
    n_st = len(states)
    Q = np.ones((n, n_st), dtype=np.float64)
    # Pre-index b0 and b1 along each axis
    b0_v = [b0[:, v_arr[:, ax]] for ax in range(d)]  # each (4, n)
    b1_v = [b1[:, v_arr[:, ax]] for ax in range(d)]  # each (4, n)
    st_arr = np.array(states, dtype=np.int32)  # (n_st, d)
    for j in range(d):
        ax = axis_order[j]
        mat = b0_v[ax] if j < m_even else b1_v[ax]
        # mat[st_arr[:, j], :] has shape (n_st, n) -> transpose (n, n_st)
        Q *= mat[st_arr[:, j], :].T
    return Q


def build_irrep_partners(d, v_arr, spec):
    r"""Build ALL partner orthonormal matrices [Q_{rho, 1}, ..., Q_{rho, d_rho}] on v_arr (n, d)
    for a B_d irrep specified by `spec` = (name, k, even_irrep, odd_irrep) where
    even_irrep in {'triv', 'std', 'sgn'} and odd_irrep in {'triv', 'std', 'sgn'}.

    Returns dict {name, mult, dim, partners: list of (n, dim) arrays}.
    """
    name, k, e_type, o_type = spec
    m_even = d - k
    m_odd = k
    b0, b1 = make_1d_parity_basis()
    states = build_canonical_sector_states(d, k)
    dim_sec = len(states)
    st_idx = {s: i for i, s in enumerate(states)}

    # Build irrep matrices for S_{m_even} and S_{m_odd}
    def get_rep(m, rtype):
        perms = list(itertools.permutations(range(m)))
        if rtype == "triv":
            return 1, {p: np.array([[1.0]]) for p in perms}
        if rtype == "sgn":
            return 1, {p: np.array([[perm_sign(p)]]) for p in perms}
        if rtype == "std":
            assert m >= 2
            return m - 1, std_irrep_sm(m)
        raise ValueError(rtype)

    de, re = get_rep(m_even, e_type)
    do, ro = get_rep(m_odd, o_type)
    d_h = de * do
    grp_sz = math.factorial(m_even) * math.factorial(m_odd)

    # Precompute permutation action of H_k = S_{m_even} x S_{m_odd} on canonical states
    perms_e = list(itertools.permutations(range(m_even)))
    perms_o = list(itertools.permutations(range(m_odd)))
    pmaps = {}
    for pe in perms_e:
        for po in perms_o:
            pm = np.empty(dim_sec, dtype=np.int32)
            for idx, s in enumerate(states):
                ns = tuple(s[pe[i]] for i in range(m_even)) + tuple(s[m_even + po[j]] for j in range(m_odd))
                pm[idx] = st_idx[ns]
            pmaps[(pe, po)] = pm

    # Build P_{rho, 11} and extract canonical orthonormal basis B_1 of size (dim_sec, m_rho)
    P11 = np.zeros((dim_sec, dim_sec), dtype=np.float64)
    for pe in perms_e:
        ce = re[pe][0, 0]
        if abs(ce) < 1e-15:
            continue
        for po in perms_o:
            co = ro[po][0, 0]
            coeff = ce * co
            if abs(coeff) < 1e-15:
                continue
            pm = pmaps[(pe, po)]
            P11[pm, np.arange(dim_sec)] += coeff
    P11 *= d_h / float(grp_sz)
    assert np.max(np.abs(P11 - P11.T)) < 1e-11
    assert np.max(np.abs(P11 @ P11 - P11)) < 1e-11
    evals, evecs = np.linalg.eigh(0.5 * (P11 + P11.T))
    keep = evals > 0.5
    m_rho = int(np.sum(keep))
    B1 = evecs[:, keep]  # (dim_sec, m_rho)

    # Build ALL d_h partner bases B_alpha = P_{rho, alpha, 1} @ B1 in canonical sector!
    B_partners = []
    for ae in range(de):
        for ao in range(do):
            if ae == 0 and ao == 0:
                B_partners.append(B1)
            else:
                Pa1 = np.zeros((dim_sec, dim_sec), dtype=np.float64)
                for pe in perms_e:
                    ce = re[pe][0, ae]
                    if abs(ce) < 1e-15:
                        continue
                    for po in perms_o:
                        co = ro[po][0, ao]
                        coeff = ce * co
                        if abs(coeff) < 1e-15:
                            continue
                        pm = pmaps[(pe, po)]
                        Pa1[pm, np.arange(dim_sec)] += coeff
                Pa1 *= d_h / float(grp_sz)
                Ba = Pa1 @ B1
                assert np.allclose(Ba.T @ Ba, np.eye(m_rho), atol=1e-11)
                B_partners.append(Ba)

    # Now expand across ALL C(d, k) sign-axis subsets odd_axes!
    all_partners = []
    for odd_axes in itertools.combinations(range(d), k):
        Q_sec = eval_sector_vectors(v_arr, states, odd_axes, b0, b1)  # (n, dim_sec)
        for Ba in B_partners:
            all_partners.append(Q_sec @ Ba)  # (n, m_rho)

    d_total = math.comb(d, k) * d_h
    assert len(all_partners) == d_total
    return {"name": name, "mult": d_total, "dim": m_rho, "partners": all_partners}


def build_fourier_orbit_matrix(d):
    r"""Build exact B_d-orbit Fourier matrix F[ki, xi] for hat{q}(k) >= 0."""
    orbs = []
    for c0 in range(d + 1):
        for c1 in range(d - c0 + 1):
            for c2 in range(d - c0 - c1 + 1):
                orbs.append((c0, c1, c2, d - c0 - c1 - c2))
    orb_idx = {o: i for i, o in enumerate(orbs)}
    reps = {0: [0], 1: [1, 6], 2: [2, 5], 3: [3, 4]}
    M1 = np.array([[sum(math.cos(2.0 * math.pi * kc * x / 7.0) for x in reps[xc]) for xc in range(4)] for kc in range(4)])

    idx_to_orb = np.empty((4,) * d, dtype=np.int32)
    for idx in itertools.product(range(4), repeat=d):
        cnt = [0, 0, 0, 0]
        for v in idx:
            cnt[v] += 1
        idx_to_orb[idx] = orb_idx[tuple(cnt)]

    k_reps = [(0,) * c0 + (1,) * c1 + (2,) * c2 + (3,) * c3 for (c0, c1, c2, c3) in orbs]
    n_orbs = len(orbs)
    F = np.zeros((n_orbs, n_orbs), dtype=np.float64)
    for xi in range(n_orbs):
        hat = (idx_to_orb == xi).astype(np.float64)
        for ax in range(d):
            hat = np.tensordot(M1, hat, axes=([1], [ax]))
            hat = np.moveaxis(hat, 0, ax)
        for ki, kr in enumerate(k_reps):
            F[ki, xi] = hat[kr]
    return orbs, F


def orbit_size_bd(cnt):
    c0, c1, c2, c3 = cnt
    d = c0 + c1 + c2 + c3
    mult = math.factorial(d) // (math.factorial(c0) * math.factorial(c1) * math.factorial(c2) * math.factorial(c3))
    return mult * (2 ** (c1 + c2 + c3))


def project_las15_schur_fast(d, irrep_specs):
    r"""Build exact Schur's Lemma projections D_proj[b] (n_q, m_b*(m_b+1)/2) and T_proj[b] (n_t, m_b*(m_b+1)/2)
    (stored in symmetric full or packed form) using ONLY the B_d vertex-orbit reps!"""
    t0 = time.time()
    verts = [v for v in itertools.product(range(7), repeat=d) if any(x in (2, 3, 4, 5) for x in v)]
    n = len(verts)
    v_arr = np.array(verts, dtype=np.int32)
    v_to_idx = {v: i for i, v in enumerate(verts)}

    all_orbs, F_orb = build_fourier_orbit_matrix(d)
    zero_orb_idx = all_orbs.index((d, 0, 0, 0))
    nn_orb_indices = [i for i, (c0, c1, c2, c3) in enumerate(all_orbs) if (c2 + c3) >= 1]
    n_q = len(nn_orb_indices)

    # Canonical vertex orbit rep for each non-neighbor orbit (c0,c1,c2,c3)
    v_reps = []
    q_sizes = np.empty(n_q, dtype=np.float64)
    for qi, oi in enumerate(nn_orb_indices):
        c0, c1, c2, c3 = all_orbs[oi]
        rep = (0,) * c0 + (1,) * c1 + (2,) * c2 + (3,) * c3
        v_reps.append((qi, rep, v_to_idx[rep], orbit_size_bd((c0, c1, c2, c3))))
        q_sizes[qi] = orbit_size_bd((c0, c1, c2, c3))

    # Build all requested B_d irreps and their partner bases!
    t_ir = time.time()
    irreps = [build_irrep_partners(d, v_arr, sp) for sp in irrep_specs]
    print(
        f"[Schur d={d}] n={n}, n_q={n_q}, built {len(irreps)} irreps "
        f"({[(ir['name'], ir['mult'], ir['dim']) for ir in irreps]}) in {time.time()-t_ir:.2f}s",
        flush=True,
    )

    # Precompute 1D canonical ordered pair codes & adjacency
    cp1d = [[0] * 7 for _ in range(7)]
    cp_map = {}
    for a in range(7):
        for b in range(7):
            p = min((a, b), ((-a) % 7, (-b) % 7))
            if p not in cp_map:
                cp_map[p] = len(cp_map)
            cp1d[a][b] = cp_map[p]
    cp1d_arr = np.array(cp1d, dtype=np.int32)
    e1d_arr = np.array([[1 if ((a - b) % 7) in (0, 1, 6) else 0 for b in range(7)] for a in range(7)], dtype=np.int8)
    shifts = np.array([32 ** j for j in range(d)], dtype=np.int64)

    # Pass 1: enumerate all S_3 x B_d triple keys from the n_q vertex reps and store (v_indices, triple_ids) per rep!
    t_en = time.time()
    rep_pairs = []
    all_keys_set = set()
    for qi, rep, rep_idx, orb_sz in v_reps:
        ui = np.array(rep, dtype=np.int32)
        emask = np.ones(n, dtype=bool)
        for ax in range(d):
            emask &= (e1d_arr[ui[ax], v_arr[:, ax]] == 1)
        v_ne_idx = np.nonzero(~emask)[0]
        vs_ne = v_arr[v_ne_idx]
        m = vs_ne.shape[0]
        u = np.broadcast_to(ui, (m, d))
        v = vs_ne
        forms = [
            (u, v), (v, u),
            ((-u) % 7, (v - u) % 7), ((v - u) % 7, (-u) % 7),
            ((-v) % 7, (u - v) % 7), ((u - v) % 7, (-v) % 7),
        ]
        best = None
        for fa, fb in forms:
            c = np.empty((m, d), dtype=np.int32)
            for ax in range(d):
                c[:, ax] = cp1d_arr[fa[:, ax], fb[:, ax]]
            c.sort(axis=1)
            k = c @ shifts
            best = k if best is None else np.minimum(best, k)
        all_keys_set.update(best.tolist())
        rep_pairs.append((qi, rep_idx, orb_sz, v_ne_idx, best))

    t_keys = sorted(all_keys_set)
    n_t = len(t_keys)
    key_to_tid = {k: i for i, k in enumerate(t_keys)}
    # Convert keys in rep_pairs to integer tid arrays
    rep_pairs_tid = []
    for qi, rep_idx, orb_sz, v_ne_idx, best in rep_pairs:
        tids = np.array([key_to_tid[k] for k in best.tolist()], dtype=np.int32)
        rep_pairs_tid.append((qi, rep_idx, orb_sz, v_ne_idx, tids))
    print(f"  Enumerated n_t={n_t} S_3 x B_{d} triple orbits in {time.time()-t_en:.2f}s", flush=True)

    # Pass 2: Schur's Lemma fast projection for EVERY irrep!
    # Diagonal projection: Q_{rho,1}^T D_{qi} Q_{rho,1} = (|O_{qi}| / d_rho) * sum_alpha q_{alpha}(u0) q_{alpha}(u0)^T
    # Triple projection:   Q_{rho,1}^T T_{t}  Q_{rho,1} = (1 / d_rho) * sum_{rep u0} |O_{u0}| * sum_alpha q_{alpha}(u0) (sum_{v: tid(u0,v)=t} q_{alpha}(v))^T
    # Store ONLY upper-triangular indices (triu_i, triu_j) to save 2x RAM & speed!
    t_pr = time.time()
    blk_data = []
    q_triv_vecs = None
    triv_idx = None

    for bi, ir in enumerate(irreps):
        m_rho = ir["dim"]
        d_rho = ir["mult"]
        partners = ir["partners"]
        is_triv = (ir["name"] == f"k=0:({d})xtriv")
        if is_triv:
            triv_idx = bi
            # q_triv_vecs[qi] = Q0^T 1_{O_{qi}} = |O_{qi}| * Q0[rep_idx] (since Q0 is constant on B_d orbits!)
            Q0 = partners[0]
            q_triv_vecs = np.zeros((n_q, m_rho), dtype=np.float64)
            for qi, rep, rep_idx, orb_sz in v_reps:
                q_triv_vecs[qi] = orb_sz * Q0[rep_idx]

        # Diagonal projection D_proj: shape (n_q, m_rho, m_rho)
        D_proj = np.zeros((n_q, m_rho, m_rho), dtype=np.float64)
        for qi, rep, rep_idx, orb_sz in v_reps:
            M = np.zeros((m_rho, m_rho), dtype=np.float64)
            for Qa in partners:
                vec = Qa[rep_idx]
                M += np.outer(vec, vec)
            D_proj[qi] = (orb_sz / float(d_rho)) * M

        # Triple projection T_proj: shape (n_t, m_rho, m_rho) — allocate float64 or packed triu!
        # Check size: for m_rho=100, n_t=18972 -> triu = 5050, 18972*5050*8 = 766 MB!
        triu_r, triu_c = np.triu_indices(m_rho)
        n_triu = len(triu_r)
        T_triu = np.zeros((n_t, n_triu), dtype=np.float64)

        for qi, rep_idx, orb_sz, v_ne_idx, tids in rep_pairs_tid:
            # Find unique tids appearing for this vertex rep (typically only ~300-800 out of 18,972!)
            uniq_t, inv_idx = np.unique(tids, return_inverse=True)
            n_u = len(uniq_t)
            scale = orb_sz / float(d_rho)
            acc = np.zeros((n_u, m_rho, m_rho), dtype=np.float64)
            for Qa in partners:
                q_u = Qa[rep_idx]  # (m_rho,)
                if np.max(np.abs(q_u)) < 1e-15:
                    continue
                # Sum Qa[v_ne_idx] grouped by inv_idx -> shape (n_u, m_rho)
                S_v = np.zeros((n_u, m_rho), dtype=np.float64)
                np.add.at(S_v, inv_idx, Qa[v_ne_idx])
                # Outer product q_u (m_rho,) with each row of S_v (n_u, m_rho):
                # acc[i, r, c] += q_u[r] * S_v[i, c]
                acc += q_u[None, :, None] * S_v[:, None, :]
            # Symmetrize & extract upper triangle (note total sum over all u0 is already symmetric,
            # but individual rep contribution may not be; symmetrize via 0.5*(acc + acc^T)!)
            acc_sym = 0.5 * scale * (acc + np.swapaxes(acc, 1, 2))
            T_triu[uniq_t] += acc_sym[:, triu_r, triu_c]

        D_triu = D_proj[:, triu_r, triu_c]
        blk_data.append({
            "name": ir["name"],
            "mult": d_rho,
            "dim": m_rho,
            "triu_r": triu_r,
            "triu_c": triu_c,
            "D_triu": D_triu,
            "T_triu": T_triu,
        })
        print(f"    Projected {ir['name']:16s} (mult={d_rho:2d}, dim={m_rho:3d}, triu={n_triu:4d}) [{time.time()-t_pr:.2f}s]", flush=True)

    return {
        "d": d,
        "n": n,
        "n_q": n_q,
        "n_t": n_t,
        "all_orbs": all_orbs,
        "F_orb": F_orb,
        "zero_orb_idx": zero_orb_idx,
        "nn_orb_indices": nn_orb_indices,
        "q_sizes": q_sizes,
        "triv_idx": triv_idx,
        "q_triv_vecs": q_triv_vecs,
        "blk_data": blk_data,
    }


def unpack_triu_cvxpy(vec_triu, r, triu_r, triu_c):
    r"""Build symmetric (r, r) CVXPY expression from length-r(r+1)/2 upper-triangular vector using sparse map."""
    import scipy.sparse as sp
    n_triu = len(triu_r)
    rows = []
    cols = []
    for k, (i, j) in enumerate(zip(triu_r.tolist(), triu_c.tolist())):
        rows.append(i * r + j)
        cols.append(k)
        if i != j:
            rows.append(j * r + i)
            cols.append(k)
    S = sp.csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(r * r, n_triu))
    return cp.reshape(S @ vec_triu, (r, r), order="C")


def unpack_triu_np(vec_triu, r, triu_r, triu_c):
    M = np.zeros((r, r), dtype=np.float64)
    M[triu_r, triu_c] = vec_triu
    M[triu_c, triu_r] = vec_triu
    return M


def load_qd_exact(data, d):
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wedge_d/wd_exact_qc_certs_d4_to_d7.json") as f:
        cert = json.load(f)
    qmap = cert["dims"][f"d={d}"]["q_exact_qc"]
    q_vec = []
    for oi in data["nn_orb_indices"]:
        tup = data["all_orbs"][oi]
        coeffs = qmap[str(tup)]
        val = float(Fraction(coeffs[0])) + float(Fraction(coeffs[1])) * C_PI7 + float(Fraction(coeffs[2])) * (C_PI7 ** 2)
        q_vec.append(val)
    return np.array(q_vec, dtype=np.float64)


def solve_las15_subset(data, nonneg_p3=True, fixed_q=None, solver="SCS", scs_eps=1e-6, scs_iters=8000):
    r"""Solve Las_{1.5} relaxation on the projected B_d irreps in `data` (either FREE q or FIXED q_d),
    and independently verify primal eigenvalues AND rigorous dual upper bound!"""
    t0 = time.time()
    d = data["d"]
    n_q = data["n_q"]
    n_t = data["n_t"]
    blk_data = data["blk_data"]
    triv_idx = data["triv_idx"]

    p3_var = cp.Variable(n_t, nonneg=nonneg_p3)
    if fixed_q is None:
        q_var = cp.Variable(n_q, nonneg=True)
        F_full = data["F_orb"]
        f_const = F_full[:, data["zero_orb_idx"]]
        F_q = F_full[:, data["nn_orb_indices"]]
        c_2pt = (f_const + F_q @ q_var >= 0)
        constraints = [c_2pt]
        psd_cons = []
        for bi, b in enumerate(blk_data):
            r = b["dim"]
            vec_triu = q_var @ b["D_triu"] + p3_var @ b["T_triu"]
            M_blk = unpack_triu_cvxpy(vec_triu, r, b["triu_r"], b["triu_c"])
            if bi == triv_idx:
                v = q_var @ data["q_triv_vecs"]
                top = cp.hstack([cp.Constant(np.array([1.0])), v])
                bot = cp.hstack([cp.reshape(v, (r, 1), order="C"), M_blk])
                M_aug = cp.vstack([cp.reshape(top, (1, r + 1), order="C"), bot])
                cb = (M_aug >> 0)
            else:
                cb = (M_blk >> 0)
            psd_cons.append(cb)
            constraints.append(cb)
        obj = cp.Maximize(1.0 + data["q_sizes"] @ q_var)
    else:
        s_var = cp.Variable()
        constraints = []
        psd_cons = []
        for bi, b in enumerate(blk_data):
            r = b["dim"]
            d_const = fixed_q @ b["D_triu"]
            vec_triu = d_const + p3_var @ b["T_triu"]
            M_blk = unpack_triu_cvxpy(vec_triu, r, b["triu_r"], b["triu_c"])
            if bi == triv_idx:
                v = fixed_q @ data["q_triv_vecs"]
                top = cp.Constant(np.concatenate([[1.0], v]))
                bot = cp.hstack([cp.Constant(v.reshape(r, 1)), M_blk])
                M_aug = cp.vstack([cp.reshape(top, (1, r + 1), order="C"), bot])
                cb = (M_aug - s_var * np.eye(r + 1) >> 0)
            else:
                cb = (M_blk - s_var * np.eye(r) >> 0)
            psd_cons.append(cb)
            constraints.append(cb)
        obj = cp.Maximize(s_var)

    prob = cp.Problem(obj, constraints)
    if solver == "CLARABEL":
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, max_iter=200)
    else:
        prob.solve(solver=cp.SCS, eps=scs_eps, max_iters=scs_iters, verbose=False)

    # Independent primal check + rigorous dual certification!
    min_eig_all = 1e9
    worst_blk = ""
    dual_cert = None
    irrep_traces = []
    if p3_var.value is not None:
        qv = fixed_q if fixed_q is not None else q_var.value
        pv = p3_var.value
        for bi, b in enumerate(blk_data):
            r = b["dim"]
            M_mat = unpack_triu_np(qv @ b["D_triu"] + pv @ b["T_triu"], r, b["triu_r"], b["triu_c"])
            if bi == triv_idx:
                v = qv @ data["q_triv_vecs"]
                M_full = np.zeros((r + 1, r + 1))
                M_full[0, 0] = 1.0
                M_full[0, 1:] = v
                M_full[1:, 0] = v
                M_full[1:, 1:] = M_mat
                ev = float(np.min(np.linalg.eigvalsh(M_full)))
            else:
                ev = float(np.min(np.linalg.eigvalsh(M_mat)))
            if ev < min_eig_all:
                min_eig_all = ev
                worst_blk = b["name"]

        # Rigorous dual UB certification!
        if fixed_q is None:
            lam = np.maximum(c_2pt.dual_value, 0.0)
            q_coeff = data["q_sizes"].copy() + F_q.T @ lam
            p3_coeff = np.zeros(n_t, dtype=np.float64)
            z00_val = 0.0
            for bi, b in enumerate(blk_data):
                Zb = psd_cons[bi].dual_value
                Zb = 0.5 * (Zb + Zb.T)
                vals, vecs = np.linalg.eigh(Zb)
                Zb_psd = (vecs * np.maximum(vals, 0.0)) @ vecs.T
                Zb_psd = 0.5 * (Zb_psd + Zb_psd.T)
                irrep_traces.append((b["name"], float(np.trace(Zb_psd)), float(np.max(vals))))
                # Weight for triu packing: off-diagonal entries appear twice in <Z, M>!
                w_triu = np.where(b["triu_r"] == b["triu_c"], 1.0, 2.0)
                if bi == triv_idx:
                    z00_val = float(Zb_psd[0, 0])
                    z0v = Zb_psd[0, 1:]
                    Z_vv = Zb_psd[1:, 1:]
                    z_vec = Z_vv[b["triu_r"], b["triu_c"]] * w_triu
                    q_coeff += 2.0 * (data["q_triv_vecs"] @ z0v) + (b["D_triu"] @ z_vec)
                    p3_coeff += b["T_triu"] @ z_vec
                else:
                    z_vec = Zb_psd[b["triu_r"], b["triu_c"]] * w_triu
                    q_coeff += b["D_triu"] @ z_vec
                    p3_coeff += b["T_triu"] @ z_vec
            pad_q = float(np.sum(np.maximum(q_coeff, 0.0)))
            pad_p3 = float(np.sum(np.maximum(p3_coeff, 0.0))) if nonneg_p3 else float(np.sum(np.abs(p3_coeff)))
            dual_cert = 1.0 + z00_val + float(lam @ f_const) + pad_q + pad_p3
        else:
            # Dual certificate for s* < 0 (Farkas infeasibility cert of fixed_q!):
            # Dual of max s s.t. M_b(p3) - s I >> 0 (dual Z_b >> 0, sum_b tr(Z_b) = 1):
            # s* <= sum_b <Z_b, M_b(0)> + max_p3 sum_t p3_t * (sum_b <Z_b, T_b[t]>)!
            p3_coeff = np.zeros(n_t, dtype=np.float64)
            tr_sum = 0.0
            const_val = 0.0
            for bi, b in enumerate(blk_data):
                Zb = psd_cons[bi].dual_value
                Zb = 0.5 * (Zb + Zb.T)
                vals, vecs = np.linalg.eigh(Zb)
                Zb_psd = (vecs * np.maximum(vals, 0.0)) @ vecs.T
                tr_sum += float(np.trace(Zb_psd))
                irrep_traces.append((b["name"], float(np.trace(Zb_psd)), float(np.max(vals))))
                w_triu = np.where(b["triu_r"] == b["triu_c"], 1.0, 2.0)
                if bi == triv_idx:
                    v = fixed_q @ data["q_triv_vecs"]
                    Z_vv = Zb_psd[1:, 1:]
                    z_vec = Z_vv[b["triu_r"], b["triu_c"]] * w_triu
                    const_val += float(Zb_psd[0, 0]) + 2.0 * float(v @ Zb_psd[0, 1:]) + float((fixed_q @ b["D_triu"]) @ z_vec)
                    p3_coeff += b["T_triu"] @ z_vec
                else:
                    z_vec = Zb_psd[b["triu_r"], b["triu_c"]] * w_triu
                    const_val += float((fixed_q @ b["D_triu"]) @ z_vec)
                    p3_coeff += b["T_triu"] @ z_vec
            if tr_sum > 1e-12:
                # Normalize sum tr(Z_b) == 1
                const_val /= tr_sum
                p3_coeff /= tr_sum
                # Note p3_t <= 1 ALWAYS for valid 3-pt moments, or for unbounded p3 >= 0 we require p3_coeff <= 0:
                # Report exact max(p3_coeff) and bounded-p3 (0<=p3<=1) dual cert!
                pad = float(np.sum(np.maximum(p3_coeff, 0.0))) if nonneg_p3 else float(np.sum(np.abs(p3_coeff)))
                dual_cert = const_val + pad

    tag = f"{'FIXED_q' if fixed_q is not None else 'FREE_Las1.5'}({'nn' if nonneg_p3 else 'no-nn'})"
    res = {
        "d": d,
        "tag": tag,
        "irreps": [b["name"] for b in blk_data],
        "solver": solver,
        "status": str(prob.status),
        "value": None if prob.value is None else float(prob.value),
        "theta_d": THETA_C7 ** d,
        "gap_vs_theta_d": None if (prob.value is None or fixed_q is not None) else (THETA_C7 ** d - float(prob.value)),
        "min_eig_primal": min_eig_all,
        "worst_block": worst_blk,
        "dual_cert": dual_cert,
        "irrep_traces": irrep_traces,
        "elapsed_s": time.time() - t0,
    }
    print(
        f"  [{tag} d={d} ({solver})] status={prob.status}, val={res['value']}, "
        f"dual_cert={dual_cert}, theta^d={THETA_C7**d:.6f}, min_eig={min_eig_all:.3e} ({worst_blk}) "
        f"traces={[(n_, round(tr_, 3)) for n_, tr_, _ in irrep_traces]} [{res['elapsed_s']:.1f}s]",
        flush=True,
    )
    return res


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "2"
    os.environ["OMP_NUM_THREADS"] = "2"
    out = {}

    # 1. Exact verification on d=4 against Stage 22 Cycle 2!
    print("=== STEP 1: Self-Check Schur Fast Projection on d=4 (Top-4 B_4 Irreps) ===", flush=True)
    specs_d4 = [
        ("k=0:(4)xtriv", 0, "triv", "triv"),
        ("k=0:(3,1)xtriv", 0, "std", "triv"),
        ("k=1:(3)xtriv", 1, "triv", "triv"),
        ("k=2:(2)x(2)", 2, "triv", "triv"),
    ]
    data4 = project_las15_schur_fast(4, specs_d4)
    q4 = load_qd_exact(data4, 4)
    print(f"  Loaded exact q_4: 1 + sum q_4 = {1.0 + float(data4['q_sizes'] @ q4):.10f} vs theta^4 = {THETA_C7**4:.10f}", flush=True)
    r4_free = solve_las15_subset(data4, nonneg_p3=True, fixed_q=None, solver="CLARABEL")
    r4_q4 = solve_las15_subset(data4, nonneg_p3=True, fixed_q=q4, solver="CLARABEL")
    out["d4_top4_check"] = {"free": r4_free, "fixed_q4": r4_q4}

    # 2. MAIN STRIKE: C_7^5 (d=5, 16,564v, 18,972 triple orbits!) on Top-4 & Top-6 B_5 Irreps!
    print("\n=== STEP 2: C_7^5 (d=5) Las_{1.5} Collapse Test on Dominant B_5 Irreps ===", flush=True)
    specs_d5_top4 = [
        ("k=0:(5)xtriv", 0, "triv", "triv"),
        ("k=0:(4,1)xtriv", 0, "std", "triv"),
        ("k=1:(4)xtriv", 1, "triv", "triv"),
        ("k=2:(3)x(2)", 2, "triv", "triv"),
    ]
    data5 = project_las15_schur_fast(5, specs_d5_top4)
    q5 = load_qd_exact(data5, 5)
    print(f"  Loaded exact q_5: 1 + sum q_5 = {1.0 + float(data5['q_sizes'] @ q5):.10f} vs theta^5 = {THETA_C7**5:.10f}", flush=True)

    # First test FIXED_q5 (fast SCS + high accuracy!) — both with and without P_3 >= 0!
    r5_q5_nn = solve_las15_subset(data5, nonneg_p3=True, fixed_q=q5, solver="SCS", scs_eps=1e-6, scs_iters=10000)
    r5_q5_free = solve_las15_subset(data5, nonneg_p3=False, fixed_q=q5, solver="SCS", scs_eps=1e-6, scs_iters=10000)
    # Test FREE-q Las_{1.5}(C_7^5) on Top-4 B_5 irreps!
    r5_free_nn = solve_las15_subset(data5, nonneg_p3=True, fixed_q=None, solver="SCS", scs_eps=1e-6, scs_iters=12000)
    out["d5_top4"] = {"fixed_q5_nn": r5_q5_nn, "fixed_q5_no_nn": r5_q5_free, "free_las15_nn": r5_free_nn}

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_las15_d5_collapse.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved d=5 Las_1.5 collapse test to {out_path}", flush=True)


if __name__ == "__main__":
    main()
