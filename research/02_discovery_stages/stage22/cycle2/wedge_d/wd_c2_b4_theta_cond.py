r"""Exact B_d Wedderburn block-diagonalization for 1-vertex-conditioned Lovasz theta
and Schrijver theta' on (C_7^c)^d \ N[0] (testing Thm D1-3PT-DUAL) and C_7^d \ N[0]
(testing Thm D1-KCOND) for d = 1, 2, 3, 4.
"""

import itertools
import json
import math
import time
import numpy as np
import cvxpy as cp

C_PI7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * C_PI7 / (1.0 + C_PI7)
THETA_C7C = 7.0 / THETA_C7


def perm_sign(p):
    inv = 0
    m = len(p)
    for i in range(m):
        for j in range(i + 1, m):
            if p[i] > p[j]:
                inv += 1
    return -1.0 if (inv % 2) else 1.0


def sm_irreps(m):
    r"""Return list of (name, dim, dict_perm_to_mat) for all real orthogonal irreps of S_m (m <= 4)."""
    perms = list(itertools.permutations(range(m)))
    if m == 0:
        return [("triv", 1, {(): np.array([[1.0]])})]
    if m == 1:
        return [("triv", 1, {(0,): np.array([[1.0]])})]
    if m == 2:
        return [
            ("(2)", 1, {p: np.array([[1.0]]) for p in perms}),
            ("(1,1)", 1, {p: np.array([[perm_sign(p)]]) for p in perms}),
        ]
    if m == 3:
        # Standard 2D basis in R^3 orthogonal to (1,1,1):
        B = np.array([
            [1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0), 0.0],
            [1.0 / math.sqrt(6.0), 1.0 / math.sqrt(6.0), -2.0 / math.sqrt(6.0)],
        ])  # 2 x 3
        std = {}
        for p in perms:
            P = np.zeros((3, 3))
            for i, pi in enumerate(p):
                P[pi, i] = 1.0
            std[p] = B @ P @ B.T
        return [
            ("(3)", 1, {p: np.array([[1.0]]) for p in perms}),
            ("(1,1,1)", 1, {p: np.array([[perm_sign(p)]]) for p in perms}),
            ("(2,1)", 2, std),
        ]
    if m == 4:
        # Standard 3D basis in R^4 orthogonal to (1,1,1,1):
        B3 = np.array([
            [1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0), 0.0, 0.0],
            [1.0 / math.sqrt(6.0), 1.0 / math.sqrt(6.0), -2.0 / math.sqrt(6.0), 0.0],
            [1.0 / math.sqrt(12.0), 1.0 / math.sqrt(12.0), 1.0 / math.sqrt(12.0), -3.0 / math.sqrt(12.0)],
        ])
        std3 = {}
        sgn_std3 = {}
        for p in perms:
            P = np.zeros((4, 4))
            for i, pi in enumerate(p):
                P[pi, i] = 1.0
            M = B3 @ P @ B3.T
            std3[p] = M
            sgn_std3[p] = perm_sign(p) * M

        # 2D irrep (2,2) via quotient S_4 / V_4 -> S_3 acting on the 3 pairings:
        # 0: {{0,1},{2,3}}, 1: {{0,2},{1,3}}, 2: {{0,3},{1,2}}
        pairings = [
            frozenset([frozenset([0, 1]), frozenset([2, 3])]),
            frozenset([frozenset([0, 2]), frozenset([1, 3])]),
            frozenset([frozenset([0, 3]), frozenset([1, 2])]),
        ]
        s3_std = sm_irreps(3)[2][2]
        rep22 = {}
        for p in perms:
            img = []
            for pr in pairings:
                pr2 = frozenset(frozenset(p[x] for x in pair) for pair in pr)
                img.append(pairings.index(pr2))
            rep22[p] = s3_std[tuple(img)]

        return [
            ("(4)", 1, {p: np.array([[1.0]]) for p in perms}),
            ("(1^4)", 1, {p: np.array([[perm_sign(p)]]) for p in perms}),
            ("(2,2)", 2, rep22),
            ("(3,1)", 3, std3),
            ("(2,1,1)", 3, sgn_std3),
        ]
    raise ValueError(f"Unsupported m={m}")


def build_bd_blocks(d, keep_predicate):
    r"""Build exact orthonormal Wedderburn blocks for B_d acting on V = {x in Z_7^d : keep_predicate(x)}.

    Returns:
      verts: list of vertex tuples
      blocks: list of dicts {name, mult, dim, Q} where Q has shape (|V|, dim) with Q^T Q = I_dim
              and sum_b mult * dim == |V|.
    """
    verts = [v for v in itertools.product(range(7), repeat=d) if keep_predicate(v)]
    n = len(verts)

    # 1D parity basis on Z_7:
    # even (0): m=0 ({0}), m=1 ({1,6}), m=2 ({2,5}), m=3 ({3,4})
    # odd  (1): m=1 ({1,-6}), m=2 ({2,-5}), m=3 ({3,-4})
    basis_1d = {0: [], 1: []}
    v0 = np.zeros(7)
    v0[0] = 1.0
    basis_1d[0].append((0, v0))
    for m in (1, 2, 3):
        ve = np.zeros(7)
        ve[m] = 1.0 / math.sqrt(2.0)
        ve[7 - m] = 1.0 / math.sqrt(2.0)
        basis_1d[0].append((m, ve))
        vo = np.zeros(7)
        vo[m] = 1.0 / math.sqrt(2.0)
        vo[7 - m] = -1.0 / math.sqrt(2.0)
        basis_1d[1].append((m, vo))

    # Build sparse evaluator for vertices -> fast tensor assembly
    v_arr = np.array(verts, dtype=np.int64)  # (n, d)

    blocks = []
    for k in range(d + 1):
        # Canonical sign pattern: first (d-k) coords even (0), last k coords odd (1)
        m_even = d - k
        m_odd = k
        sector_mult = math.comb(d, k)
        # Enumerate surviving magnitude tuples (m_0, ..., m_{d-1})
        ranges = [[0, 1, 2, 3]] * m_even + [[1, 2, 3]] * m_odd
        state_mags = []
        cols = []
        for mags in itertools.product(*ranges):
            if not keep_predicate(mags):
                continue
            # Vector on V
            vec = np.ones(n, dtype=np.float64)
            for ax in range(d):
                p = 0 if ax < m_even else 1
                # find 1D vector
                v1 = basis_1d[p][mags[ax] if p == 0 else mags[ax] - 1][1]
                vec *= v1[v_arr[:, ax]]
            state_mags.append(mags)
            cols.append(vec)
        if not cols:
            continue
        Q_sec = np.column_stack(cols)  # (n, dim_sec)
        dim_sec = len(state_mags)
        state_idx = {m: i for i, m in enumerate(state_mags)}

        # Decompose W_sigma under H_k = S_{m_even} x S_{m_odd}
        irr_e = sm_irreps(m_even)
        irr_o = sm_irreps(m_odd)
        group_size = math.factorial(m_even) * math.factorial(m_odd)

        # Precompute permutation action of H_k on state_mags
        perms_e = list(itertools.permutations(range(m_even)))
        perms_o = list(itertools.permutations(range(m_odd)))
        # Map each (pe, po) to permutation array on range(dim_sec)
        perm_maps = {}
        for pe in perms_e:
            for po in perms_o:
                pmap = np.empty(dim_sec, dtype=np.int64)
                for idx, mags in enumerate(state_mags):
                    new_m = tuple(mags[pe[i]] for i in range(m_even)) + tuple(
                        mags[m_even + po[j]] for j in range(m_odd)
                    )
                    pmap[idx] = state_idx[new_m]
                perm_maps[(pe, po)] = pmap

        sec_dim_check = 0
        for ne, de, re in irr_e:
            for no, do, ro in irr_o:
                d_rho = de * do
                # Exact orthogonal projector P_{rho, 11} on R^{dim_sec}
                P = np.zeros((dim_sec, dim_sec), dtype=np.float64)
                for pe in perms_e:
                    c_e = re[pe][0, 0]
                    if c_e == 0.0:
                        continue
                    for po in perms_o:
                        c_o = ro[po][0, 0]
                        coeff = c_e * c_o
                        if coeff == 0.0:
                            continue
                        pmap = perm_maps[(pe, po)]
                        P[pmap, np.arange(dim_sec)] += coeff
                P *= d_rho / float(group_size)
                # Symmetrize tiny floating rounding & check idempotency
                err_sym = np.max(np.abs(P - P.T))
                err_idem = np.max(np.abs(P @ P - P))
                assert err_sym < 1e-11 and err_idem < 1e-11, f"Projector error: sym={err_sym}, idem={err_idem}"
                evals, evecs = np.linalg.eigh(0.5 * (P + P.T))
                keep = evals > 0.5
                r = int(np.sum(keep))
                if r > 0:
                    B = evecs[:, keep]  # (dim_sec, r)
                    Q_blk = Q_sec @ B   # (n, r)
                    blocks.append({
                        "name": f"k={k}:{ne}x{no}",
                        "mult": sector_mult * d_rho,
                        "dim": r,
                        "Q": Q_blk,
                    })
                    sec_dim_check += d_rho * r
        assert sec_dim_check == dim_sec, f"Sector dim mismatch: {sec_dim_check} vs {dim_sec}"

    total_dim = sum(b["mult"] * b["dim"] for b in blocks)
    assert total_dim == n, f"Total dim mismatch: {total_dim} vs {n}"
    return verts, blocks


def canon_coord_pair(a, b):
    p1 = (a, b)
    p2 = ((-a) % 7, (-b) % 7)
    return p1 if p1 <= p2 else p2


def canon_pair_fast(u, v, d):
    s1 = tuple(sorted(canon_coord_pair(u[i], v[i]) for i in range(d)))
    s2 = tuple(sorted(canon_coord_pair(v[i], u[i]) for i in range(d)))
    return s1 if s1 <= s2 else s2


def solve_conditioned_theta(d, graph_type, use_nonneg=False, verify_random=False):
    r"""Solve exact 1-vertex-conditioned Lovasz theta (or Schrijver theta') on:
      graph_type == 'C7c': (C_7^c)^d \ N[0]
      graph_type == 'C7' : C_7^d \ N[0]
    via B_d Wedderburn block-diagonalized dual SDP (with independent primal+dual check).
    """
    t0 = time.time()
    if graph_type == "C7c":
        # Non-neighbors of 0 in (C_7^c)^d: at least one coord in {1, 6}
        keep_pred = lambda v: any((x % 7) in (1, 6) for x in v)
        edge_set_1d = {0, 2, 3, 4, 5}
        target_full = THETA_C7C ** d
    elif graph_type == "C7":
        # Non-neighbors of 0 in C_7^d: at least one coord in {2, 3, 4, 5}
        keep_pred = lambda v: any((x % 7) in (2, 3, 4, 5) for x in v)
        edge_set_1d = {0, 1, 6}
        target_full = THETA_C7 ** d
    else:
        raise ValueError(graph_type)

    verts, blocks = build_bd_blocks(d, keep_pred)
    n = len(verts)
    v_idx = {v: i for i, v in enumerate(verts)}
    max_blk = max(b["dim"] for b in blocks)
    print(f"[{graph_type} d={d} nn={use_nonneg}] n={n}, blocks={len(blocks)}, max_blk={max_blk} (setup {time.time()-t0:.2f}s)", flush=True)

    # Enumerate ALL unordered pairs {u, v} partitioned into B_d orbits!
    # Fast enumeration: find all B_d vertex orbit representatives, and for each rep u, scan all v != u;
    # wait: to project A_o = sum_{(i,j) in orb} (e_i e_j^T + e_j e_i^T) onto Q_blk, we need all pairs (i, j) in orb,
    # OR even faster: notice every pair (u, v) in V x V is uniquely classified by canon_pair_fast(u, v, d)!
    # For n <= 2320, n*(n-1)/2 <= 2.69M pairs; let's do it fast with integer codes!
    # Wait: even 100x faster! Project via vertex-orbit reps using B_d-invariance?
    # Let's check: for a B_d-invariant matrix A_o, Q_blk^T A_o Q_blk ONLY needs Q_blk^T (A_o) Q_blk!
    # If u ranges over a vertex orbit O_u (size |O_u|) with canonical rep u0:
    # Actually, let's check how fast iterating pairs is in NumPy or Python for d=4 (2.7M pairs might take ~5s in Python).
    # EVEN FASTER: Group ALL ordered pairs (u, v) by canon_pair_fast ONLY for rep u0, then apply B_d? No, wait:
    # Since Q_blk is an eigen-subspace of B_d? NO, Q_blk is NOT B_d-invariant (only the sum over copies is).
    #Wait: Q_blk^T A_o Q_blk for ANY B_d-invariant A_o satisfies:
    # tr(P_blk A_o) ... no, we need the FULL matrix Q_blk^T A_o Q_blk!
    # Wait: how fast is exact pair orbit classification in Python for n=1776 or 2320? Let's make it super fast using precomputed 1D lookup tables!

    # Precompute 1D canonical pair code in 0..27:
    # For (a, b) in Z_7^2, canon_coord_pair(a, b) takes 25 values (7 for a=0 -> 4, plus 3*7=21 -> 25 values).
    cp1d = [[0] * 7 for _ in range(7)]
    cp_map = {}
    for a in range(7):
        for b in range(7):
            p = canon_coord_pair(a, b)
            if p not in cp_map:
                cp_map[p] = len(cp_map)
            cp1d[a][b] = cp_map[p]
    # Also is_edge_1d[a][b]:
    e1d = [[1 if ((a - b) % 7) in edge_set_1d else 0 for b in range(7)] for a in range(7)]

    # Vectorized orbit key computation in NumPy!
    v_arr = np.array(verts, dtype=np.int32)  # (n, d)
    cp1d_arr = np.array(cp1d, dtype=np.int32)
    e1d_arr = np.array(e1d, dtype=np.int8)

    # Compute pair keys row-by-row in vectorized numpy (n <= 2320 -> < 0.3s total!)
    edge_orbs = {}
    ne_orbs = {}
    t_orb = time.time()
    # Pack sorted d integers in [0..24] into a single int64 base-32!
    shifts = np.array([32 ** j for j in range(d)], dtype=np.int64)
    for i in range(n - 1):
        ui = v_arr[i]  # (d,)
        vs = v_arr[i + 1 :]  # (m, d)
        # Edge mask: all d coords in edge_set_1d
        emask = np.ones(vs.shape[0], dtype=bool)
        for ax in range(d):
            emask &= (e1d_arr[ui[ax], vs[:, ax]] == 1)

        if not use_nonneg:
            # Only need edges!
            js_rel = np.nonzero(emask)[0]
            if js_rel.size == 0:
                continue
            vs_e = vs[js_rel]
            c1 = np.empty((js_rel.size, d), dtype=np.int32)
            c2 = np.empty((js_rel.size, d), dtype=np.int32)
            for ax in range(d):
                c1[:, ax] = cp1d_arr[ui[ax], vs_e[:, ax]]
                c2[:, ax] = cp1d_arr[vs_e[:, ax], ui[ax]]
            c1.sort(axis=1)
            c2.sort(axis=1)
            k1 = c1 @ shifts
            k2 = c2 @ shifts
            keys = np.minimum(k1, k2)
            js_abs = js_rel + (i + 1)
            for j_abs, key in zip(js_abs.tolist(), keys.tolist()):
                if key in edge_orbs:
                    edge_orbs[key].append((i, j_abs))
                else:
                    edge_orbs[key] = [(i, j_abs)]
        else:
            # Need both edges and non-edges
            c1 = np.empty((vs.shape[0], d), dtype=np.int32)
            c2 = np.empty((vs.shape[0], d), dtype=np.int32)
            for ax in range(d):
                c1[:, ax] = cp1d_arr[ui[ax], vs[:, ax]]
                c2[:, ax] = cp1d_arr[vs[:, ax], ui[ax]]
            c1.sort(axis=1)
            c2.sort(axis=1)
            keys = np.minimum(c1 @ shifts, c2 @ shifts)
            for rel, (is_e, key) in enumerate(zip(emask.tolist(), keys.tolist())):
                j_abs = i + 1 + rel
                target_dict = edge_orbs if is_e else ne_orbs
                if key in target_dict:
                    target_dict[key].append((i, j_abs))
                else:
                    target_dict[key] = [(i, j_abs)]

    edge_keys = sorted(edge_orbs.keys())
    ne_keys = sorted(ne_orbs.keys()) if use_nonneg else []
    n_e = len(edge_keys)
    n_ne = len(ne_keys)
    print(f"  Orbits classified: edge={n_e}, nonedge={n_ne} in {time.time()-t_orb:.2f}s", flush=True)

    # Optional exact random B_d-invariant matrix eigenvalue self-check!
    if verify_random and n <= 500:
        rng = np.random.default_rng(42)
        R = np.eye(n) * rng.normal()
        for key in edge_keys:
            val = rng.normal()
            for i, j in edge_orbs[key]:
                R[i, j] = R[j, i] = val
        ev_full = np.sort(np.linalg.eigvalsh(R))
        ev_blks = []
        for b in blocks:
            Q = b["Q"]
            ev = np.linalg.eigvalsh(Q.T @ R @ Q)
            ev_blks.extend(np.repeat(ev, b["mult"]).tolist())
        ev_blks = np.sort(np.array(ev_blks))
        err = float(np.max(np.abs(ev_full - ev_blks)))
        print(f"  [Self-check] Random B_{d}-inv eig error = {err:.2e}", flush=True)
        assert err < 1e-11

    # Project J and all orbit adjacency matrices onto each block Q!
    # Solve PRIMAL or DUAL?
    # Let's solve DUAL: min t s.t. t I_r - (J_blk + sum c_e E_blk + sum c_ne NE_blk) >> 0 (c_ne >= 0).
    # Wait: how big is the projection?
    # Even better: only keep upper-triangular entries or full vectorized matmul in CVXPY!
    # Check memory: sum_b r_b^2 * (n_e + n_ne) * 8 bytes.
    # For C7c d=4 (nn=False): sum r_b^2 ~ 18,000, n_e = 1,611 -> 18,000 * 1,611 * 8 ~ 230 MB! Totally fine!
    # For C7 d=4 (nn=True): let's check n_e + n_ne; if large, build sparse CSC or primal!
    sum_r2 = sum(b["dim"] ** 2 for b in blocks)
    print(f"  sum(dim_blk^2) = {sum_r2}, total scalar vars = {n_e + n_ne}", flush=True)

    t_proj = time.time()
    ones = np.ones((n, 1))
    # Pre-convert pair lists to numpy index arrays
    edge_ij = [(np.array([p[0] for p in edge_orbs[k]], dtype=np.int32),
                np.array([p[1] for p in edge_orbs[k]], dtype=np.int32)) for k in edge_keys]
    ne_ij = [(np.array([p[0] for p in ne_orbs[k]], dtype=np.int32),
              np.array([p[1] for p in ne_orbs[k]], dtype=np.int32)) for k in ne_keys]

    t_var = cp.Variable()
    c_e = cp.Variable(n_e) if n_e > 0 else None
    c_ne = cp.Variable(n_ne, nonneg=True) if (use_nonneg and n_ne > 0) else None
    constraints = []
    J_blks = []
    E_blks = []
    NE_blks = []
    for b in blocks:
        Q = b["Q"]
        r = b["dim"]
        v = Q.T @ ones
        J_b = v @ v.T
        J_blks.append(J_b)

        expr_flat = J_b.reshape(-1)
        if n_e > 0:
            Eb = np.empty((n_e, r * r), dtype=np.float64)
            for oi, (ii, jj) in enumerate(edge_ij):
                M = Q[ii].T @ Q[jj]
                M += M.T
                Eb[oi] = M.reshape(-1)
            E_blks.append(Eb)
            expr_flat = expr_flat + c_e @ Eb
        else:
            E_blks.append(None)

        if use_nonneg and n_ne > 0:
            NEb = np.empty((n_ne, r * r), dtype=np.float64)
            for oi, (ii, jj) in enumerate(ne_ij):
                M = Q[ii].T @ Q[jj]
                M += M.T
                NEb[oi] = M.reshape(-1)
            NE_blks.append(NEb)
            expr_flat = expr_flat + c_ne @ NEb
        else:
            NE_blks.append(None)

        Zb = cp.reshape(expr_flat, (r, r), order="C")
        constraints.append(t_var * np.eye(r) - Zb >> 0)

    print(f"  Projected all blocks in {time.time()-t_proj:.2f}s; solving CLARABEL...", flush=True)
    t_sol = time.time()
    prob = cp.Problem(cp.Minimize(t_var), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, max_iter=200)
    print(f"  CLARABEL finished in {time.time()-t_sol:.2f}s: status={prob.status}, val={prob.value:.10f}", flush=True)

    # INDEPENDENT RIGOROUS UPPER BOUND CERTIFICATION from dual variables!
    # Even if status is optimal_inaccurate, ANY feasible (c_e, c_ne >= 0) yields a 100% rigorous UB = max_b lambda_max(Z_b)!
    ce_val = c_e.value if n_e > 0 else np.zeros(0)
    cne_val = np.maximum(c_ne.value, 0.0) if (use_nonneg and n_ne > 0) else np.zeros(0)
    max_eig = -1e9
    for bi, b in enumerate(blocks):
        r = b["dim"]
        Z_flat = J_blks[bi].reshape(-1).copy()
        if n_e > 0:
            Z_flat += ce_val @ E_blks[bi]
        if use_nonneg and n_ne > 0:
            Z_flat += cne_val @ NE_blks[bi]
        Z_mat = Z_flat.reshape(r, r)
        Z_mat = 0.5 * (Z_mat + Z_mat.T)
        ev = float(np.max(np.linalg.eigvalsh(Z_mat)))
        if ev > max_eig:
            max_eig = ev

    # INDEPENDENT RIGOROUS LOWER BOUND from dual PSD multipliers (primal X_b)!
    # Notice: constraints[bi].dual_value is X_b >= 0 (PSD) with sum_b tr(X_b) == 1!
    # Wait: in our SDP, each block appears once (not weighted by mult), so tr(sum X_b) = 1,
    # and the actual full-matrix primal is X_full = sum_b (1/mult) sum_{copies} Q_copy X_b Q_copy^T!
    # Let's check exact primal feasibility & objective directly from the dual multipliers!
    primal_obj = 0.0
    primal_tr = 0.0
    primal_min_eig = 1e9
    for bi, b in enumerate(blocks):
        Xb = constraints[bi].dual_value
        if Xb is not None:
            Xb = 0.5 * (Xb + Xb.T)
            primal_min_eig = min(primal_min_eig, float(np.min(np.linalg.eigvalsh(Xb))))
            primal_tr += float(np.trace(Xb))
            primal_obj += float(np.sum(J_blks[bi] * Xb))

    kcond_lb = 1.0 + (n / float(7 ** d)) * target_full
    res = {
        "graph_type": graph_type,
        "d": d,
        "use_nonneg": use_nonneg,
        "n_verts": n,
        "n_blocks": len(blocks),
        "max_block_dim": max_blk,
        "n_edge_orbits": n_e,
        "n_nonedge_orbits": n_ne,
        "solver_status": prob.status,
        "val_1_plus_sdp": 1.0 + float(prob.value),
        "certified_ub_1_plus_lmax": 1.0 + max_eig,
        "primal_lb_1_plus_obj": 1.0 + primal_obj,
        "primal_tr": primal_tr,
        "primal_min_eig": primal_min_eig,
        "target_theta_full": target_full,
        "gap_vs_full": target_full - (1.0 + max_eig),
        "thm_D1_KCOND_lb": kcond_lb,
        "elapsed_s": time.time() - t0,
    }
    print(
        f"  => 1 + {'theta_prime' if use_nonneg else 'theta'} = {1.0+max_eig:.10f} (primal={1.0+primal_obj:.10f}) "
        f"vs full={target_full:.10f} | gap={target_full-(1.0+max_eig):.10f} | D1-KCOND lb={kcond_lb:.10f}",
        flush=True,
    )
    return res


def main():
    results = []
    # 1. Test Thm D1-3PT-DUAL on (C_7^c)^d \ N[0] for d = 1, 2, 3, 4!
    print("=== PART 1: (C_7^c)^d \\ N[0] (Testing Thm D1-3PT-DUAL for Las_{1.5}/Las_2!) ===", flush=True)
    for d in [1, 2, 3, 4]:
        results.append(solve_conditioned_theta(d, "C7c", use_nonneg=False, verify_random=(d <= 3)))

    # 2. Test 1-vertex conditioned Lovasz theta & Schrijver theta' on C_7^d \ N[0] for d = 1, 2, 3, 4!
    print("\n=== PART 2: C_7^d \\ N[0] (Testing 1-vtx conditioned theta & theta' vs Thm D1-KCOND!) ===", flush=True)
    for d in [1, 2, 3, 4]:
        results.append(solve_conditioned_theta(d, "C7", use_nonneg=False, verify_random=(d <= 3)))
    for d in [1, 2, 3]:
        results.append(solve_conditioned_theta(d, "C7", use_nonneg=True, verify_random=False))

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/wedge_d/wd_c2_b4_theta_cond.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
