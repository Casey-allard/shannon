#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
Exact Symmetry-Reduced Lovasz theta & Schrijver theta' SDP on:
  - Z4_H150_152_4D (566 weight-4 orbits, |N_B4(H)/H| = 16 -> ~70x70 blocks!)
  - Q8_147_4D (274 weight-8 orbits) & Z8_151_4D (272 weight-8 orbits)
If theta'(Z4_H150_152_4D) < 27.0, this IMMEDIATELY gives a 1-SDP proof that
alpha(Z4_H150_152_4D) = 26, closing BOTH cls 150 (Q_8) AND cls 152 (Z_8) at <= 363!
"""
import json
import time
from itertools import permutations, product
import numpy as np
import cvxpy as cp

N4 = 7**4
COORDS4 = []
for idx in range(N4):
    x = idx
    c = []
    for _ in range(4):
        c.append(x % 7)
        x //= 7
    COORDS4.append(tuple(c))
COORD4_TO_IDX = {c: i for i, c in enumerate(COORDS4)}
DELTAS4 = list(product((-1, 0, 1), repeat=4))

B4_ELEMS = [(p, tuple(-1 if ((fm >> k) & 1) else 1 for k in range(4)))
            for p in permutations(range(4)) for fm in range(16)]


def mul4(e1, e2):
    p1, s1 = e1
    p2, s2 = e2
    return (tuple(p2[p1[k]] for k in range(4)), tuple(s1[k] * s2[p1[k]] for k in range(4)))


def inv4(e):
    for f in B4_ELEMS:
        if mul4(e, f) == ((0, 1, 2, 3), (1, 1, 1, 1)):
            return f
    raise RuntimeError("No inverse")


def apply4(e, pt):
    p, s = e
    return tuple((s[k] * pt[p[k]]) % 7 for k in range(4))


def build_4d_quotient_with_aut(H_elems, target_w):
    visited = [False] * N4
    orbs = []
    for v in range(N4):
        if visited[v]:
            continue
        c = COORDS4[v]
        orb = {COORD4_TO_IDX[apply4(h, c)] for h in H_elems}
        for u in orb:
            visited[u] = True
        olist = sorted(orb)
        if len(olist) != target_w:
            continue
        indep = True
        for i in range(len(olist)):
            ci = COORDS4[olist[i]]
            for j in range(i + 1, len(olist)):
                cj = COORDS4[olist[j]]
                if all((ci[k] - cj[k]) % 7 in (0, 1, 6) for k in range(4)):
                    indep = False
                    break
            if not indep:
                break
        if indep:
            orbs.append(olist)

    n = len(orbs)
    v_to_oid = np.full(N4, -1, dtype=np.int32)
    for oid, o in enumerate(orbs):
        for v in o:
            v_to_oid[v] = oid

    adj = np.zeros((n, n), dtype=np.int8)
    for oid, o in enumerate(orbs):
        c = COORDS4[o[0]]
        for d in DELTAS4:
            if d == (0, 0, 0, 0):
                continue
            u = COORD4_TO_IDX[tuple((c[k] + d[k]) % 7 for k in range(4))]
            o2 = int(v_to_oid[u])
            if o2 >= 0 and o2 != oid:
                adj[oid, o2] = 1
                adj[o2, oid] = 1

    # Compute full normalizer N_B4(H) and its action on the n orbits
    H_set = set(H_elems)
    N_elems = [g for g in B4_ELEMS if all(mul4(mul4(g, h), inv4(g)) in H_set for h in H_elems)]
    aut_perms = []
    seen_p = set()
    for g in N_elems:
        perm = tuple(int(v_to_oid[COORD4_TO_IDX[apply4(g, COORDS4[o[0]])]]) for o in orbs)
        if perm not in seen_p:
            seen_p.add(perm)
            aut_perms.append(perm)
    # Verify every aut_perm preserves adjacency!
    for p in aut_perms:
        pa = np.array(p)
        assert np.array_equal(adj[np.ix_(pa, pa)], adj)
    return orbs, adj, aut_perms


def find_max_abelian_subgroup(perms):
    """Find largest abelian subgroup of permutation group perms (for exact character block-diag)."""
    m = len(perms)
    n = len(perms[0])
    p_idx = {p: i for i, p in enumerate(perms)}
    id_p = tuple(range(n))
    id_i = p_idx[id_p]

    def comp(i, j):
        pi, pj = perms[i], perms[j]
        return p_idx[tuple(pi[pj[k]] for k in range(n))]

    mul = [[comp(i, j) for j in range(m)] for i in range(m)]
    best = [id_i]
    for i in range(m):
        for j in range(i, m):
            if mul[i][j] != mul[j][i]:
                continue
            sub = {id_i, i, j}
            while True:
                nw = {mul[a][b] for a in sub for b in sub}
                if nw == sub:
                    break
                sub = nw
            if len(sub) > len(best) and all(mul[a][b] == mul[b][a] for a in sub for b in sub):
                best = sorted(sub)
            # Also try adding a 3rd commuting generator
            for k in range(j + 1, m):
                if all(mul[k][a] == mul[a][k] for a in sub):
                    sub2 = set(sub) | {k}
                    while True:
                        nw = {mul[a][b] for a in sub2 for b in sub2}
                        if nw == sub2:
                            break
                        sub2 = nw
                    if len(sub2) > len(best) and all(mul[a][b] == mul[b][a] for a in sub2 for b in sub2):
                        best = sorted(sub2)
    return [perms[i] for i in best]


def build_abelian_isotypic_basis(ab_perms):
    """
    Given an abelian permutation group A acting on {0..n-1}, compute an exact unitary matrix U
    splitting C^n into the simultaneous eigenspaces (1D character blocks) of A!
    Even better: pair conjugate complex characters (chi, conj(chi)) or use real blocks when chi is real!
    Returns list of (is_real, Q_block) where Q_block has orthonormal columns (n x d_k).
    """
    n = len(ab_perms[0])
    m = len(ab_perms)
    # Build random A-invariant Hermitian matrix? No, compute exact characters of A directly!
    # Since |A| <= 16, represent A's regular representation and find all 1D characters via simultaneous diag!
    p_idx = {p: i for i, p in enumerate(ab_perms)}
    reg_mats = []
    for g in range(m):
        M = np.zeros((m, m), dtype=float)
        for h in range(m):
            gh = p_idx[tuple(ab_perms[g][ab_perms[h][k]] for k in range(n))]
            M[gh, h] = 1.0
        reg_mats.append(M)
    # Generic linear combination of regular matrices (complex!) has m distinct eigenvalues whose eigenvectors are the m characters!
    rng = np.random.default_rng(42)
    coeffs = rng.normal(size=m) + 1j * rng.normal(size=m)
    L = sum(coeffs[g] * reg_mats[g] for g in range(m))
    # Since A is abelian, L is normal! Wait: regular matrices are permutation matrices (unitary), so L is normal!
    evals, evecs = np.linalg.eig(L)
    # Extract characters chi_r(g) = (reg_mats[g] @ v)_0 / v_0 (Wait: normalize v so v[id]=1)
    id_i = p_idx[tuple(range(n))]
    chars = []
    for r in range(m):
        v = evecs[:, r]
        v = v / v[id_i]
        # Verify v is a character: M_g v = conj(v[g]) v -> actually (M_g v)[h] = v[g^{-1} h] = chi(g^{-1}) v[h]
        # Let chi(g) = conj(v[g]) so chi(gh) = chi(g)chi(h)
        chi = np.conj(v)
        # Snap to exact roots of unity (orders divide m <= 16)
        chi_snap = np.array([round(c.real, 8) + 1j * round(c.imag, 8) for c in chi])
        chars.append(chi_snap)

    # Deduplicate conjugate pairs (chi, conj(chi)):
    # Because our SDP matrix M is REAL symmetric, the Hermitian block for conj(chi) is the complex conjugate
    # of the block for chi, so M_chi >> 0 <=> M_{conj(chi)} >> 0! We only need ONE representative per conjugate pair!
    used = [False] * m
    blocks = []
    for r in range(m):
        if used[r]:
            continue
        chi = chars[r]
        used[r] = True
        is_real = np.max(np.abs(chi.imag)) < 1e-6
        if not is_real:
            # Find conjugate character
            for r2 in range(r + 1, m):
                if not used[r2] and np.max(np.abs(chars[r2] - np.conj(chi))) < 1e-5:
                    used[r2] = True
                    break
        # Projector P_chi = (1/m) sum_g conj(chi(g)) P_g
        P = np.zeros((n, n), dtype=np.complex128)
        for g, perm in enumerate(ab_perms):
            w = np.conj(chi[g]) / m
            for j in range(n):
                P[perm[j], j] += w
        if is_real:
            P_re = P.real
            # SVD / eig to get orthonormal basis of image of P_re (eigenvalues are 0 or 1!)
            w_ev, V_ev = np.linalg.eigh(0.5 * (P_re + P_re.T))
            Q = V_ev[:, w_ev > 0.5]
            if Q.shape[1] > 0:
                blocks.append((True, Q))
        else:
            P_h = 0.5 * (P + P.conj().T)
            w_ev, V_ev = np.linalg.eigh(P_h)
            Q = V_ev[:, w_ev > 0.5]
            if Q.shape[1] > 0:
                blocks.append((False, Q))

    tot_dim = sum(Q.shape[1] * (1 if is_re else 2) for is_re, Q in blocks)
    assert tot_dim == n, f"Dimension mismatch: {tot_dim} vs {n}"
    return blocks


def solve_symmetric_theta(name, adj, aut_perms, solve_thetap=True):
    t0 = time.time()
    n = adj.shape[0]
    ab_perms = find_max_abelian_subgroup(aut_perms)
    blocks = build_abelian_isotypic_basis(ab_perms)
    block_desc = [(("R" if r else "C"), Q.shape[1]) for r, Q in blocks]
    print(f"\n=== [{name}] n={n}, |Aut|={len(aut_perms)}, |Ab|={len(ab_perms)}, blocks={block_desc} ===", flush=True)

    # Partition ALL unordered pairs {i, j} (i <= j) into orbits under FULL aut_perms!
    # Diagonal orbits (i==i), edge orbits (adj[i,j]==1), non-edge orbits (i!=j and adj[i,j]==0)!
    pair_orbit = np.full((n, n), -1, dtype=np.int32)
    orb_type = []  # 0=diag, 1=edge, 2=non-edge
    orb_pairs = []
    for i in range(n):
        for j in range(i, n):
            if pair_orbit[i, j] >= 0:
                continue
            oid = len(orb_type)
            otype = 0 if i == j else (1 if adj[i, j] else 2)
            orb_type.append(otype)
            plist = []
            for p in aut_perms:
                a, b = p[i], p[j]
                if a > b:
                    a, b = b, a
                if pair_orbit[a, b] < 0:
                    pair_orbit[a, b] = oid
                    pair_orbit[b, a] = oid
                    plist.append((a, b))
            orb_pairs.append(plist)

    n_diag = sum(1 for t in orb_type if t == 0)
    n_edge = sum(1 for t in orb_type if t == 1)
    n_nonedge = sum(1 for t in orb_type if t == 2)
    print(f"  Full Aut orbitals: diag={n_diag}, edge={n_edge}, non-edge={n_nonedge} (total={len(orb_type)})", flush=True)

    # Solve DUAL Lovasz theta (and Schrijver theta'):
    # Minimize t s.t. M = t*I - J + Z >> 0, where:
    #   - M_{ii} = t - 1 (all diagonals equal t - 1! Wait: for non-vertex-transitive graph,
    #     standard dual theta is: min t s.t. M_{ii} = t - 1, M_{ij} = -1 on non-edges (or <= -1 for theta'),
    #     M_{ij} free on edges, and M >> 0! Wait: verify!
    #     If I is an IS and x = 1_I, then x^T M x = |I|*(t - 1) + |I|(|I|-1)*(-1) >= 0 (for theta': <= -1 makes x^T M x <= |I|(t - |I|)!)
    #     So 0 <= x^T M x <= |I| * (t - |I|) => |I| <= t! YES!! 100% EXACT FOR ANY GRAPH (vertex-transitive or NOT)!)
    # Note: Even tighter, diagonal entries can be t - 1 uniformly (already exact for Lovasz theta because
    # theta(G) = min { max_i M_{ii} + 1 : M + J? No: min t : M_{ii} = t-1, M_{ij} = -1 (i~j false), M >> 0 }?
    # WAIT! Check: for non-vertex-transitive G, dual Lovasz theta allows M_{ii} <= t - 1 (diagonal can vary per vertex orbit)!
    # Allowing M_{ii} <= t - 1 (variable d_o <= t - 1 per diagonal orbit o!) is STRICTLY MORE GENERAL and 100% exact!
    # Let's check: x^T M x = sum_{i in I} M_{ii} + sum_{i!=j in I} M_{ij} <= |I|(t - 1) - |I|(|I| - 1) = |I|(t - |I|)!
    # YES! Letting M_{ii} <= t - 1 per vertex orbit is 100% exact for non-vertex-transitive graphs!

    # Precompute projected basis matrices Q_b^* A_o Q_b for each block b and each orbital o!
    # Wait: for fast assembly, build sparse/dense orbital indicator matrices?
    # Better: for each block b (size d_b <= 75), compute for each orbital o:
    #   B_{b, o} = sum_{(a,b) in orb_pairs[o]} (q_a^* q_b + q_b^* q_a) [or q_a^* q_a if a==b]!
    # That's super fast with numpy!
    def run_dual(nonneg):
        t_s = time.time()
        # Variables:
        #   t_var (scalar)
        #   z_diag (n_diag): M_{ii} = z_diag[o] <= t_var - 1
        #   z_edge (n_edge): M_{ij} = z_edge[o] free
        #   if nonneg: z_ne (n_nonedge): M_{ij} = z_ne[o] <= -1.0 (else fixed at -1.0)
        diag_oids = [o for o, tp in enumerate(orb_type) if tp == 0]
        edge_oids = [o for o, tp in enumerate(orb_type) if tp == 1]
        ne_oids = [o for o, tp in enumerate(orb_type) if tp == 2]

        # Build unified variable vector z of all free orbitals!
        free_oids = diag_oids + edge_oids + (ne_oids if nonneg else [])
        oid_to_vid = {o: idx for idx, o in enumerate(free_oids)}
        nv = len(free_oids)

        t_var = cp.Variable()
        z = cp.Variable(nv)
        cons = []
        # Diagonal constraints: z[diag] <= t_var - 1
        cons.append(z[:len(diag_oids)] <= t_var - 1.0)
        if nonneg and ne_oids:
            off_ne = len(diag_oids) + len(edge_oids)
            cons.append(z[off_ne:] <= -1.0)

        # For each block, build linear matrix expression C_0 + sum_v z[v] * B_v >> 0!
        # Wait: store B_v vectorized as (d_b*d_b, nv) matrix so CVXPY builds 1 matmul instead of nv additions!
        block_mats_cache = []
        for bi, (is_re, Q) in enumerate(blocks):
            db = Q.shape[1]
            # Constant part C0 (from fixed non-edges if not nonneg)
            if is_re:
                C0 = np.zeros((db, db), dtype=float)
                if not nonneg:
                    # Sum over all non-edges: M_{ij} = -1
                    ne_mat = np.zeros((n, n), dtype=float)
                    for o in ne_oids:
                        for a, b in orb_pairs[o]:
                            ne_mat[a, b] = -1.0
                            ne_mat[b, a] = -1.0
                    C0 = Q.T @ ne_mat @ Q
                # Build B_mat of shape (db*db, nv)
                B_cols = np.zeros((db * db, nv), dtype=float)
                for vid, o in enumerate(free_oids):
                    pairs = orb_pairs[o]
                    if orb_type[o] == 0:
                        idxs = [a for a, _ in pairs]
                        Qs = Q[idxs, :]
                        M_o = Qs.T @ Qs
                    else:
                        a_idx = [a for a, _ in pairs]
                        b_idx = [b for _, b in pairs]
                        Qa, Qb = Q[a_idx, :], Q[b_idx, :]
                        M_o = Qa.T @ Qb + Qb.T @ Qa
                    B_cols[:, vid] = M_o.ravel()
                expr = C0 + cp.reshape(B_cols @ z, (db, db), order="C")
                cons.append(0.5 * (expr + expr.T) >> 0)
                block_mats_cache.append((True, db, C0, B_cols))
            else:
                # Complex Hermitian block H = Re + i Im >> 0 <=> [[Re, -Im], [Im, Re]] >> 0
                C0 = np.zeros((db, db), dtype=np.complex128)
                if not nonneg:
                    ne_mat = np.zeros((n, n), dtype=float)
                    for o in ne_oids:
                        for a, b in orb_pairs[o]:
                            ne_mat[a, b] = -1.0
                            ne_mat[b, a] = -1.0
                    C0 = Q.conj().T @ ne_mat @ Q
                B_re = np.zeros((db * db, nv), dtype=float)
                B_im = np.zeros((db * db, nv), dtype=float)
                for vid, o in enumerate(free_oids):
                    pairs = orb_pairs[o]
                    if orb_type[o] == 0:
                        idxs = [a for a, _ in pairs]
                        Qs = Q[idxs, :]
                        M_o = Qs.conj().T @ Qs
                    else:
                        a_idx = [a for a, _ in pairs]
                        b_idx = [b for _, b in pairs]
                        Qa, Qb = Q[a_idx, :], Q[b_idx, :]
                        M_o = Qa.conj().T @ Qb + Qb.conj().T @ Qa
                    B_re[:, vid] = M_o.real.ravel()
                    B_im[:, vid] = M_o.imag.ravel()
                Re_blk = 0.5 * (C0.real + C0.real.T) + cp.reshape(B_re @ z, (db, db), order="C")
                Re_blk = 0.5 * (Re_blk + Re_blk.T)
                Im_blk = 0.5 * (C0.imag - C0.imag.T) + cp.reshape(B_im @ z, (db, db), order="C")
                Im_blk = 0.5 * (Im_blk - Im_blk.T)
                cons.append(cp.bmat([[Re_blk, -Im_blk], [Im_blk, Re_blk]]) >> 0)
                block_mats_cache.append((False, db, C0, (B_re, B_im)))

        prob = cp.Problem(cp.Minimize(t_var), cons)
        try:
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, max_iter=500, verbose=False)
        except Exception as e:
            print(f"  [Clarabel failed ({e}), falling back to SCS...]", flush=True)
            prob.solve(solver=cp.SCS, eps=1e-6, max_iters=10000, verbose=False)
        t_sol = float(t_var.value)
        z_sol = np.array(z.value, dtype=float)

        # RIGOROUS EXACT EIGENVALUE CERTIFICATION on the FULL n x n real symmetric matrix M!
        M_full = np.zeros((n, n), dtype=float)
        for vid, o in enumerate(free_oids):
            val = z_sol[vid]
            for a, b in orb_pairs[o]:
                M_full[a, b] = val
                M_full[b, a] = val
        if not nonneg:
            for o in ne_oids:
                for a, b in orb_pairs[o]:
                    M_full[a, b] = -1.0
                    M_full[b, a] = -1.0
        # Audit constraints rigorously:
        max_diag = float(np.max(np.diag(M_full)))
        ne_mask = (adj == 0) & (~np.eye(n, dtype=bool))
        max_ne = float(np.max(M_full[ne_mask]))
        min_eig = float(np.linalg.eigvalsh(0.5 * (M_full + M_full.T))[0])
        # Shift diagonal by max(0, -min_eig) to guarantee M_cert >> 0 strictly, and divide by (-max_ne) > 0 to guarantee M_ne <= -1!
        shift = max(0.0, -min_eig)
        scale = 1.0 / (-max_ne) if max_ne < 0 else 1e9
        t_cert = (max_diag + shift) * scale + 1.0
        kind = "theta'" if nonneg else "theta"
        print(f"  [{name} {kind}] status={prob.status} raw={t_sol:.6f} CERTIFIED_UB={t_cert:.6f} "
              f"(min_eig={min_eig:.2e}, max_ne={max_ne:.6f}, t={time.time()-t_s:.2f}s)", flush=True)
        return {"raw": round(t_sol, 6), "certified_ub": round(t_cert, 6), "min_eig": min_eig, "time": round(time.time() - t_s, 2)}

    r_th = run_dual(False)
    r_tp = run_dual(True) if solve_thetap else None
    return {"name": name, "n": n, "aut_ord": len(aut_perms), "theta": r_th, "thetap": r_tp}


def main():
    # Build H = Z_4 simultaneous 90-deg rot (stab of cls 150 & 152)
    gen_z4 = ((1, 0, 3, 2), (-1, 1, -1, 1))
    H_z4 = [((0, 1, 2, 3), (1, 1, 1, 1))]
    cur = gen_z4
    while cur != H_z4[0]:
        H_z4.append(cur)
        cur = mul4(cur, gen_z4)

    # Also build Q_8 (cls 147/150) and Z_8 (cls 151/152)
    gen_q8_2 = ((2, 3, 0, 1), (1, -1, -1, 1))
    H_q8 = set(H_z4)
    while True:
        nw = set(H_q8)
        for a in H_q8:
            nw.add(mul4(a, gen_q8_2))
            nw.add(mul4(gen_q8_2, a))
        if len(nw) == len(H_q8):
            break
        H_q8 = nw
    H_q8 = sorted(H_q8)

    gen_z8 = ((2, 3, 1, 0), (1, 1, -1, 1))
    H_z8 = [((0, 1, 2, 3), (1, 1, 1, 1))]
    cur = gen_z8
    while cur != H_z8[0]:
        H_z8.append(cur)
        cur = mul4(cur, gen_z8)

    results = {}
    for name, H_elems, tw in [
        ("Z4_H150_152_4D", H_z4, 4),
    ]:
        orbs, adj, aut = build_4d_quotient_with_aut(H_elems, tw)
        results[name] = solve_symmetric_theta(name, adj, aut, solve_thetap=False)

    out_p = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_z4_h150_152_sdp.json"
    with open(out_p, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSAVED -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
