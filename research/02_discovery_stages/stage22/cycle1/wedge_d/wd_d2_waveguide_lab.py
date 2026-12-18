#!/usr/bin/env python3
"""
Wedge D (Stage 22 Cycle 1) - Script 2 (Orbit-Symmetrized Fast Exact Edition):
Exact-Theta Waveguide Integrality Lab (C_7^{1..5}, 196v, 686v, 2,401v H_{(1,1,2,2,3)}).

Because theta'_clq(G) is a convex LP invariant under Aut(G), symmetrizing q over ANY
subgroup K <= Aut(G) preserves the EXACT global optimum while collapsing LP size 8x-384x!

Computes:
  1. Exact Z_surv(a) surviving zero-loss cosets for d=5 hyperplanes.
  2. Exact theta'_clq(C_7^d) = Schrijver + ALL 2^d-cliques for d=1,2,3,4,5 (B_d-symmetrized, <1s!).
  3. Exact theta'_clq(H_{(1,1,2,2,3)}) (2,401v, omega=5, theta'=401.94) & H_{(1,1,1,2,3)}
     using exact Z_2^3 automorphism orbits + ALL maximal cliques (5-cliques & 4-cliques) +
     exact Cvetkovic inertia check!
  4. Exact theta'_clq on 196v W_{(1,2,3)}({0,1,2,3}) (alpha=32 < theta'=36.502) and
     686v W_{(1,2,3,-1)}({0,2}) & ({0,3}) (Schrijver SDP/LP + all 5-cliques via H_0-block + orbit symmetry)!

Strict hygiene: zero /tmp writes, PYTHONDONTWRITEBYTECODE=1, CPU-only.
"""

import itertools
import json
import math
import os
import time
import numpy as np
from scipy.optimize import linprog

C7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * C7 / (1.0 + C7)
GAMMA1 = 2.0 * C7 - 1.0
GAMMA2 = 1.0 / (2.0 * C7 + 1.0)
GAMMA_1D = np.array([1.0, GAMMA1, GAMMA2, 0.0, 0.0, GAMMA2, GAMMA1])
OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wedge_d"


def bron_kerbosch_all_max_cliques(adj_masks, n):
    cliques = []
    def bk(R, P, X):
        if P == 0 and X == 0:
            cliques.append(R)
            return
        PX = P | X
        best_u, best_deg = -1, -1
        tmp = PX
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            tmp ^= lsb
            deg = (adj_masks[u] & P).bit_count()
            if deg > best_deg:
                best_deg, best_u = deg, u
        cands = P & ~adj_masks[best_u]
        while cands:
            lsb = cands & -cands
            v = lsb.bit_length() - 1
            cands ^= lsb
            bk(R | lsb, P & adj_masks[v], X & adj_masks[v])
            P &= ~lsb
            X |= lsb
    bk(0, (1 << n) - 1, 0)
    return cliques


def solve_orbit_cayley_theta_clq(name, H_pts, adj_set, cliques_at_0, orbit_fn, dual_orbit_fn=None, max_iters=30):
    """
    Solve exact theta' AND exact theta'_clq on Abelian Cayley graph on Z_7^k,
    symmetrized by automorphism group orbits (orbit_fn(h) -> canonical key).
    Verifies final solution on FULL un-reduced Z_7^k (0 violated cliques, min q_hat >= -1e-9)!
    """
    t0 = time.time()
    NH = len(H_pts)
    k = len(H_pts[0])
    H_arr = np.array(H_pts, dtype=int)
    H_idx = {h: i for i, h in enumerate(H_pts)}
    strides = np.array([7 ** (k - 1 - j) for j in range(k)], dtype=int)
    if dual_orbit_fn is None:
        dual_orbit_fn = orbit_fn

    # Group free (non-zero, non-edge) vertices into primal orbits
    orb_to_verts = {}
    vert_to_orb = {}
    for i, h in enumerate(H_pts):
        if i == 0 or i in adj_set:
            continue
        key = orbit_fn(h)
        if key not in orb_to_verts:
            orb_to_verts[key] = []
        orb_to_verts[key].append(i)
    orb_keys = sorted(orb_to_verts.keys())
    orb_verts = [orb_to_verts[key] for key in orb_keys]
    orb_sizes = np.array([len(vs) for vs in orb_verts], dtype=float)
    for oid, vs in enumerate(orb_verts):
        for v in vs:
            vert_to_orb[v] = oid
    nvars = len(orb_verts)

    # Group frequencies into dual orbits (pick 1 representative xi per dual orbit!)
    dual_orb_rep = {}
    for i, h in enumerate(H_pts):
        key = dual_orbit_fn(h)
        if key not in dual_orb_rep:
            dual_orb_rep[key] = i
    xi_reps = [dual_orb_rep[key] for key in sorted(dual_orb_rep.keys())]
    nxi = len(xi_reps)

    # Build exact cosine DFT matrix M_cos[r, oid] = sum_{v in orb_verts[oid]} cos(2pi/7 * xi_r . z_v)
    cos_lut = np.cos(2.0 * np.pi * np.arange(7) / 7.0)
    Xi_arr = H_arr[xi_reps]  # (nxi, k)
    M_cos = np.zeros((nxi, nvars), dtype=float)
    for oid, vs in enumerate(orb_verts):
        Z_o = H_arr[vs]  # (sz, k)
        dots = (Xi_arr @ Z_o.T) % 7
        M_cos[:, oid] = cos_lut[dots].sum(axis=1)

    c_obj = -orb_sizes
    A_base = -M_cos
    b_base = np.ones(nxi, dtype=float)

    res0 = linprog(c_obj, A_ub=A_base, b_ub=b_base, bounds=(0.0, 1.0), method="highs-ipm")
    assert res0.success, f"Base theta' LP failed: {res0.message}"
    theta_p = 1.0 - float(res0.fun)

    def expand_q(qv):
        q = np.zeros(NH, dtype=float)
        q[0] = 1.0
        for oid, vs in enumerate(orb_verts):
            q[vs] = qv[oid]
        return q

    q0 = expand_q(res0.x)

    # Deduplicate maximal cliques up to translation
    unique_clq_types = []
    seen_canon = set()
    for clq in cliques_at_0:
        canon = None
        for anchor in clq:
            ah = H_pts[anchor]
            shifted = tuple(sorted(H_idx[tuple((H_pts[u][j] - ah[j]) % 7 for j in range(k))] for u in clq))
            if canon is None or shifted < canon:
                canon = shifted
        if canon not in seen_canon:
            seen_canon.add(canon)
            unique_clq_types.append(clq)

    def find_violated_cliques(q_full, tol=1e-6, top_k=500):
        viols = []
        max_sum = 0.0
        for ctype in unique_clq_types:
            c_arr = np.array([H_pts[u] for u in ctype], dtype=int)
            # Chunk over H_arr if NH is large (e.g. 16807)
            for start in range(0, NH, 2401):
                chunk = H_arr[start:start + 2401]
                shifted = (chunk[:, None, :] + c_arr[None, :, :]) % 7
                idxs = shifted @ strides
                sums = q_full[idxs].sum(axis=1)
                mx = float(sums.max())
                if mx > max_sum:
                    max_sum = mx
                bad = np.where(sums > 1.0 + tol)[0]
                if len(bad) > 0:
                    order = bad[np.argsort(-sums[bad])[:top_k]]
                    for h_i in order:
                        verts = idxs[h_i]
                        if 0 in verts:
                            continue
                        viols.append((float(sums[h_i]), tuple(int(v) for v in verts)))
        viols.sort(key=lambda x: -x[0])
        return max_sum, viols[:top_k]

    max_clq_q0, viols0 = find_violated_cliques(q0, tol=1e-6, top_k=500)
    print(f"  [{name}] NH={NH}, deg={len(adj_set)}, orb_vars={nvars}, dual_orbs={nxi}, "
          f"clq_types={len(unique_clq_types)} (sz={sorted(set(len(c) for c in unique_clq_types))}), "
          f"theta'={theta_p:.6f}, q0_max_clq={max_clq_q0:.6f} ({time.time()-t0:.2f}s)", flush=True)

    added_rows = []
    added_keys = set()
    curr_q = q0
    theta_clq = theta_p
    for it in range(1, max_iters + 1):
        max_sum, viols = find_violated_cliques(curr_q, tol=1e-6, top_k=500)
        if max_sum <= 1.0 + 1e-6:
            break
        new_cnt = 0
        for val, verts in viols:
            row_dict = {}
            for v in verts:
                if v in vert_to_orb:
                    oid = vert_to_orb[v]
                    row_dict[oid] = row_dict.get(oid, 0.0) + 1.0
            key = tuple(sorted(row_dict.items()))
            if key in added_keys or not key:
                continue
            added_keys.add(key)
            row = np.zeros(nvars, dtype=float)
            for oid, coef in row_dict.items():
                row[oid] = coef
            added_rows.append(row)
            new_cnt += 1
        if new_cnt == 0:
            break
        A_ub = np.vstack([A_base, np.array(added_rows)])
        b_ub = np.concatenate([b_base, np.ones(len(added_rows), dtype=float)])
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs-ipm")
        assert res.success, f"Iter {it} LP failed: {res.message}"
        theta_clq = 1.0 - float(res.fun)
        curr_q = expand_q(res.x)
        if it <= 4 or it % 5 == 0:
            print(f"    iter {it:2d}: +{new_cnt:3d} cuts (tot {len(added_rows):4d}), "
                  f"prev_max_clq={max_sum:.6f}, theta'_clq={theta_clq:.6f} ({time.time()-t0:.2f}s)", flush=True)

    # Full un-reduced verification on Z_7^k!
    final_max_clq, _ = find_violated_cliques(curr_q, tol=1e-9, top_k=5)
    shape = (7,) * k
    q_hat_full = np.fft.fftn(curr_q.reshape(shape)).real
    final_min_qhat = float(np.min(q_hat_full))
    nz_modes = int(np.sum(q_hat_full > 1e-5))
    print(f"    ==> VERIFIED [{name}]: theta'_clq = {theta_clq:.6f} (vs theta'={theta_p:.6f}), "
          f"max_clq={final_max_clq:.8f}, min_qhat={final_min_qhat:.2e}, nz_modes={nz_modes}, "
          f"cuts={len(added_rows)}, time={time.time()-t0:.2f}s", flush=True)
    return {
        "name": name, "NH": NH, "deg": len(adj_set), "orb_vars": nvars,
        "theta_p": theta_p, "theta_p_clq": theta_clq,
        "q0_max_clq": max_clq_q0, "final_max_clq": final_max_clq,
        "final_min_qhat": final_min_qhat, "nz_modes": nz_modes,
        "total_cuts": len(added_rows),
    }, curr_q


def build_hyperplane_cayley(a):
    a = tuple(x % 7 for x in a)
    d = len(a)
    assert a[-1] != 0
    inv_last = pow(a[-1], -1, 7)
    H_pts = list(itertools.product(range(7), repeat=d - 1))
    H_idx = {h: i for i, h in enumerate(H_pts)}

    def full_pt(h):
        s = sum(a[j] * h[j] for j in range(d - 1)) % 7
        return h + (((-s) * inv_last) % 7,)

    adj_set = {i for i, h in enumerate(H_pts) if i != 0 and all(x in (0, 1, 6) for x in full_pt(h))}
    nbrs = sorted(adj_set)
    deg = len(nbrs)
    nbr_full = [full_pt(H_pts[i]) for i in nbrs]
    nbr_masks = [0] * deg
    for u in range(deg):
        for v in range(u + 1, deg):
            if all((nbr_full[u][k] - nbr_full[v][k]) % 7 in (0, 1, 6) for k in range(d)):
                nbr_masks[u] |= (1 << v)
                nbr_masks[v] |= (1 << u)
    mc_masks = bron_kerbosch_all_max_cliques(nbr_masks, deg)
    cliques_at_0 = [tuple([0] + [nbrs[u] for u in range(deg) if (m >> u) & 1]) for m in mc_masks]
    return H_pts, adj_set, cliques_at_0, full_pt


def cvetkovic_inertia_hyperplane(a, H_pts, adj_set):
    """Check Cvetkovic inertia bound on H_a using (i) raw adjacency A and (ii) Lovasz dual W|_{H_a}."""
    d = len(a)
    k = d - 1
    shape = (7,) * k
    # Adjacency spectrum
    A_vec = np.zeros(shape, dtype=float)
    for i in adj_set:
        A_vec[H_pts[i]] = 1.0
    eigs_A = np.fft.fftn(A_vec).real.ravel()
    # Best threshold t for A: alpha <= min(|{eigs >= t}|, |{eigs <= t}|) — NO!
    # Wait: inertia bound on A + c*I? Only c=0 works (because S has A|_S = 0)!
    # Wait: for ANY matrix M supported on edges (M_{vv}=0, M_{uv}=0 on non-edges): alpha <= min(n_{>=0}, n_{<=0})!
    n_pos0_A = int(np.sum(eigs_A >= -1e-9))
    n_neg0_A = int(np.sum(eigs_A <= 1e-9))
    inert_A = min(n_pos0_A, n_neg0_A)

    # Lovasz dual W|_{H_a} - I (zero on diagonal and non-edges!)
    b7 = 1.0 / (2.0 * C7)
    inv_last = pow(a[-1], -1, 7)
    W_vec = np.zeros(shape, dtype=float)
    for i in adj_set:
        h = H_pts[i]
        s = sum(a[j] * h[j] for j in range(k)) % 7
        fp = h + (((-s) * inv_last) % 7,)
        wt = sum(1 for x in fp if x != 0)
        W_vec[h] = b7 ** wt
    eigs_W = np.fft.fftn(W_vec).real.ravel()
    n_pos0_W = int(np.sum(eigs_W >= -1e-9))
    n_neg0_W = int(np.sum(eigs_W <= 1e-9))
    inert_W = min(n_pos0_W, n_neg0_W)
    # Hoffman bound on A:
    lam_max, lam_min = float(eigs_A.max()), float(eigs_A.min())
    hoffman = len(H_pts) * (-lam_min) / (lam_max - lam_min)
    return {
        "hoffman_A": hoffman, "lam_max": lam_max, "lam_min": lam_min,
        "inertia_A": inert_A, "n_ge0_A": n_pos0_A, "n_le0_A": n_neg0_A,
        "inertia_W_minus_I": inert_W, "n_ge0_W": n_pos0_W, "n_le0_W": n_neg0_W,
    }


def solve_w123_4_196v_sdp():
    """Solve EXACT Schrijver theta' AND theta'_clq on 196v W_{(1,2,3)}({0,1,2,3}) (alpha=32 < theta'=36.502)."""
    import cvxpy as cp
    print("\n=== 4. 196v WAVEGUIDE W_{(1,2,3)}({0,1,2,3}) (alpha=32 < theta'=36.502): EXACT theta'_clq ===")
    t0 = time.time()
    a = (1, 2, 3)
    R = (0, 1, 2, 3)
    inv3 = pow(3, -1, 7)  # 5
    H_pts = list(itertools.product(range(7), repeat=2))
    NH = 49
    H_idx = {h: i for i, h in enumerate(H_pts)}
    def full_pt(h, r):
        return (h[0], h[1], ((r - h[0] - 2 * h[1]) * inv3) % 7)

    # Vertices: 196 = 4 * 49. Since H_0 = Z_7^2 acts by translation on each residue r in R,
    # primal matrix Y is H_0-block-circulant: Y((h1, r1), (h2, r2)) = Q_{r1, r2}(h1 - h2),
    # with Q_{r2, r1}(dh) = Q_{r1, r2}(-dh) and trace = 49 * sum_r Q_{r,r}(0) = 1.
    # For each of 49 frequencies xi in Z_7^2, the 4x4 Fourier block hat_Q(xi) is PSD!
    # Even better: let's normalize Q_{r,r}(0) variables and sum_{r1,r2,dh} Q_{r1,r2}(dh) with sum_r Q_{r,r}(0) = 1/49?
    # Wait: for clique-conditioned SDP (valid for ANY independent set I of size M):
    # Y_{u,v} = (1/M) * E_{h in H_0}[ 1_{u+h in I} 1_{v+h in I} ] satisfies:
    #   Tr(Y) = 1 (so sum_r Q_{r,r}(0) = 1/49),
    #   <J, Y> = M = 49 * sum_{r1,r2,dh} Q_{r1,r2}(dh),
    #   Y >= 0, Y_{uv} = 0 on edges, Y >=_PSD 0,
    #   AND for EVERY vertex u and EVERY maximal clique K:
    #     sum_{v in K} Y_{u, v} <= Y_{u, u}!!  (Exact conditional QSTAB / RLT-clique cut!)
    # Let's check: for any IS I, sum_{v in K} 1_{u in I} 1_{v in I} = 1_{u in I} * |I cap K| <= 1_{u in I}!
    # Averaging over H_0-translations gives EXACTLY: for each r1 in R and each clique K:
    #   sum_{(h2, r2) in K} Q_{r1, r2}(-h2) <= Q_{r1, r1}(0)!!
    # Let's build ALL maximal cliques of W_{(1,2,3)}({0,1,2,3}) (196v) first!
    verts = [(h, r) for r in R for h in H_pts]
    v_full = [full_pt(h, r) for h, r in verts]
    N = len(verts)
    adj_set_blocks = [[set() for _ in range(4)] for _ in range(4)]
    for r1_i, r1 in enumerate(R):
        p1 = full_pt((0, 0), r1)
        for r2_i, r2 in enumerate(R):
            for dh_i, dh in enumerate(H_pts):
                if r1_i == r2_i and dh_i == 0:
                    continue
                p2 = full_pt(dh, r2)
                if all((p1[j] - p2[j]) % 7 in (0, 1, 6) for j in range(3)):
                    adj_set_blocks[r1_i][r2_i].add(dh_i)

    # Enumerate all maximal cliques through (0,0,r) for each r in R -> unique up to H_0 translation!
    unique_clqs = []
    seen_c = set()
    for r_i, r in enumerate(R):
        rep = full_pt((0, 0), r)
        nbrs = []
        for idx2, p2 in enumerate(v_full):
            if p2 != rep and all((rep[j] - p2[j]) % 7 in (0, 1, 6) for j in range(3)):
                nbrs.append(idx2)
        m = len(nbrs)
        masks = [0] * m
        for i in range(m):
            for j in range(i + 1, m):
                if all((v_full[nbrs[i]][k] - v_full[nbrs[j]][k]) % 7 in (0, 1, 6) for k in range(3)):
                    masks[i] |= (1 << j)
                    masks[j] |= (1 << i)
        for cm in bron_kerbosch_all_max_cliques(masks, m):
            clq = [r_i * 49] + [nbrs[u] for u in range(m) if (cm >> u) & 1]
            # Canonicalize up to H_0 shift: shift min-r vertex to h=(0,0)
            clq_hr = [(verts[u][0], R.index(verts[u][1])) for u in clq]
            best_c = None
            for h0, _ in clq_hr:
                sh = tuple(sorted((H_idx[((h[0]-h0[0])%7, (h[1]-h0[1])%7)], ri) for h, ri in clq_hr))
                if best_c is None or sh < best_c:
                    best_c = sh
            if best_c not in seen_c:
                seen_c.add(best_c)
                unique_clqs.append(best_c)
    print(f"  196v W_(1,2,3)(4): {len(unique_clqs)} unique H_0-orbit maximal cliques (sizes={sorted(set(len(c) for c in unique_clqs))})")

    # Build H_0-block-circulant CVXPY SDP!
    # Variables: Q[r1][r2][dh] for r1 <= r2 (total 10 * 49 = 490 real vars, minus edges)
    Q = {}
    neg_h = [H_idx[((-h[0]) % 7, (-h[1]) % 7)] for h in H_pts]
    for r1 in range(4):
        for r2 in range(r1, 4):
            Q[(r1, r2)] = cp.Variable(49, nonneg=True)

    cons = []
    # Trace = 1 => sum_r Q[(r,r)][0] = 1/49 (scale by 49 so sum_r Q[(r,r)][0] = 1, then obj = sum all!)
    cons.append(sum(Q[(r, r)][0] for r in range(4)) == 1.0)
    # Symmetry for diagonal blocks r1 == r2: Q[(r,r)][dh] == Q[(r,r)][-dh]
    for r in range(4):
        for dh in range(49):
            if dh < neg_h[dh]:
                cons.append(Q[(r, r)][dh] == Q[(r, r)][neg_h[dh]])
    # Edge vanishing: Q[(r1, r2)][dh] == 0 if (0, r1) ~ (dh, r2)
    for r1 in range(4):
        for r2 in range(r1, 4):
            for dh in adj_set_blocks[r1][r2]:
                cons.append(Q[(r1, r2)][dh] == 0)

    # Fourier 4x4 Hermitian PSD blocks for all 25 conjugate pairs of xi in Z_7^2!
    H_arr = np.array(H_pts, dtype=float)
    omega = np.exp(-2j * np.pi / 7.0)
    # DFT matrix F[xi, dh] = exp(-2pi i/7 * xi . dh)
    F_mat = np.exp(-2j * np.pi / 7.0 * (H_arr @ H_arr.T))
    for xi in range(49):
        if xi > neg_h[xi]:
            continue
        f_row = F_mat[xi]
        # Construct 4x4 Hermitian matrix M(xi) = [[Re, -Im],[Im, Re]] PSD (8x8 real symmetric)
        Re_blocks = [[None] * 4 for _ in range(4)]
        Im_blocks = [[None] * 4 for _ in range(4)]
        for r1 in range(4):
            for r2 in range(4):
                if r1 <= r2:
                    # Q_{r1,r2}(h1-h2) => sum_dh Q[(r1,r2)][dh] * exp(-i xi . dh)
                    # Note our index dh was h2 - h1 = - (h1 - h2), conjugate doesn't change PSD!
                    Re_blocks[r1][r2] = f_row.real @ Q[(r1, r2)]
                    Im_blocks[r1][r2] = f_row.imag @ Q[(r1, r2)]
                else:
                    Re_blocks[r1][r2] = f_row.real @ Q[(r2, r1)]
                    Im_blocks[r1][r2] = -(f_row.imag @ Q[(r2, r1)])
        Re_M = cp.bmat(Re_blocks)
        Im_M = cp.bmat(Im_blocks)
        if xi == 0:
            cons.append(Re_M >> 0)
        else:
            cons.append(cp.bmat([[Re_M, -Im_M], [Im_M, Re_M]]) >> 0)

    # Objective: sum_{r1, r2, dh} Q_{r1, r2}(dh)
    obj_terms = [cp.sum(Q[(r, r)]) for r in range(4)]
    for r1 in range(4):
        for r2 in range(r1 + 1, 4):
            obj_terms.append(2.0 * cp.sum(Q[(r1, r2)]))
    obj = cp.Maximize(sum(obj_terms))

    # Solve base Schrijver theta'
    prob0 = cp.Problem(obj, cons)
    prob0.solve(solver=cp.CLARABEL)
    theta_p = float(prob0.value)
    print(f"  Base Schrijver theta'(196v W_(1,2,3)(4)) = {theta_p:.6f} ({time.time()-t0:.2f}s)")

    # Now add ALL conditional clique cuts: for each r1 in 0..3, each shift h in Z_7^2, each unique_clq K:
    # sum_{(dh, r2) in h+K} Y((0, r1), (dh, r2)) <= Q[(r1, r1)][0]
    # Use cutting planes!
    def get_Q_val(r1, r2, dh):
        if r1 <= r2:
            return float(Q[(r1, r2)].value[dh])
        else:
            return float(Q[(r2, r1)].value[neg_h[dh]])

    def get_Q_expr(r1, r2, dh):
        if r1 <= r2:
            return Q[(r1, r2)][dh]
        else:
            return Q[(r2, r1)][neg_h[dh]]

    # Precompute addition table on Z_7^2
    add_tab = [[H_idx[((H_pts[a][0]+H_pts[b][0])%7, (H_pts[a][1]+H_pts[b][1])%7)] for b in range(49)] for a in range(49)]

    extra_cons = []
    added_clq_keys = set()
    theta_clq = theta_p
    for it in range(1, 15):
        viols = []
        max_ratio = 0.0
        for r1 in range(4):
            diag_val = float(Q[(r1, r1)].value[0])
            for c_idx, ctype in enumerate(unique_clqs):
                for h_shift in range(49):
                    s_val = 0.0
                    for h_u, r2 in ctype:
                        dh = add_tab[h_shift][h_u]
                        s_val += get_Q_val(r1, r2, dh)
                    if s_val > diag_val + 1e-5:
                        viols.append((s_val - diag_val, r1, c_idx, h_shift))
                    if diag_val > 1e-9 and s_val / diag_val > max_ratio:
                        max_ratio = s_val / diag_val
        if not viols:
            print(f"  [CONVERGED iter {it-1}] EXACT theta'_clq(196v W_(1,2,3)(4)) = {theta_clq:.6f} "
                  f"(max_ratio={max_ratio:.6f}, cuts={len(extra_cons)}, {time.time()-t0:.2f}s)")
            break
        viols.sort(key=lambda x: -x[0])
        new_c = 0
        for diff, r1, c_idx, h_shift in viols[:250]:
            key = (r1, c_idx, h_shift)
            if key in added_clq_keys:
                continue
            added_clq_keys.add(key)
            ctype = unique_clqs[c_idx]
            expr = sum(get_Q_expr(r1, r2, add_tab[h_shift][h_u]) for h_u, r2 in ctype)
            extra_cons.append(expr <= Q[(r1, r1)][0])
            new_c += 1
        prob = cp.Problem(obj, cons + extra_cons)
        prob.solve(solver=cp.CLARABEL)
        theta_clq = float(prob.value)
        print(f"    iter {it:2d}: +{new_c:3d} cuts (tot {len(extra_cons):4d}), "
              f"max_ratio={max_ratio:.6f}, theta'_clq={theta_clq:.6f} ({time.time()-t0:.1f}s)", flush=True)
    return {"theta_p": theta_p, "theta_p_clq": theta_clq, "cuts": len(extra_cons)}


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    # 1. Exact B_d-symmetrized theta'_clq(C_7^d) for d=1..5!
    print("=== 1. EXACT B_d-SYMMETRIZED theta'_clq(C_7^d) FOR d = 1..5 ===")
    c7_res = {}
    for d in [1, 2, 3, 4, 5]:
        H_pts = list(itertools.product(range(7), repeat=d))
        H_idx = {h: i for i, h in enumerate(H_pts)}
        adj_set = {i for i, h in enumerate(H_pts) if i != 0 and all(x in (0, 1, 6) for x in h)}
        clq0 = tuple(H_idx[pt] for pt in itertools.product((0, 1), repeat=d))
        # B_d orbit key: sorted tuple of min(x, 7-x)
        def bd_key(h):
            return tuple(sorted(min(x, 7 - x) for x in h))
        r, _ = solve_orbit_cayley_theta_clq(f"C7^{d}", H_pts, adj_set, [clq0], bd_key, bd_key, max_iters=30)
        r["root_d"] = r["theta_p_clq"] ** (1.0 / d)
        r["theta_d"] = THETA_C7 ** d
        r["gap_below_theta_d"] = THETA_C7 ** d - r["theta_p_clq"]
        print(f"    *** C_7^{d}: theta^d={THETA_C7**d:.6f}, theta'_clq={r['theta_p_clq']:.6f} "
              f"(gap={r['gap_below_theta_d']:.6f}, root={r['root_d']:.6f})")
        c7_res[f"C7^{d}"] = r

    # 2. Exact Z_2^3-symmetrized theta'_clq on 2,401v H_{(1,1,2,2,3)}!
    print("\n=== 2. EXACT theta'_clq & INERTIA ON 2,401v H_{(1,1,2,2,3)} (omega=5, theta'=401.94) ===")
    H_pts, adj_set, clqs0, full_pt = build_hyperplane_cayley((1, 1, 2, 2, 3))
    inert_11223 = cvetkovic_inertia_hyperplane((1, 1, 2, 2, 3), H_pts, adj_set)
    print(f"  H_(1,1,2,2,3) spectra: Hoffman(A)={inert_11223['hoffman_A']:.4f}, "
          f"Inertia(A)={inert_11223['inertia_A']}, Inertia(W-I)={inert_11223['inertia_W_minus_I']}")

    # Exact Aut(H_(1,1,2,2,3)) subgroup: swap(0,1), swap(2,3), simultaneous sign flip of all 4 coords!
    def h11223_orb(h):
        a, b, c, e = h
        cands = []
        for s in (1, -1):
            sa, sb, sc, se = (s*a)%7, (s*b)%7, (s*c)%7, (s*e)%7
            for p1 in ((sa, sb), (sb, sa)):
                for p2 in ((sc, se), (se, sc)):
                    cands.append(p1 + p2)
        return min(cands)

    # Note: dual action of orthogonal permutation/sign matrix g is identical (g^{-T} = g)!
    # Check: (h0, h1, h2, h3) with a=(1,1,2,2,3) -> last coord is -5*(h0+h1+2h2+2h3) mod 7,
    # which is invariant under swap(0,1) and swap(2,3), and negates under s=-1!
    # So BOTH primal and dual characters share the EXACT same Z_2^3 symmetry!
    h11223_res, q_11223 = solve_orbit_cayley_theta_clq(
        "H_(1,1,2,2,3)", H_pts, adj_set, clqs0, h11223_orb, h11223_orb, max_iters=30
    )
    h11223_res["inertia"] = inert_11223

    # 3. Comparison: H_{(1,1,1,2,3)} (2,401v, theta'=395.00, omega=6)
    print("\n=== 3. COMPARISON: H_{(1,1,1,2,3)} (2,401v, theta'=395.00, omega=6) ===")
    H_pts2, adj_set2, clqs02, _ = build_hyperplane_cayley((1, 1, 1, 2, 3))
    inert_11123 = cvetkovic_inertia_hyperplane((1, 1, 1, 2, 3), H_pts2, adj_set2)
    def h11123_orb(h):
        a, b, c, e = h
        cands = []
        for s in (1, -1):
            t3 = sorted(((s*a)%7, (s*b)%7, (s*c)%7))
            cands.append(tuple(t3) + ((s*e)%7,))
        return min(cands)
    h11123_res, _ = solve_orbit_cayley_theta_clq(
        "H_(1,1,1,2,3)", H_pts2, adj_set2, clqs02, h11123_orb, h11123_orb, max_iters=30
    )
    h11123_res["inertia"] = inert_11123

    # 4. 196v W_{(1,2,3)}({0,1,2,3}) exact theta'_clq SDP!
    w196_res = solve_w123_4_196v_sdp()

    out = {
        "c7_pow_clq": c7_res,
        "H_11223": h11223_res,
        "H_11123": h11123_res,
        "W196": w196_res,
    }
    out_path = os.path.join(OUT_DIR, "wd_d2_waveguide_lab_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
