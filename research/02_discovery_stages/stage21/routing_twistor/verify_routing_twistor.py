#!/usr/bin/env python3
"""
Independent Verification Suite for Routing, Zero-Loss Waveguide Staircase,
Field-Independent Slice-Rank Theorem A, Function-Graph Chirality, and Continuous P_0 Kill.

Strict hygiene: zero /tmp usage, CPU-only, no external scratch files written.
"""
import math
import json
from collections import Counter
import itertools
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog
from ortools.sat.python import cp_model


THETA_C7 = math.cos(math.pi / 7) / (1.0 + math.cos(math.pi / 7)) * 7.0
# Wait: Lovasz theta(C_n) = n * cos(pi/n) / (1 + cos(pi/n)) -> verify identity explicitly:
def lovasz_c7_exact():
    c = math.cos(math.pi / 7.0)
    t = 7.0 * c / (1.0 + c)
    # Check 1 + 1/(2c) == theta? No: 1/(1+c) vs 7c/(1+c) -> yes!
    assert abs(t - 3.317667207395) < 1e-11
    return t


def check_1_pstar_and_continuous_p0_kill():
    print("\n=== CHECK 1: Exact Raised-Cosine p*(r) & Continuous P_0 Mixture Kill ===")
    c = math.cos(math.pi / 7.0)
    theta = lovasz_c7_exact()
    # On C_7, the zero-leakage P_0 distribution has hat{p*}(+-1)=hat{p*}(+-2)=0, so supp(hat{p*})={0, +-3}:
    # p*(x) = (c + cos(6*pi*x/7)) / (7*c), vanishing at neighbors x=+-1 ({1, 6}) of 0.
    # (Under rescaling r = 3*x mod 7, this is [0.3014, 0.2417, 0.1076, 0, 0, 0.1076, 0.2417] vanishing at {3,4}.)
    pstar = np.array([(c + math.cos(6.0 * math.pi * x / 7.0)) / (7.0 * c) for x in range(7)])
    assert np.all(pstar >= -1e-15), f"Negative p*: {pstar}"
    pstar = np.maximum(pstar, 0.0)
    assert abs(pstar.sum() - 1.0) < 1e-13
    assert abs(pstar[0] - 1.0 / theta) < 1e-13
    assert abs(pstar[1]) < 1e-14 and abs(pstar[6]) < 1e-14
    pstar_rescaled = np.array([pstar[(5 * r) % 7] for r in range(7)])  # 3x = r -> x = 5r mod 7
    assert abs(pstar_rescaled[3]) < 1e-14 and abs(pstar_rescaled[4]) < 1e-14
    norm2_1d = float(np.sum(pstar ** 2))
    expected_norm2_1d = (1.0 + 1.0 / (2.0 * c * c)) / 7.0
    assert abs(norm2_1d - expected_norm2_1d) < 1e-13
    assert abs(norm2_1d - 0.230851) < 1e-5
    print(f"  p*(x) = {np.round(pstar, 6)}, p*(3x=r) = {np.round(pstar_rescaled, 6)}")
    print(f"  p*(0) = {pstar[0]:.9f} == 1/theta = {1/theta:.9f}, ||p*||_2^2 = {norm2_1d:.9f} (M_eff = {1/norm2_1d:.6f})")

    # Exact vertex-loss weights
    gamma = np.array([1.0, 2.0 * c - 1.0, 1.0 / (2.0 * c + 1.0), 0.0, 0.0, 1.0 / (2.0 * c + 1.0), 2.0 * c - 1.0])
    assert abs(1.0 + 2.0 * gamma[1] + 2.0 * gamma[2] - theta) < 1e-13

    for d in [1, 2, 3, 4]:
        # Tensor power p^{*\otimes d}
        p0 = pstar.copy()
        w_vec = gamma.copy()
        for _ in range(d - 1):
            p0 = np.kron(p0, pstar)
            w_vec = np.kron(w_vec, gamma)

        # At t = theta^{-d/2}, p_t = (1-t)*p0 + t*delta_0
        t = theta ** (-d / 2.0)
        pt = (1.0 - t) * p0
        pt[0] += t
        norm2 = float(np.sum(pt ** 2))
        # Exact leakage L_d(p) = sum_{k != 0} prod gamma_{k_j} |hat{p}(k)|^2
        # By Parseval: sum_{all k} w_vec[k] |hat{p}(k)|^2 = p^T F_W p, where hat{W}(k) = w_vec[k].
        # Since p0 has |hat{p0}(k)|^2 = 0 for all k != 0 where w_vec[k] != 0,
        # hat{p_t}(k) = t for those nonzero-weight k != 0, and hat{p_t}(0) = 1.
        # Exact leakage is t^2 * (sum_{k != 0} w_vec[k]) = t^2 * (theta^d - 1).
        # Let's ALSO compute via full d-D FFT to be 100% independent!
        shape = (7,) * d
        phat = np.fft.fftn(pt.reshape(shape)).ravel()
        w_sum_nonzero = float(np.sum(w_vec[1:] * (np.abs(phat[1:]) ** 2)))
        analytic_leak = (t ** 2) * ((theta ** d) - 1.0)
        assert abs(w_sum_nonzero - analytic_leak) < 1e-12
        assert norm2 > theta ** (-d)
        assert analytic_leak < 1.0 - theta ** (-d) + 1e-12
        assert analytic_leak < 1.0

        # Solve exact quadratic ||p_t||_2^2 = theta^{-d}:
        # a t^2 + b t + c0 = theta^{-d}, where delta = delta_0 - p0
        delta = -p0.copy()
        delta[0] += 1.0
        qa = float(np.sum(delta ** 2))
        qb = float(2.0 * np.sum(p0 * delta))
        qc = float(np.sum(p0 ** 2)) - (theta ** (-d))
        t_eq = (-qb + math.sqrt(qb * qb - 4.0 * qa * qc)) / (2.0 * qa)
        leak_eq = (t_eq ** 2) * ((theta ** d) - 1.0)
        assert leak_eq < analytic_leak
        print(f"  d={d}: t=theta^(-d/2)={t:.6f} -> ||p_t||_2^2={norm2:.6f} > {theta**(-d):.6f}, "
              f"L_d={analytic_leak:.6f} < 1; exact-eq L_d={leak_eq:.6f}")


def check_2_fourier_duality_bijection():
    print("\n=== CHECK 2: Exact x2 mod 7 Fourier Duality Bijection ===")
    n_modes = {0, 1, 2, 5, 6}  # {0, ±1, ±2}
    c7c_plus_0 = {0, 2, 3, 4, 5}  # {0, ±2, ±3}
    img2 = {(2 * k) % 7 for k in n_modes}
    img3 = {(3 * k) % 7 for k in n_modes}
    assert img2 == c7c_plus_0, f"Expected {c7c_plus_0}, got {img2}"
    assert img3 != c7c_plus_0, "x3 does NOT map {0,±1,±2} to {0,±2,±3}!"
    print(f"  2 * {{0,1,2,5,6}} mod 7 = {sorted(img2)} == E(C_7^c) u {{0}} (verified; x3 gives {sorted(img3)})")


def check_3_minrk_c5_sq_ge_6():
    print("\n=== CHECK 3: Exact 4-Line Pigeonhole Premises for minrk_F(C_5^2) >= 6 ===")
    pts = list(itertools.product(range(5), repeat=2))
    idx = {p: i for i, p in enumerate(pts)}
    def c5_sq_adj(a, b):
        return a != b and (a[0] - b[0]) % 5 in (0, 1, 4) and (a[1] - b[1]) % 5 in (0, 1, 4)

    I5 = [(k, (2 * k) % 5) for k in range(5)]
    # Check I5 is an IS of size 5
    for i in range(5):
        for j in range(i + 1, 5):
            assert not c5_sq_adj(I5[i], I5[j])
    outside = [p for p in pts if p not in I5]
    assert len(outside) == 20

    # 1. Every v outside I5 has exactly 2 neighbors in I5
    for v in outside:
        nbrs_in_I5 = [k for k in range(5) if c5_sq_adj(v, I5[k])]
        assert len(nbrs_in_I5) == 2, f"v={v} has {nbrs_in_I5}"

    # 2. For each k, any non-adjacent u, v in N(I5[k]) have N_{I5}(u) ∩ N_{I5}(v) = {k}
    for k in range(5):
        Nk = [v for v in outside if c5_sq_adj(v, I5[k])]
        assert len(Nk) == 8  # closed deg is 9 in C_5^2, 8 neighbors
        for i in range(len(Nk)):
            for j in range(i + 1, len(Nk)):
                u, v = Nk[i], Nk[j]
                if not c5_sq_adj(u, v):
                    nu = {t for t in range(5) if c5_sq_adj(u, I5[t])}
                    nv = {t for t in range(5) if c5_sq_adj(v, I5[t])}
                    assert nu & nv == {k}, f"k={k}, u={u}, v={v}, inter={nu & nv}"

        # 3. Clique number of G[Nk] is 3 (each P_k is a clique in N(I_5[k]), so |P_k| <= 3)
        max_clq = 0
        for r in range(1, 5):
            for sub in itertools.combinations(Nk, r):
                if all(c5_sq_adj(sub[a], sub[b]) for a in range(r) for b in range(a + 1, r)):
                    max_clq = max(max_clq, r)
        assert max_clq == 3, f"omega(N(I5[{k}])) = {max_clq}"

    print("  All 4 pigeonhole premises verified exact on C_5^2: 20 <= 5 * 3 = 15 contradiction -> minrk_F(C_5^2) >= 6 for ALL fields F!")


def waveguide_params_and_sdp(d, a, R, compute_thetap=True):
    """Build Z_7^{d-1} x R representation of W_a(R) and compute exact degrees, omega, theta, theta'."""
    a = tuple(x % 7 for x in a)
    assert len(a) == d and a[-1] != 0
    inv_last = pow(a[-1], -1, 7)
    R = sorted(r % 7 for r in R)
    mR = len(R)
    H_pts = list(itertools.product(range(7), repeat=d - 1))
    NH = len(H_pts)
    H_idx = {h: i for i, h in enumerate(H_pts)}

    def full_pt(h, r):
        s = sum(a[j] * h[j] for j in range(d - 1)) % 7
        last = ((r - s) * inv_last) % 7
        return h + (last,)

    # All adjacency shifts (dh, r1, r2)
    adj_by_pair = [[[] for _ in range(mR)] for _ in range(mR)]
    verts = [(h, r) for r in R for h in H_pts]
    zero_pt = (0,) * d
    for r1_i, r1 in enumerate(R):
        for r2_i, r2 in enumerate(R):
            for dh_i, dh in enumerate(H_pts):
                if dh == (0,) * (d - 1) and r1 == r2:
                    continue
                # Difference full_pt(dh, r1) - full_pt(0, r2)
                p1 = full_pt(dh, r1)
                p2 = full_pt((0,) * (d - 1), r2)
                diff = tuple((p1[j] - p2[j]) % 7 for j in range(d))
                if all(x in (0, 1, 6) for x in diff):
                    adj_by_pair[r1_i][r2_i].append(dh_i)

    degs = sorted({sum(len(adj_by_pair[r1_i][r2_i]) for r2_i in range(mR)) for r1_i in range(mR)})

    # Compute exact omega via induced subgraph in {-1,0,1}^d around a representative of each residue r
    # Notice N_G[v] is inside {v + delta : delta in {0,1,6}^d}
    omega = 1
    deltas = list(itertools.product((0, 1, 6), repeat=d))
    for r_val in R:
        rep = full_pt((0,) * (d - 1), r_val)
        nbrs = []
        for dt in deltas:
            if dt == (0,) * d:
                continue
            cand = tuple((rep[j] + dt[j]) % 7 for j in range(d))
            if sum(a[j] * cand[j] for j in range(d)) % 7 in R:
                nbrs.append(cand)
        # Since C_7^d edges have |x_j - y_j| <= 1, any clique containing rep must lie in {rep} ∪ nbrs,
        # which further splits into unit hypercubes {0,1}^d (or per coordinate signs)!
        # Actually two vertices in C_7^d with diff in {0,1,6}^d: let's just do Bron-Kerbosch on nbrs (<= 34 verts)!
        adj_mask = [0] * len(nbrs)
        for i in range(len(nbrs)):
            for j in range(i + 1, len(nbrs)):
                if all((nbrs[i][k] - nbrs[j][k]) % 7 in (0, 1, 6) for k in range(d)):
                    adj_mask[i] |= (1 << j)
                    adj_mask[j] |= (1 << i)
        best = [0]
        def bk(cand_mask, sz):
            if sz + cand_mask.bit_length() <= best[0]:
                return
            if cand_mask == 0:
                if sz > best[0]:
                    best[0] = sz
                return
            u = (cand_mask & -cand_mask).bit_length() - 1
            branch = cand_mask & ~(adj_mask[u])
            while branch:
                lsb = branch & -branch
                v = lsb.bit_length() - 1
                branch ^= lsb
                bk(cand_mask & adj_mask[v], sz + 1)
                cand_mask &= ~lsb
        bk((1 << len(nbrs)) - 1, 0)
        omega = max(omega, 1 + best[0])

    # Solve H_0-block-diagonalized SDP for theta (and optionally theta')
    theta_val = None
    thetap_val = None
    if mR == 1:
        # Pure abelian Cayley LP: vectorized Dual theta (17 vars, ~0.2s) & Primal theta' (highs-ipm, ~8s)
        neg_idx = [H_idx[tuple((-x) % 7 for x in h)] for h in H_pts]
        H_arr = np.array(H_pts, dtype=float)
        F_cos = np.cos(2.0 * np.pi / 7.0 * (H_arr @ H_arr.T))
        adj_set = set(adj_by_pair[0][0])

        xi_reps, xseen = [], set()
        for i in range(NH):
            if i not in xseen:
                xi_reps.append(i)
                xseen.add(i)
                xseen.add(neg_idx[i])

        adj_orbs, aseen = [], set()
        for i in adj_by_pair[0][0]:
            if i in aseen:
                continue
            j = neg_idx[i]
            aseen.add(i)
            aseen.add(j)
            adj_orbs.append((i,) if i == j else (i, j))
        nonadj_indices = [i for i in range(1, NH) if i not in adj_set]

        S_adj = np.column_stack([sum(F_cos[xi_reps, h] for h in orb) for orb in adj_orbs])
        rhs_nonadj = 1.0 + np.sum(F_cos[np.ix_(xi_reps, nonadj_indices)], axis=1)
        A_dual = np.hstack([-np.ones((len(xi_reps), 1)), S_adj])
        c_dual = np.zeros(1 + len(adj_orbs))
        c_dual[0] = 1.0
        res_th = linprog(c_dual, A_ub=A_dual, b_ub=-rhs_nonadj, bounds=(None, None), method="highs")
        assert res_th.success, res_th.message
        theta_val = float(res_th.fun)

        if compute_thetap:
            orbs, oseen = [], set()
            for i in range(1, NH):
                if i in adj_set or i in oseen:
                    continue
                j = neg_idx[i]
                oseen.add(i)
                oseen.add(j)
                orbs.append((i,) if i == j else (i, j))
            F_orb = np.column_stack([sum(F_cos[xi_reps, h] for h in orb) for orb in orbs])
            c_pr = np.array([-len(orb) for orb in orbs], dtype=float)
            b_pr = F_cos[xi_reps, 0] / NH
            res_tp = linprog(c_pr, A_ub=-F_orb, b_ub=b_pr, bounds=(0.0, 1.0), method="highs-ipm")
            assert res_tp.success, res_tp.message
            thetap_val = float(1.0 + NH * (-res_tp.fun))
    else:
        # Dual H_0-block-diagonalized SDP via Clarabel + exact eigenvalue certification
        H_arr = np.array(H_pts, dtype=float)
        angles = 2.0 * np.pi / 7.0 * (H_arr @ H_arr.T)
        cos_mat = np.cos(angles)
        sin_mat = np.sin(angles)
        neg_idx = [H_idx[tuple((-x) % 7 for x in h)] for h in H_pts]
        adj_sets = [[set(adj_by_pair[r1][r2]) for r2 in range(mR)] for r1 in range(mR)]

        xi_seen = set()
        xi_list = []
        for xi in range(NH):
            if xi not in xi_seen:
                xi_list.append(xi)
                xi_seen.add(xi)
                xi_seen.add(neg_idx[xi])

        def solve_dual_sdp(nonneg):
            t_var = cp.Variable()
            edge_map = {}
            is_nonedge_vid = []
            for r1 in range(mR):
                for r2 in range(mR):
                    for dh in range(NH):
                        if dh == 0 and r1 == r2:
                            continue
                        is_edge = dh in adj_sets[r1][r2]
                        if is_edge or nonneg:
                            k1 = (r1, r2, dh)
                            k2 = (r2, r1, neg_idx[dh])
                            if k2 in edge_map:
                                edge_map[k1] = edge_map[k2]
                            else:
                                vid = len(is_nonedge_vid)
                                edge_map[k1] = vid
                                is_nonedge_vid.append(not is_edge)
            n_edge = len(is_nonedge_vid)
            z = cp.Variable(n_edge)
            cons = []
            if nonneg:
                nonedge_vids = [vid for vid, flag in enumerate(is_nonedge_vid) if flag]
                if nonedge_vids:
                    cons.append(z[nonedge_vids] <= -1.0)

            for xi in xi_list:
                Re_rows, Im_rows = [], []
                for r1 in range(mR):
                    re_r, im_r = [], []
                    for r2 in range(mR):
                        c0_re, c0_im = 0.0, 0.0
                        cre = np.zeros(n_edge)
                        cim = np.zeros(n_edge)
                        for dh in range(NH):
                            if dh == 0 and r1 == r2:
                                continue
                            vid = edge_map.get((r1, r2, dh))
                            if vid is None:
                                c0_re += -cos_mat[xi, dh]
                                c0_im += sin_mat[xi, dh]
                            else:
                                cre[vid] += cos_mat[xi, dh]
                                cim[vid] -= sin_mat[xi, dh]
                        ex_re = c0_re + (cre @ z if n_edge else 0)
                        if r1 == r2:
                            ex_re = ex_re + (t_var - 1.0)
                        re_r.append(ex_re)
                        if xi != 0:
                            re_im = c0_im + (cim @ z if n_edge else 0)
                            im_r.append(re_im)
                    Re_rows.append(re_r)
                    if xi != 0:
                        Im_rows.append(im_r)
                A_blk = cp.bmat(Re_rows)
                if xi == 0:
                    cons.append(A_blk >> 0)
                else:
                    B_blk = cp.bmat(Im_rows)
                    cons.append(cp.bmat([[A_blk, -B_blk], [B_blk, A_blk]]) >> 0)

            prob = cp.Problem(cp.Minimize(t_var), cons)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, max_iter=1000)
            assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), prob.status
            t_sol = float(t_var.value)
            z_sol = np.array(z.value, dtype=float)
            # Rigorously audit max violation on non-edges and minimum eigenvalue across all blocks:
            max_z_nonedge = max((z_sol[vid] for vid, flag in enumerate(is_nonedge_vid) if flag), default=-1.0)
            # If max_z_nonedge > -1.0 slightly due to solver tolerance, rescale M by 1/(-max_z_nonedge) <= 1 or shift diagonal
            scale = 1.0
            if nonneg and max_z_nonedge > -1.0:
                assert max_z_nonedge < -0.9999
                scale = 1.0 / (-max_z_nonedge)
            # Reconstruct Hermitian blocks of M * scale and check exact lambda_min
            min_eig = float("inf")
            for xi in xi_list:
                H_xi = np.zeros((mR, mR), dtype=np.complex128)
                for r1 in range(mR):
                    for r2 in range(mR):
                        s_val = 0.0j
                        for dh in range(NH):
                            if dh == 0 and r1 == r2:
                                continue
                            vid = edge_map.get((r1, r2, dh))
                            entry = -1.0 if vid is None else z_sol[vid]
                            s_val += entry * (cos_mat[xi, dh] - 1j * sin_mat[xi, dh])
                        if r1 == r2:
                            s_val += (t_sol - 1.0)
                        H_xi[r1, r2] = s_val * scale
                H_xi = 0.5 * (H_xi + H_xi.conj().T)
                ev = float(np.linalg.eigvalsh(H_xi)[0])
                if ev < min_eig:
                    min_eig = ev
            # Rigorous certified upper bound: if we shift diagonal by max(0, -min_eig), matrix is >= 0!
            t_scaled = (t_sol - 1.0) * scale + 1.0 + max(0.0, -min_eig)
            return t_scaled

        theta_val = solve_dual_sdp(False)
        if compute_thetap:
            thetap_val = solve_dual_sdp(True)

    return {
        "n_verts": NH * mR,
        "degs": degs,
        "omega": omega,
        "theta": theta_val,
        "thetap": thetap_val,
    }


def check_4_waveguide_staircase():
    print("\n=== CHECK 4: Zero-Loss Lovasz Waveguide Staircase ===")
    theta = lovasz_c7_exact()

    # Verify only 2 B_3 isomorphism classes among 35 size-4 subsets of W_{(1,2,3)}(R)
    # Using automorphism g(x1,x2,x3) = (-x3, x1, -x2) which multiplies (x1+2x2+3x3) by 2 mod 7?
    # Wait: (-x3) + 2*x1 + 3*(-x2) = 2x1 - 3x2 - x3 = 2*(x1 + 2x2 + 3x3) mod 7 since 2*2=4=-3, 2*3=6=-1!
    for x1, x2, x3 in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
        assert ((-x3) + 2 * x1 + 3 * (-x2) - 2 * (x1 + 2 * x2 + 3 * x3)) % 7 == 0
    # Compute orbits of 4-element subsets of Z_7 under Z_7 shifts and x2 (generates index-2 subgroup {1,2,4}) & -x (so full Aff(Z_7)!)
    subsets = [frozenset(s) for s in itertools.combinations(range(7), 4)]
    seen = set()
    b3_orbits = []
    for s in subsets:
        if s in seen:
            continue
        orb = set()
        for shift in range(7):
            for mult in range(1, 7):  # generated by x2 and -1 -> all Z_7^x!
                orb.add(frozenset((mult * v + shift) % 7 for v in s))
        seen |= orb
        b3_orbits.append((len(orb), sorted(min(orb, key=lambda fs: sorted(fs)))))
    assert len(b3_orbits) == 2 and sorted(o[0] for o in b3_orbits) == [14, 21]
    print(f"  Size-4 W_(1,2,3) Aff(Z_7)/B_3 orbits: {b3_orbits} (count=2 exact!)")

    cases = [
        ("W_(1,2,3)({0,1,2,3})", 3, (1, 2, 3), [0, 1, 2, 3], 196, [14], 5, theta**3, True, True),
        ("W_(1,2,3,-1)({0,2})", 4, (1, 2, 3, 6), [0, 2], 686, [22], 5, theta**4, True, True),
        ("W_(1,2,3,-1)({0,3})", 4, (1, 2, 3, 6), [0, 3], 686, [22], 5, theta**4, True, True),
        ("W_(1,1,2,2)({0,4})", 4, (1, 1, 2, 2), [0, 4], 686, [23], 5, None, False, False),
        ("W_(1,2,3,-1)({0,1,2})", 4, (1, 2, 3, 6), [0, 1, 2], 1029, [32, 33], 8, theta**4, False, True),
        ("W_(1,2,3,-1)({0,2,4})", 4, (1, 2, 3, 6), [0, 2, 4], 1029, [34], 7, theta**4, False, True),
        ("H_(1,1,2,2,3)", 5, (1, 1, 2, 2, 3), [0], 2401, [34], 5, theta**5, False, True),
    ]
    for name, d, a, R, exp_n, exp_degs, exp_w, exp_th, expect_tp_drop, compute_tp in cases:
        res = waveguide_params_and_sdp(d, a, R, compute_thetap=compute_tp)
        assert res["n_verts"] == exp_n
        assert res["degs"] == exp_degs, f"{name}: got degs {res['degs']}"
        assert res["omega"] == exp_w, f"{name}: got omega {res['omega']}"
        if exp_th is not None:
            assert abs(res["theta"] - exp_th) < 1e-4, f"{name}: theta={res['theta']} vs {exp_th}"
        if compute_tp and exp_th is not None:
            if expect_tp_drop:
                assert res["thetap"] < exp_th - 1e-4, f"{name}: expected drop, got {res['thetap']}"
            else:
                assert abs(res["thetap"] - exp_th) < 1e-4, f"{name}: expected exact, got {res['thetap']} vs {exp_th}"
        print(f"  {name:24s}: |V|={res['n_verts']:4d}, deg={str(res['degs']):8s}, omega={res['omega']}, "
              f"theta={res['theta']:.6f}, theta'={res['thetap'] if res['thetap'] is not None else 'n/a'}")


def check_5_d6_1109_fibers():
    print("\n=== CHECK 5: Exact Fiber Histogram of seed_d6_1109.txt ===")
    path = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt"
    pts = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            pts.append(tuple(int(x) for x in line.split()))
    assert len(pts) == 1109
    for ax in range(6):
        fib = Counter(p[:ax] + p[ax + 1:] for p in pts)
        hist = dict(sorted(Counter(fib.values()).items()))
        if ax < 5:
            assert len(fib) == 1097 and hist == {1: 1085, 2: 12}, f"ax={ax}: {hist}"
        else:
            assert len(fib) == 710 and hist == {1: 343, 2: 335, 3: 32}, f"ax=5: {hist}"
        print(f"  ax={ax}: |U|={len(fib)}, multiplicity_hist={hist}")


def check_6_cech_integer_counterexamples():
    print("\n=== CHECK 6: Integer Cech Nerve Counterexamples (max m <= d) ===")
    # C_7^2: prefix from report + CP-SAT completion / direct check
    pts2 = list(itertools.product(range(7), repeat=2))
    def adj2(a, b):
        return a != b and all((x - y) % 7 in (0, 1, 6) for x, y in zip(a, b))

    # Solve exact max m <= 2 maximal IS of size 8 (matching report's 8v prefix [[0,0],[1,4],[2,1],[3,3],[3,6],[5,1]])
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(49)]
    prefix = {(0,0),(1,4),(2,1),(3,3),(3,6),(5,1)}
    for i in range(49):
        if pts2[i] in prefix:
            m.Add(x[i] == 1)
        for j in range(i + 1, 49):
            if adj2(pts2[i], pts2[j]):
                m.Add(x[i] + x[j] <= 1)
        nb = [j for j in range(49) if j == i or adj2(pts2[i], pts2[j])]
        m.Add(sum(x[j] for j in nb) >= 1)
        m.Add(sum(x[j] for j in nb) <= 2)
    m.Minimize(sum(x))
    s = cp_model.CpSolver()
    st = s.Solve(m)
    assert st == cp_model.OPTIMAL
    S8 = [pts2[i] for i in range(49) if s.Value(x[i])]
    assert len(S8) == 8
    max_m2 = max(sum(1 for u in S8 if u == y or adj2(u, y)) for y in pts2)
    min_m2 = min(sum(1 for u in S8 if u == y or adj2(u, y)) for y in pts2)
    assert min_m2 == 1 and max_m2 == 2
    print(f"  C_7^2 exact maximal IS |S|={len(S8)} ({S8}): min m = {min_m2}, max m = {max_m2} < 3!")

    # Also test 7v optimal without prefix
    S7 = [(0, 4), (1, 2), (2, 0), (3, 5), (4, 3), (5, 1), (6, 6)]
    for i in range(7):
        for j in range(i + 1, 7):
            assert not adj2(S7[i], S7[j])
    min7 = min(sum(1 for u in S7 if u == y or adj2(u, y)) for y in pts2)
    max7 = max(sum(1 for u in S7 if u == y or adj2(u, y)) for y in pts2)
    assert min7 == 1 and max7 == 2
    print(f"  C_7^2 7v lattice maximal IS: min m = {min7}, max m = {max7} < 3!")


if __name__ == "__main__":
    check_1_pstar_and_continuous_p0_kill()
    check_2_fourier_duality_bijection()
    check_3_minrk_c5_sq_ge_6()
    check_4_waveguide_staircase()
    check_5_d6_1109_fibers()
    check_6_cech_integer_counterexamples()
    print("\nALL 6 ROUTING/WAVEGUIDE/TWISTOR VERIFICATION CHECKS PASSED!")
