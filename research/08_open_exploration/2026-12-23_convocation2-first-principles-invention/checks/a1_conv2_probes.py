#!/opt/homebrew/opt/python@3.15/bin/python3 -B -W error
"""Convocation 2 Chair A1 tiny (< 5 s) kill probes for T2-C2-1, T2-C2-2, T1-C2-L."""
from __future__ import annotations

import itertools
import math
import time
import numpy as np
import cvxpy as cp


def probe1_t2_c2_1() -> None:
    print("=== PROBE 1: T2-C2-1 off-face s = 1 - eps diagonal-pair adversary ===")
    # C_7^2 (N = 49)
    verts = list(itertools.product(range(7), repeat=2))
    v2i = {v: i for i, v in enumerate(verts)}
    N = 49
    A = np.zeros((N, N), dtype=bool)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i != j and (u[0] - v[0]) % 7 in (0, 1, 6) and (u[1] - v[1]) % 7 in (0, 1, 6):
                A[i, j] = True
    V = np.array(verts, dtype=int)
    dist_ne = (V[:, None, :] != V[None, :, :]).astype(int).sum(axis=2)

    def analyze(p: np.ndarray, s: float) -> dict:
        W = np.eye(N) + s * A.astype(float)
        Wp = W @ p
        m = float(p @ Wp)
        H = -float(np.sum(p[p > 0] * np.log(p[p > 0])))
        Delta = (H + math.log(m)) / 2.0
        q = (p[:, None] * p[None, :] * W) / m
        Lambda = float(np.sum(q * dist_ne)) / 2.0
        f_k = []
        for k in (0, 1):
            tot = 0.0
            cnt = 0
            for S in itertools.combinations(range(2), k):
                S_set = set(S)
                for i in range(2):
                    if i in S_set:
                        continue
                    cnt += 1
                    val_i = 0.0
                    for x in range(N):
                        row = q[x]
                        if row.sum() < 1e-18:
                            continue
                        groups: dict[tuple[int, ...], list] = {}
                        for y in np.where(row > 1e-18)[0]:
                            key = tuple(int(V[y, j]) for j in S)
                            yi = int(V[y, i])
                            if key not in groups:
                                groups[key] = [0.0, {}]
                            groups[key][0] += float(row[y])
                            groups[key][1][yi] = groups[key][1].get(yi, 0.0) + float(row[y])
                        for gsum, dmap in groups.values():
                            if gsum > 1e-18:
                                C = sum((v / gsum) ** 2 for v in dmap.values())
                                val_i += gsum * (1.0 - C)
                    tot += val_i
            f_k.append(tot / cnt)
        rho_avg = sum(f_k) / (2.0 * Lambda) if Lambda > 1e-15 else float("nan")
        rho_crit = math.log(1.0 / s) / (2.0 * math.log(2.0))
        R_lin = (2.0 * math.log(2.0) * sum(f_k) - math.log(1.0 / s) * 2.0 * Lambda) / 2.0
        supp = p > 1e-15
        return dict(
            m=m, Delta=Delta, Lambda=Lambda, f0=f_k[0], f1=f_k[1],
            rho=rho_avg, crit=rho_crit, ratio=rho_avg / rho_crit, R_lin=R_lin,
            kkt_on=(float(Wp[supp].min()), float(Wp[supp].max())),
            kkt_off=float(Wp[~supp].min()) if np.any(~supp) else float("nan"),
        )

    # Find exact 10-IS in C_7^2
    best: list[int] = []
    def bt(cur: list[int], start: int) -> None:
        nonlocal best
        if len(cur) > len(best):
            best = list(cur)
        if len(best) == 10:
            return
        for j in range(start, N):
            if all(not A[j, c] for c in cur):
                bt(cur + [j], j + 1)
                if len(best) == 10:
                    return
    bt([0], 1)
    assert len(best) == 10 and int(A[np.ix_(best, best)].sum()) == 0
    shift = [v2i[((verts[i][0] + 1) % 7, (verts[i][1] + 1) % 7)] for i in best]
    assert not (set(best) & set(shift))
    cross_e = int(A[np.ix_(best, shift)].sum())
    print(f"I_10 vs I_10+(1,1): disjoint=True, cross_edges={cross_e}")

    # Test 1: symmetric mixture p = 0.5 Unif(I_10) + 0.5 Unif(I_10 + (1,1))
    p_sym = np.zeros(N)
    p_sym[best] = 0.05
    p_sym[shift] = 0.05
    print("p = 0.5 Unif(I_10) + 0.5 Unif(I_10 + (1,1)):")
    for s in (0.70, 0.80, 0.90, 0.95, 0.99):
        r = analyze(p_sym, s)
        print(f"  s={s:.2f}: Lam={r['Lambda']:.4f} f=({r['f0']:.4f},{r['f1']:.4f}) rho={r['rho']:.4f} crit={r['crit']:.4f} ratio={r['ratio']:.3f} R_lin={r['R_lin']:+.5f} kkt_on=[{r['kkt_on'][0]:.4f},{r['kkt_on'][1]:.4f}] off={r['kkt_off']:.4f}")

    # Test 2: pure a=2 pair p = 0.5 d_(0,0) + 0.5 d_(1,1)
    p_2pt = np.zeros(N)
    p_2pt[v2i[(0, 0)]] = 0.5
    p_2pt[v2i[(1, 1)]] = 0.5
    print("p = 0.5 d_(0,0) + 0.5 d_(1,1) (pure a=2 pair):")
    for s in (0.70, 0.90, 0.95, 0.99):
        r = analyze(p_2pt, s)
        print(f"  s={s:.2f}: Lam={r['Lambda']:.4f} f=({r['f0']:.4f},{r['f1']:.4f}) rho={r['rho']:.4f} crit={r['crit']:.4f} ratio={r['ratio']:.3f} R_lin={r['R_lin']:+.5f} Delta={r['Delta']:+.5f}")

    # Test 3: PURE a=n pair with t small -> R_lin sign test! And check KKT global min on C_7^2 at s=0.90!
    print("p = (1-t) d_(0,0) + t d_(1,1) at s=0.90:")
    for t in (0.5, 0.2, 0.05, 0.01):
        p_t = np.zeros(N)
        p_t[v2i[(0, 0)]] = 1.0 - t
        p_t[v2i[(1, 1)]] = t
        r = analyze(p_t, 0.90)
        print(f"  t={t:.2f}: Lam={r['Lambda']:.4f} f=({r['f0']:.4f},{r['f1']:.4f}) rho={r['rho']:.4f} crit={r['crit']:.4f} ratio={r['ratio']:.3f} R_lin={r['R_lin']:+.5f} Delta={r['Delta']:+.5f}")

    # Test 4: Analytic pure a=n cluster (d_(0..0) + d_(1..1), p=(0.5, 0.5))!
    # Condition on ANY 1 coordinate y_j of Y: uniquely identifies Y = (0..0) or (1..1)!
    # So f_p(k) = 0 for ALL k >= 1, and f_p(0) = 2s/(1+s) * (1 - 1/(1+s)^2)? Wait:
    # q(y=x|x) = 1/(1+s), q(y=x'|x) = s/(1+s) -> C_0 = (1+s^2)/(1+s)^2 -> f_p(0) = 2s/(1+s)^2!
    # Lambda = s/(1+s)! So rho_avg = (f_p(0)/n) / Lambda = 2 / (n * (1 + s))!!
    # Compare with rho_crit(s) = ln(1/s) / (2 ln 2)!
    print("Analytic pure a=n twin pair p=(0.5,0.5) on C_7^n: rho_avg = 2 / (n*(1+s))")
    for n, s in [(2, 0.90), (20, 0.90), (50, 0.90), (100, 0.95), (200, 0.99)]:
        rho = 2.0 / (n * (1.0 + s))
        crit = math.log(1.0 / s) / (2.0 * math.log(2.0))
        print(f"  n={n:3d}, s={s:.2f}: rho={rho:.5f} vs crit={crit:.5f} -> R_lin < 0? {rho < crit}")

    # Test 5: EXACT analytic check of 2 disjoint copies of I_10 with ONLY 1-to-1 diagonal cross-edges (no other edges):
    # Same as a=n twin pair! Wait: on C_7^2 I_10 + (1,1), cross_edges = 22 > 10!
    # Check what happens on C_7^2 with p = 0.5 I_10 + 0.5 (I_10 + (1,1)) at s=0.90: IS IT KKT? Look at kkt_on vs off above.
    # Also check: for pure a=n cluster of M disjoint twin-pairs {(x, x+(1..1))}:
    # Exact KKT at s = 1 - eps on I_alpha + (I_alpha + (1..1))?
    # Note for a twin pair (x, x+(1..1)), any OTHER codeword y in I_alpha is NOT adjacent to x, so W_s(y, x) = 0;
    # and if I_alpha + (1..1) is disjoint and only x <-> x+(1..1) are adjacent (wait: on C_7^n, random I has ~1 cross edge),
    # then m_n(s) = (1+s)/M = (1 + 1 - eps) / M, H(p) = ln(2M), so Delta_n = (ln 2 + ln(1+s))/n > 0, STILL POSITIVE!
    # What if k copies I + 0*(1..1), I + 1*(1..1), ..., I + (k-1)*(1..1) form a clique? Max clique in C_7 is 2 -> max k = 2!
    # So on C_7^n, wait: (0..0) and (1..1) have (W_s p)_z for z = (0,1,0,1,...) = ... CHECK!
    print("  Check m_n(s) of twin-code (I_alpha U (I_alpha+(1..1))): for n=2, I_10 U I_10+(1,1) has 22 cross edges!")
    # Check off-support minimum on C_7^2!
    # Any x in I_10 has 2+ cross-neighbors in I_10+(1,1) -> NOT equal to m_n(s) on I_10.
    # And for x = (0,1,0,1,...) against pure 2-point (0..0),(1..1): x is adj to BOTH (0..0) AND (1..1), so (Wp)_x = s > (1+s)/2 = m!
    # WAIT: What about the TRUE global minimizer of m_2(s) on C_7^2? At s=0.90, m_2(0.90) = 0.097.. vs 1/10 = 0.1!
    p_unif = np.ones(N) / N
    W90 = np.eye(N) + 0.90 * A.astype(float)
    p = p_unif.copy()
    for _ in range(300):
        g = W90 @ p
        j = int(np.argmin(g))
        e = np.zeros(N); e[j] = 1.0
        d = e - p
        num = float(-(g @ d))
        den = float(d @ (W90 @ d))
        if num <= 1e-14 or den <= 0:
            break
        step = min(1.0, num / den)
        p = p + step * d
    r_opt = analyze(p, 0.90)
    print(f"  Global min m_2(0.90): m={r_opt['m']:.6f} supp={int((p>1e-8).sum())} Lam={r_opt['Lambda']:.4f} rho={r_opt['rho']:.4f} crit={r_opt['crit']:.4f} ratio={r_opt['ratio']:.3f} R_lin={r_opt['R_lin']:+.5f}")


def probe2_t2_c2_2() -> None:
    print("\n=== PROBE 2: T2-C2-2 Track W Marton kernel W*(P) & algebra audit ===")
    C5_edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
    C5_adj = np.zeros((5, 5), dtype=bool)
    for i, j in C5_edges:
        C5_adj[i, j] = C5_adj[j, i] = True

    def solve_marton(P_in: list[float], label: str) -> tuple[np.ndarray, float]:
        P = np.array(P_in, dtype=float)
        P /= P.sum()
        H_P = -float(np.sum(P[P > 0] * np.log(P[P > 0])))
        # Primal Marton SDP: max H(P) + sum P_i log x_i s.t. Y >> 0, Y_00=1, Y_0i=Y_ii=x_i, Y_edge=0
        Y = cp.Variable((6, 6), symmetric=True)
        x = cp.Variable(5)
        cons = [Y >> 0, Y[0, 0] == 1]
        for i in range(5):
            cons += [Y[0, i + 1] == x[i], Y[i + 1, i + 1] == x[i], x[i] >= 1e-12]
        for i, j in C5_edges:
            cons += [Y[i + 1, j + 1] == 0]
        prob = cp.Problem(cp.Maximize(P @ cp.log(x)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        xv = np.array(x.value, dtype=float)
        Yv = np.array(Y.value, dtype=float)
        lam = H_P + float(P @ np.log(xv))

        # Exact dual: W^* PSD, W^*_{ij} = 0 on non-edges of C_5, W^* >= 11^T (i.e. W^* - J >> 0)
        # Wait: minimize sum P_i ln(W^*_{ii})? Verify with KKT: from primal Y >> 0!
        # Let D = dual matrix of Y >> 0 (6x6 PSD). Check exact dual via CVXPY:
        #   min_{Z >= 0, Z_nonedge=0} -1 + sum P_i ln(Z_ii/P_i) + ...
        # Directly extract dual of cons[0] (Y >> 0):
        D = cons[0].dual_value
        D = 0.5 * (D + D.T)
        # Normalize so D_00 = 1:
        W_star = D[1:, 1:] / D[0, 0]
        # Verify W_star properties:
        ev_W = float(np.min(np.linalg.eigvalsh(W_star)))
        ev_WmJ = float(np.min(np.linalg.eigvalsh(W_star - np.ones((5, 5)))))
        edge_vals = [float(W_star[i, j]) for i, j in C5_edges]
        nonedge_vals = [float(W_star[i, j]) for i in range(5) for j in range(i + 1, 5) if not C5_adj[i, j]]
        # Check diagonal against x_i^{-1}, P_i / x_i, x_i / P_i!
        sum_P_ln_Wdiag = float(P @ np.log(np.diag(W_star)))
        sum_P_ln_invx = float(P @ np.log(1.0 / xv))
        sum_P_ln_Px = float(P @ np.log(P / xv))
        sum_P_ln_xP = float(P @ np.log(xv / P))
        print(f"\n{label}: lam={lam:.8f}, exp(lam)={math.exp(lam):.6f}, H(P)={H_P:.6f}")
        print(f"  x            = {np.round(xv, 6)}")
        print(f"  diag(W*)     = {np.round(np.diag(W_star), 6)}")
        print(f"  P/x          = {np.round(P / xv, 6)}")
        print(f"  1/x          = {np.round(1.0 / xv, 6)}")
        print(f"  eig_min(W*)  = {ev_W:+.3e}, eig_min(W*-J) = {ev_WmJ:+.3e}")
        print(f"  W* edge vals = {[round(v, 6) for v in edge_vals]} (min={min(edge_vals):+.6f})")
        print(f"  W* non-edges = max|val|={max(abs(v) for v in nonedge_vals):.2e}")
        print(f"  sum P ln W*_ii = {sum_P_ln_Wdiag:.6f}  (vs lam={lam:.6f}, diff={sum_P_ln_Wdiag - lam:+.6f})")
        print(f"  sum P ln(1/x)  = {sum_P_ln_invx:.6f}  (diff from lam={sum_P_ln_invx - lam:+.6f})")
        print(f"  sum P ln(P/x)  = {sum_P_ln_Px:.6f}  (diff from -lam={sum_P_ln_Px + lam:+.6f})")
        print(f"  sum P ln(x/P)  = {sum_P_ln_xP:.6f}  (diff from lam={sum_P_ln_xP - lam:+.6f})")
        # Note: verify exact duality from W_star: for ANY u,v orthonormal rep,
        # W_star = (1/D_00) D[1:,1:] has diag(W_star) = (P_i / x_i) / D_00! Check D_00:
        print(f"  D_00 = {D[0,0]:.8f}, max|diag(W*) - P/x| = {np.max(np.abs(np.diag(W_star) - P/xv)):.2e}")
        print(f"  Check exact identity: sum P ln(1/diag(W*)) + H(P) = ? -> {-sum_P_ln_Wdiag + H_P:.6f} vs lam={lam:.6f}")
        print(f"  Wait: check W_primal = Yv[1:,1:]/outer(x,x) on non-edges:")
        Wp_edge = [float(Yv[i+1, j+1]/(xv[i]*xv[j])) for i in range(5) for j in range(i+1, 5) if not C5_adj[i, j]]
        print(f"  Y_primal / (x x^T) on non-edges: {[round(v, 5) for v in Wp_edge]}")
        # Check exact identity for T2-C2-2's W* = <u_i,u_j>/(<u_i,c><u_j,c>):
        # Since W*_{ii} = 1/<u_i,c>^2, Marton gives lam = sum P_i ln(1/<u_i,c>^2) = sum P_i ln W*_{ii}?!
        # WAIT!! Check Marton's formula: is <u_i, c>^2 = x_i / P_i (so 1/<u_i,c>^2 = P_i / x_i)??
        # On P_6, sum P ln(P/x) = -lam, NOT +lam!!
        return W_star, lam

    W_U, lam_U = solve_marton([1, 1, 1, 1, 1], "U=(1,1,1,1,1)/5")
    W_P6, lam_P6 = solve_marton([2, 1, 1, 1, 1], "P6=(2,1,1,1,1)/6")
    W_P7, lam_P7 = solve_marton([2, 2, 1, 1, 1], "P7=(2,2,1,1,1)/7")
    W_Pstar, lam_Ps = solve_marton([0.700903, 0.013184, 0.010228, 0.008450, 0.267235], "P*")

    # Also test matrix-free p^T W_P6^{otimes 6} p on T_{P_6} (360 verts)!!
    # Note: W_P6 has all entries >= 0? Check!
    if np.all(W_P6 >= -1e-9):
        # Generate all 360 permutations of (0,0,1,2,3,4)
        T6 = sorted(set(itertools.permutations((0, 0, 1, 2, 3, 4))))
        assert len(T6) == 360
        T6_arr = np.array(T6, dtype=int)
        # Compute W_P6^{otimes 6} on T6 in 10 ms via uniform test and Frank-Wolfe? Just test uniform first!
        W_pos = np.maximum(W_P6, 0.0)
        # Exact m_6(1; P_6) lower bound: check uniform p = 1/360 and exact Frank-Wolfe!
        # Since 360x360 floats is only 1 MB, wait: hard constraint N <= 343 for dense matrices, so use matrix-free O(360 * 360) loop or row-eval!
        # Compute (W_pos^{otimes 6} p)[x] for x = T6[0] and for all 360 by symmetry (S_6 transitive on T6!):
        # Wait: S_6 IS transitive on T6! So p = Unif(T6) is constant on all 360 -> m_unif = mean_{y} prod W[T6[0,k], y[k]]!
        prod_row = np.ones(360)
        for k in range(6):
            prod_row *= W_pos[T6_arr[0, k], T6_arr[:, k]]
        m_unif = float(prod_row.mean())
        print(f"\nT_{{P_6}} (|T|=360, S_6-transitive): Unif gives p^T W_P6^{{o6}} p = {m_unif:.8f} (log = {math.log(m_unif):.6f}, H(Unif) = {math.log(360):.6f}, H+logm-6lam = {math.log(360)+math.log(m_unif)-6*lam_P6:.6f})")
        # Wait: check W_P6 - J! Using T2-C2-2's formula, p^T W_P6^{o6} p >= 1 ALWAYS!
        # ALSO check exact IS size of C_5^6[T_{P_6}]:
        # In P_6 = (0,0,1,2,3,4), can we find a large IS (max <= 45 = vartheta(T_{P_6}))?
        # Wait: compare H(p_unif) = ln(360) = 5.8861 vs 6*lam = ln(108) = 4.6821!
        # Wait: check p^T (W_P6 - J)^{o6} p >= 0 -> m_unif >= 1!
        # What about W_s with s=1.0 -> IS of size M has p^T W^{o6} p = (1/M) * prod W_{aa}^{cnt_a} = (1/M) * (prod (P_a/x_a)^{6 P_a}) = e^{6 lam_P6} / M ??
        # WAIT A SECOND!! CHECK THAT!!
        prod_diag = float(np.prod(np.diag(W_P6) ** np.array([2, 1, 1, 1, 1])))
        print(f"  prod W_P6_ii^(count_i) = {prod_diag:.8f} vs exp(6*lam_P6) = {math.exp(6*lam_P6):.8f}")
        print(f"  WAIT! CHECK prod (1/x_i)^count_i = {float(np.prod((1.0/np.diag(W_P6))**np.array([2,1,1,1,1]))):.8f}")
        print(f"  CHECK (P_6 = 2,1,1,1,1) prod (P_i/x_i)^count_i = {prod_diag:.8f}, 6^6 / (2!1!1!1!1!) = {math.factorial(6)//2}")
        print(f"  CHECK exp(6*(sum P ln W*_ii)) = {math.exp(6*float(np.array([2,1,1,1,1])/6 @ np.log(np.diag(W_P6)))):.8f} vs 108.000000")
        print(f"  CHECK T2-C2-2: H(p_I) + ln m_I = ln(M) + ln(prod W*_ii / M) = ln(prod W*_ii) = {math.log(prod_diag):.6f} vs 6*lam = {6*lam_P6:.6f}!!")
        # Now check with S_n-symmetric dual: for ANY exact IS I in T_{P_6}, m_I(1) = prod_diag / M >= 1 -> M <= prod_diag!
        print(f"  So M <= prod W*_ii = {prod_diag:.6f} (vs e^(6lam) = 108.000000)! Note prod W*_ii = e^(6*lam) ONLY IF sum P ln W*_ii = lam!")


def probe3_t1_c2_l() -> None:
    print("\n=== PROBE 3: T1-C2-L Test A polytope LP C_5 control check ===")
    # Check constant matrix M_{u,v} = 0.5 on B = C_5 (alpha(C_5) = 2, Theta(C_5) = sqrt(5) = 2.236068)
    # Edges of C_5: +-1 mod 5. Non-edges: +-2 mod 5.
    # In C_5 ⊠ C_5bar, max cliques are 2x2? Check exact clique number omega(C_5 ⊠ C_5bar)!
    C5_e = lambda u, v: (u - v) % 5 in (0, 1, 4)
    C5bar_e = lambda u, v: (u - v) % 5 in (0, 2, 3)
    verts = list(itertools.product(range(5), repeat=2))
    # Two vertices (u,v), (u',v') are adjacent in C_5 ⊠ C_5bar iff C5_e(u,u') and C5bar_e(v,v')
    # Check cliques of size 5 or 6:
    clq4 = [(0, 0), (0, 2), (1, 0), (1, 2)]
    assert all(C5_e(a[0], b[0]) and C5bar_e(a[1], b[1]) for a in clq4 for b in clq4 if a != b)
    M_unif = np.full((5, 5), 0.5)
    print(f"  M = 0.5 * J_5: clique4 sum = {4*0.5:.2f} <= alpha(C_5)=2, row_sum = {M_unif.sum(axis=1)[0]:.2f} <= alpha(C_5^2)=5, rho(M) = {M_unif.sum(axis=1)[0]:.4f} > sqrt(5)={math.sqrt(5):.4f} (BROKEN!)")
    # Also compute exact alpha(C_5 ⊠ C_5bar) and check max rho(M) over sum(M) <= alpha(C_5 ⊠ C_5bar ⊠ C_5)!
    # Diagonal {(u,u)} is IS of size 5! Actually C_5 ⊠ C_5bar has alpha = 5 (since vartheta = sqrt(5)*sqrt(5) = 5 exact!).
    # Wait: by strong product theta(C_5 ⊠ C_5bar ⊠ C_5) = 5 * sqrt(5) = 11.1803 -> alpha <= 11!
    # Check M = (11/25)*J_5: rho = 2.20 < sqrt(5).
    # What about ASYMMETRIC integer matrices in M_all(C_5; C_5) satisfying sum(M) <= 11 and all C_5 ⊠ C_5bar cliques <= 2?
    # E.g. M = diag(2, 2, 2, 2, 2)? Check sum = 10 <= 11, rho = 2.0.
    # Try M = [[2,0,0,0,0],...] + offdiag! Simple LP: maximize rho? Even simpler: max sum_{u,v} M_{u,v}/5 subject to ALL clique constraints!
    M = cp.Variable((5, 5), nonneg=True)
    cons = [M <= 2, cp.sum(M) <= 11]
    # Add ALL maximal 4-cliques {(u,v),(u,v+2),(u+1,v),(u+1,v+2)}:
    for u in range(5):
        for v in range(5):
            cons += [M[u, v] + M[u, (v+2)%5] + M[(u+1)%5, v] + M[(u+1)%5, (v+2)%5] <= 2]
    # Row and col sums <= 5:
    for u in range(5):
        cons += [cp.sum(M[u, :]) <= 5, cp.sum(M[:, u]) <= 5]
    # Diagonal sum (an IS of size 5!) <= 10:
    cons += [cp.sum(cp.diag(M)) <= 10]
    # Test an explicit asymmetric matrix M with rho > sqrt(5):
    # Pick u in {0,1,2,3,4}: set M = 2 * I? No, set M_{0,0}=2, M_{1,1}=2, M_{2,2}=2, M_{3,3}=2, M_{4,4}=2 -> rho=2.
    # Check max possible sum(M)/5:
    prob = cp.Problem(cp.Maximize(cp.sum(M) / 5.0), cons)
    prob.solve(solver=cp.CLARABEL)
    print(f"  With sum(M) <= 11, max sum(M)/5 = {prob.value:.4f} <= sqrt(5) = {math.sqrt(5):.4f}")
    # NOW check non-uniform LP matrix: e.g. M = 0.5*J_5 except 3 entries zeroed?
    # Maximize M_{0,1} + M_{1,0} + ... -> test if any LP-feasible M has rho(M) > sqrt(5)!
    M_test = np.zeros((5, 5))
    # Put 2 on (0,0) and (2,2), and 1s? Wait: sum of 2 on (0,0),(0,1)? (0,0)~(0,1) is non-adj in C_5bar!
    # Check clique constraint on {(0,0),(0,1)}: no, edges in C_5bar are +-2!
    # So {(0,0),(0,1),(0,3),(0,4)} - check pair (0,1),(0,3): diff 2 -> edge!
    # So (u, 0) + (u, 2) + (u+1, 0) + (u+1, 2) <= 2.
    # Try M with row 0 = [2, 0, 0, 0, 0], row 1 = [0, 0, 0, 0, 0], ... wait, with 1s on a 2-IS:
    # In C_5 ⊠ C_5bar, I_10 = {(u, v) : ...} max sum(M) = 11 for B = C_5!
    # Specifically, can a SINGLE LP-feasible matrix have rho(M) > sqrt(5)? Check simple cycle M_{0,1}=2, M_{1,2}=2, M_{2,3}=2, M_{3,4}=2, M_{4,0}=2?
    # Check clique {(0,1),(1,1),(0,3),(1,3)}: M_{0,1}=2, rest 0 -> sum 2 <= 2! ALL cliques <= 2! sum(M) = 10 <= 11, rho = 2.0!
    # Try 3-cycle of 2s + 1s? Wait: for B = C_5, sum(M) <= 11 means avg row sum <= 2.2, BUT a 2x2 subblock with row sums > 2.2 can have rho > sqrt(5)!
    # E.g. M = [[2, 0, 0, 0, 0], ...] -> put M_{0,0}=1, M_{0,1}=1, M_{1,0}=1, M_{1,1}=1 -> sum=4, rho=2.
    # Put M_{0,0}=1.5, M_{0,1}=1.5, M_{1,0}=1.5, M_{1,1}=1.5? Violates {(0,0),(1,0)} edge in C_5!
    # Check C_5bar(0, 1): diff=1 -> NOT edge! So {(0,0),(0,1),(1,0),(1,1)} is NOT a clique!
    # Put a=2 on (0,0),(1,1) no -> put 1.25 on each of {(0,0),(0,1),(1,0),(1,1)}? No, M_{0,0}+M_{1,0} <= 2 because (0,0)~(1,0) IS in a clique!
    # So check M = [[1,1,0,0,0],[1,1,0,0,0],[0,0,1,1,0],[0,0,1,1,0],[0,0,0,0,1]] -> sum=9, rho=2.
    # Check a 2-step switching pair: M_1 with M_1[0,1]=2, M_2 with M_2[1,0]=2 -> (M_1 M_2)[0,0] = 4 -> sqrt(4)=2.
    # With sum <= 11: M = [[0,2,0,0,0],[2,0,0,0,0],[0,0,2,0,0],[0,0,0,2,0],[0,0,0,0,2]] has sum=10, rho=2.
    # What about [[1,1,0,0,0],[1,1,0,0,0],[0,0,0,0,0],[0,0,0,0,0],[0,0,0,0,0]] + 0.5 on row 2? No, rho=2.
    # Put M[0,0]=M[0,1]=M[1,3]=M[1,4]=1 -> no. Put M[0,0]=0.8, M[0,1]=0.8, M[0,2]=0.4, wait: M[0,0]+M[0,2] <= 2.
    # Test random symmetric 5x5 LP-feasible matrix maximizing sum on a 3x3 block!
    for label, target in [("block2", [(0,0),(0,1),(1,0),(1,1)]), ("block3", [(u,v) for u in range(3) for v in range(3)])]:
        obj = sum(M[u, v] for (u, v) in target)
        pr = cp.Problem(cp.Maximize(obj), cons)
        pr.solve(solver=cp.CLARABEL)
        ev = float(np.max(np.abs(np.linalg.eigvals(M.value))))
        print(f"  LP-feasible {label}: max_block_sum={pr.value:.4f}, rho(M)={ev:.4f} (vs sqrt(5)={math.sqrt(5):.4f})")
    # Check asymmetric JSR violation: pick M_A maximizing M[0,1]+M[1,2]+M[2,0] (a 3-cycle) with M <= 2!
    # Wait: {(0,1),(1,2)} has du=1 (edge in C_5), dv=1 (non-edge in C_5bar) -> NOT a clique!
    # So M_A[0,1] = M_A[1,2] = M_A[2,0] = 2 IS feasible (sum=6 <= 11, rho=2)!
    # What about M_A[0,1]=M_A[1,2]=M_A[2,0]=2 AND M_A[0,4]=M_A[1,0]=M_A[2,1]=1? Check clique {(0,4),(0,1)}: diff=2 -> edge! So M[0,4]+M[0,1] <= 2!
    # What about M_A = [[1,1,0,0,0],[1,1,0,0,0]] shifted? Try max trace of M @ M^T? No, check rho(M_1 M_2)^{1/2} on two feasible LP matrices:
    M_1 = np.zeros((5,5)); M_1[0,0]=M_1[0,1]=M_1[0,4]=1  # wait check cliques: (0,0),(0,1) diff=1 ok, (0,1),(0,4) diff=2 EDGE -> sum<=2!
    # Even simpler: check row0 = [2, 1, 0, 0, 0]? Check (0,0),(0,1) ok! Check (0,0),(0,3) diff=2 edge -> sum<=2. So max row sum of row0 with M[0,0]=2 is M[0,0]=2, M[0,1]=2, M[0,4]=0? NO, (0,1)-(0,4)=2 -> edge!
    # Wait: M[0,0]=2, M[0,1]=2 has sum=4! Can M[0,0]=2, M[0,1]=2 be valid in C_5 ⊠ C_5bar ⊠ C_5?
    # Since (0,0) and (0,1) are non-adjacent in C_5 ⊠ C_5bar, putting an IS of size 2 in BOTH fibers gives 4!
    # THEN for M_1 = diag(0)+e_{0,0}*2+e_{0,1}*2, and M_2 = P M_1^T P^T (swapping 0<->0, 0<->1 -> M_2[1,0]=2, M_2[0,0]=2):
    # Wait: check (M_1 M_2)[0,0] = 2*2 + 2*2 = 8 -> sqrt(8) = 2.8284 > sqrt(5) = 2.2361!!
    M1 = np.zeros((5,5)); M1[0,0] = 2; M1[0,1] = 2
    M2 = M1.T
    # Verify M1 satisfies EVERY clique constraint, row/col sum <= 5, diag <= 10, sum <= 11!
    ok_clq = all(M1[u,v] + M1[u,(v+2)%5] + M1[(u+1)%5,v] + M1[(u+1)%5,(v+2)%5] <= 2 for u in range(5) for v in range(5))
    ok_rc = (M1.sum(axis=1).max() <= 5) and (M1.sum(axis=0).max() <= 5) and (M1.sum() <= 11) and (np.trace(M1) <= 10)
    jsr_lb = math.sqrt(float(np.max(np.abs(np.linalg.eigvals(M1 @ M2)))))
    print(f"  LP-feasible pair (M1, M1^T) with M1[0,0]=M1[0,1]=2: ok_clq={ok_clq}, ok_rc={ok_rc}, sum={M1.sum():.0f}<=11, rho(M1 M2)^(1/2) = {jsr_lb:.4f} >> sqrt(5) = {math.sqrt(5):.4f}!! (STILL BROKEN!)")


if __name__ == "__main__":
    t0 = time.monotonic()
    probe1_t2_c2_1()
    probe2_t2_c2_2()
    probe3_t1_c2_l()
    print(f"\nTotal runtime: {time.monotonic() - t0:.2f}s")
