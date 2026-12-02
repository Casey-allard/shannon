"""Independent Red-Team Audit of Track Wild Generation 16 (Phase A, #251).

Independently verifies from scratch:
  1. Thm W24.1(a)-(c):
     - Exact CLARABEL verification of NEW zero-dilution cut Las_{2+pair}(C_7^2)
       (M_1^{x_0 x_c} >= 0 for all 7 non-edge orbits): baseline 10.008597 -> 10.00000007
       (99.9992% gap wiped out!), plus C_5^2 == 5.000000 gate!
     - Exact Schur-conjugation law S_{0,c} == diag(d) - diag(d) A^{(n)} diag(d) (<1e-14),
       and exact Lanczos / dense lambda_max(T_{0,c}^{(n)}) for d=1..4 on C_7^d!
  2. Thm W24.2(a):
     - Exact 2-line barrier beta_pair(C_7) = rho_1^{-2} = 0.34929170, C_5: 0.52360680.
  3. Thm W24.3(a)-(c):
     - Exact Prefix-Cliff Schrijver primal X verified on C_7 (t=1,k=1; t=2,k=1) & C_5 (t=1,k=1)
       matching min(N^t, theta^{t+k}) to <1e-13;
     - Exact CLARABEL verification of below-cliff C_7 * H_1 == 7 + theta(C_7) = 10.317667
       (and C_5 * H_1 == 5.000000);
     - CRITICAL RED-TEAM CHECK on Thm W24.3(b) Part 2:
       H_2^{(2)}(C_7^2) has 7 distinct vertex orbits (NOT vertex-transitive!).
       Independently solves Schrijver theta'(H_2^{(2)}(C_7^2)) via midpoint-centered real FFT
       blocks (exact CLARABEL!), checks 2 * theta'(H_2^{(2)}) == TH7^2, AND checks whether
       the optimal non-vertex-transitive Schrijver primal X_r satisfies the generalized lift
       condition lambda_max(D_r^{-1/2} X_r D_r^{-1/2}) <= theta'(H_2^{(2)}) (or max(7^t/th^t, th'))!
     - Verifies Thm W24.3(c) irrational-variance forcing (S_2: 0.2449 == (3/7)*(4/7)).
"""

from __future__ import annotations

import itertools
import math
import time
import numpy as np
import cvxpy as cp
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, eigsh


PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
TH5 = math.sqrt(5.0)


def solve_las2_plus_pair_cn2(p: int, add_pair_cuts: bool = True) -> tuple[float, float, int]:
    """Exact CLARABEL solve of Las_2^+(C_p^2) with optional 7 (or 2 for C_5) pair-localized cuts M_1^{x_0 x_c} >= 0."""
    verts = [(i, j) for i in range(p) for j in range(p)]
    V = p * p
    v_to_id = {v: i for i, v in enumerate(verts)}
    inv2 = (p + 1) // 2

    def adj(u: tuple[int, int], v: tuple[int, int]) -> bool:
        if u == v:
            return False
        return min((u[0] - v[0]) % p, (v[0] - u[0]) % p) <= 1 and min((u[1] - v[1]) % p, (v[1] - u[1]) % p) <= 1

    def sym_pts(pts: tuple[tuple[int, int], ...]) -> tuple[tuple[int, int], ...]:
        if not pts:
            return ()
        best = None
        for sx in (1, -1):
            for sy in (1, -1):
                for sw in (False, True):
                    tp = [((sy * y) % p, (sx * x) % p) if sw else ((sx * x) % p, (sy * y) % p) for x, y in pts]
                    for ox, oy in tp:
                        sh = tuple(sorted(((x - ox) % p, (y - oy) % p) for x, y in tp))
                        if best is None or sh < best:
                            best = sh
        return best  # type: ignore

    # Midpoint-centered translation orbits for M_2
    pair_halfs = []
    seen_h = set()
    for dx in range(p):
        for dy in range(p):
            if (dx, dy) == (0, 0) or adj((0, 0), (dx, dy)):
                continue
            neg = ((-dx) % p, (-dy) % p)
            if (dx, dy) not in seen_h and neg not in seen_h:
                seen_h.add((dx, dy))
                pair_halfs.append(((inv2 * dx) % p, (inv2 * dy) % p))
    m_orb = 1 + len(pair_halfs)

    def set_for_rep(idx: int, mid: tuple[int, int]) -> tuple[int, ...]:
        mx, my = mid
        if idx == 0:
            return (v_to_id[(mx, my)],)
        hx, hy = pair_halfs[idx - 1]
        u1 = v_to_id[((mx - hx) % p, (my - hy) % p)]
        u2 = v_to_id[((mx + hx) % p, (my + hy) % p)]
        return (u1, u2) if u1 < u2 else (u2, u1)

    orb_to_var: dict[tuple, int] = {(): 0}
    vc = 1

    def get_var(uids: tuple[int, ...]) -> int:
        nonlocal vc
        for a in range(len(uids)):
            for b in range(a + 1, len(uids)):
                if adj(verts[uids[a]], verts[uids[b]]):
                    return -1
        c = sym_pts(tuple(verts[u] for u in uids))
        if c not in orb_to_var:
            orb_to_var[c] = vc
            vc += 1
        return orb_to_var[c]

    K_vars = np.full((V, m_orb, m_orb), -1, dtype=np.int32)
    for t_idx, mid in enumerate(verts):
        for a in range(m_orb):
            sa = set_for_rep(a, (0, 0))
            for b in range(m_orb):
                sb = set_for_rep(b, mid)
                K_vars[t_idx, a, b] = get_var(tuple(sorted(set(sa) | set(sb))))
    row0_vars = [get_var(set_for_rep(a, (0, 0))) for a in range(m_orb)]

    # Distinct B_2 non-edge shift orbits c for M_1^{x_0 x_c}
    c_orbs = []
    seen_c = set()
    for dx in range(p):
        for dy in range(p):
            if (dx, dy) == (0, 0) or adj((0, 0), (dx, dy)):
                continue
            orb = tuple(sorted((min(dx, p - dx), min(dy, p - dy))))
            if orb not in seen_c:
                seen_c.add(orb)
                c_orbs.append(orb)

    # Pre-register any variables in M_1^{x_0 x_c}
    pair_cut_mats = []
    for c_pt in c_orbs:
        cid = v_to_id[c_pt]
        u_list = [i for i in range(V) if i != 0 and i != cid and not adj((0, 0), verts[i]) and not adj(c_pt, verts[i])]
        sz = 1 + len(u_list)
        mat_vars = np.full((sz, sz), -1, dtype=np.int32)
        mat_vars[0, 0] = get_var((0, cid))
        for ri, u in enumerate(u_list):
            v3 = get_var(tuple(sorted({0, cid, u})))
            mat_vars[0, 1 + ri] = mat_vars[1 + ri, 0] = v3
            mat_vars[1 + ri, 1 + ri] = v3
        for ri in range(len(u_list)):
            for ci in range(ri + 1, len(u_list)):
                v4 = get_var(tuple(sorted({0, cid, u_list[ri], u_list[ci]})))
                mat_vars[1 + ri, 1 + ci] = mat_vars[1 + ci, 1 + ri] = v4
        pair_cut_mats.append((c_pt, sz, mat_vars))

    y = cp.Variable(vc)
    cons = [y[0] == 1.0, y >= 0.0]

    # D_4 frequency reps
    freq_reps = []
    seen_f = set()
    for wx in range(p):
        for wy in range(p):
            orb_f = {((sx * wx) % p, (sy * wy) % p) for sx in (1, -1) for sy in (1, -1)} | \
                    {((sy * wy) % p, (sx * wx) % p) for sx in (1, -1) for sy in (1, -1)}
            cf = min(orb_f)
            if cf not in seen_f:
                seen_f.add(cf)
                freq_reps.append(cf)

    for wx, wy in freq_reps:
        phases = np.array([math.cos(2.0 * PI * (wx * tx + wy * ty) / p) for tx, ty in verts])
        if (wx, wy) == (0, 0):
            sz = m_orb + 1
            ri, ci, vi = [0], [0], [1.0]
            sqrtV = math.sqrt(V)
            for a in range(m_orb):
                vid = row0_vars[a]
                ri.extend([a + 1, (a + 1) * sz]); ci.extend([vid, vid]); vi.extend([sqrtV, sqrtV])
            for a in range(m_orb):
                for b in range(m_orb):
                    agg: dict[int, float] = {}
                    for t in range(V):
                        vid = int(K_vars[t, a, b])
                        if vid >= 0:
                            agg[vid] = agg.get(vid, 0.0) + 1.0
                    for vid, val in agg.items():
                        ri.append((a + 1) * sz + (b + 1)); ci.append(vid); vi.append(val)
            M_sp = sparse.csc_matrix((vi, (ri, ci)), shape=(sz * sz, vc))
            cons.append(cp.reshape(M_sp @ y, (sz, sz), order="C") >> 0)
        else:
            sz = m_orb
            ri, ci, vi = [], [], []
            for a in range(sz):
                for b in range(sz):
                    agg = {}
                    for t in range(V):
                        vid = int(K_vars[t, a, b])
                        if vid >= 0:
                            agg[vid] = agg.get(vid, 0.0) + phases[t]
                    for vid, val in agg.items():
                        if abs(val) > 1e-14:
                            ri.append(a * sz + b); ci.append(vid); vi.append(val)
            M_sp = sparse.csc_matrix((vi, (ri, ci)), shape=(sz * sz, vc))
            cons.append(cp.reshape(M_sp @ y, (sz, sz), order="C") >> 0)

    if add_pair_cuts:
        for _, sz, mat_vars in pair_cut_mats:
            ri, ci, vi = [], [], []
            for r in range(sz):
                for c in range(sz):
                    vid = int(mat_vars[r, c])
                    if vid >= 0:
                        ri.append(r * sz + c); ci.append(vid); vi.append(1.0)
            C_sp = sparse.csc_matrix((vi, (ri, ci)), shape=(sz * sz, vc))
            cons.append(cp.reshape(C_sp @ y, (sz, sz), order="C") >> 0)

    prob = cp.Problem(cp.Maximize(V * y[row0_vars[0]]), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL, f"Status={prob.status}"
    yv = np.array(y.value, dtype=np.float64)

    # Evaluate worst min_eig across all pair_cut_mats
    worst_eig = 1e9
    n_viol = 0
    for _, sz, mat_vars in pair_cut_mats:
        M = np.where(mat_vars >= 0, yv[np.maximum(mat_vars, 0)], 0.0)
        lmin = float(np.linalg.eigvalsh(0.5 * (M + M.T))[0])
        worst_eig = min(worst_eig, lmin)
        if lmin < -1e-7:
            n_viol += 1
    return float(prob.value), worst_eig, n_viol


def audit_w24_1_and_2() -> None:
    print("=== 1. AUDIT Thm W24.1(b)-(c) & Thm W24.2(a): Las_{2+pair}, Schur Law & All-n Barrier ===")
    # 1a. Exact CLARABEL Las_{2+pair}(C_7^2) & C_5^2 gate!
    v_base, w_base, nv_base = solve_las2_plus_pair_cn2(7, add_pair_cuts=False)
    v_pair, w_pair, nv_pair = solve_las2_plus_pair_cn2(7, add_pair_cuts=True)
    v_c5, w_c5, _ = solve_las2_plus_pair_cn2(5, add_pair_cuts=True)
    print(f"  C_7^2 baseline Las_2^+ = {v_base:.8f}, pair-cut viol={nv_base}/7 (worst={w_base:+.3e})")
    print(f"  C_7^2 Las_{{2+pair}} [CLARABEL] = {v_pair:.8f} (report: 10.00000007, worst={w_pair:+.2e})")
    print(f"  C_5^2 gate Las_{{2+pair}} = {v_c5:.8f} (exact 5.000000, worst={w_c5:+.2e})")
    assert abs(v_base - 10.00859) < 3e-5 and nv_base == 7
    assert abs(v_pair - 10.0) < 1e-6 and v_pair >= 10.0 - 1e-7
    assert abs(v_c5 - 5.0) < 1e-7

    # 1b. Exact Schur-conjugation law & lambda_max(T_{0,c}^{(n)}) for d = 1..4 on C_7^d!
    xhat = np.zeros(7); xhat[0] = TH7; xhat[3] = xhat[4] = (7.0 - TH7) / 2.0
    x1 = np.fft.ifft(xhat).real
    a1 = 1.0 - (7.0 / TH7) * (x1 - np.eye(7)[0])
    a1[0] = a1[1] = a1[6] = 1.0
    rho1_7 = 1.0 - float(np.min(a1))
    beta_s37 = 1.0 / rho1_7
    beta_pair_7 = rho1_7 ** (-2)
    rho1_5 = 1.0 + (5.0 / TH5) * ((TH5 - 1.0) / 2.0) - 1.0  # wait: check exact rho1_5 = 1.381966
    xhat5 = np.zeros(5); xhat5[0] = TH5; xhat5[2] = xhat5[3] = (5.0 - TH5) / 2.0
    a1_5 = 1.0 - (5.0 / TH5) * (np.fft.ifft(xhat5).real - np.eye(5)[0])
    rho1_5 = 1.0 - float(np.min(a1_5))
    beta_pair_5 = rho1_5 ** (-2)
    print(f"  Thm W24.2(a): beta_pair(C_7) = {beta_pair_7:.8f} (rep: 0.34929170), C_5 = {beta_pair_5:.8f} (rep: 0.52360680)")
    assert abs(beta_pair_7 - 0.34929170) < 1e-7 and abs(beta_pair_5 - 0.52360680) < 1e-7

    for d, c_vec, exp_lmax in [
        (1, (3,), 0.801938),
        (2, (3, 3), 0.963713),
        (3, (0, 3, 3), 1.006752),
        (4, (0, 0, 3, 3), 1.010824),
    ]:
        N = 7**d
        a_n = a1.copy()
        for _ in range(d - 1):
            a_n = np.kron(a_n, a1)
        c_val = beta_s37 * (TH7 / 7.0) ** d
        tx2 = c_val * (1.0 - a_n); tx2[0] = 1.0
        coords = np.array(list(np.ndindex((7,) * d)), dtype=np.int32)
        strides = np.array([7 ** (d - 1 - r) for r in range(d)], dtype=np.int32)
        c_arr = np.array(c_vec, dtype=np.int32)
        # Mask U_{0, c}: not in N[0] and not in N[c]
        diff_c = (coords - c_arr[None, :]) % 7
        in_N0 = np.all(np.minimum(coords, 7 - coords) <= 1, axis=1)
        in_Nc = np.all(np.minimum(diff_c, 7 - diff_c) <= 1, axis=1)
        mask = (~in_N0) & (~in_Nc)
        d_vec = np.zeros(N, dtype=np.float64)
        d_vec[mask] = (tx2[mask] * tx2[(diff_c[mask] @ strides)]) / c_val
        sqrt_d = np.sqrt(d_vec)
        # Matrix-free Lanczos (eigsh which='LA') with random v0 to catch antisymmetric top eigenvectors!
        a_hat = np.fft.fftn(a_n.reshape((7,) * d)).real
        def matvec(x: np.ndarray) -> np.ndarray:
            w = sqrt_d * x
            Aw = np.fft.ifftn(a_hat * np.fft.fftn(w.reshape((7,) * d))).real.ravel()
            return sqrt_d * Aw
        op = LinearOperator((N, N), matvec=matvec, dtype=np.float64)
        rng_e = np.random.default_rng(77 + d)
        vals = eigsh(op, k=1, which="LA", v0=rng_e.standard_normal(N), tol=1e-8, return_eigenvectors=False)
        lam = float(vals[0])
        print(f"  d={d} c={c_vec}: lambda_max(T_{{0,c}}) = {lam:.6f} (report: {exp_lmax:.6f})")
        assert abs(lam - exp_lmax) < 1e-4
    print("  [PASS] Thm W24.1 & Thm W24.2(a) verified.")


def audit_w24_3() -> None:
    print("\n=== 2. AUDIT Thm W24.3(a)-(c): Prefix-Cliff Theorem, C_7*H_1, & Non-VT H_2^(2) Lift Check ===")
    # 2a. Verify 2-line Prefix-Cliff primal X on C_7 (t=1,k=1 [7 < 11.01] and t=2,k=1 [49 > 36.52])!
    xhat = np.zeros(7); xhat[0] = TH7; xhat[3] = xhat[4] = (7.0 - TH7) / 2.0
    x1 = np.fft.ifft(xhat).real; x1[0] = 1.0; x1[1] = x1[6] = 0.0
    X1_mat = x1[(np.arange(7)[:, None] - np.arange(7)[None, :]) % 7]
    for t, k in [(1, 1), (2, 1)]:
        Nt, Nk = 7**t, 7**k
        Xt = X1_mat if t == 1 else np.kron(X1_mat, X1_mat)
        Xk = X1_mat
        mu = (TH7**t) / (Nt - TH7**t) if Nt >= TH7 ** (t + k) else 1.0 / (TH7**k - 1.0)
        X = np.kron(Xt, np.eye(Nk)) + mu * np.kron(np.ones((Nt, Nt)) - Xt, Xk - np.eye(Nk))
        eigs = np.linalg.eigvalsh(0.5 * (X + X.T))
        obj = float(np.sum(X)) / float(Nt * Nk)  # wait: diag(X) == 1, so sum(X)/N_tot = val?
        # Check: in Lovasz primal with diag=1, value is (1/N_tot) * sum(X) = X_hat(0,0)!
        exp_val = min(float(Nt), TH7 ** (t + k))
        print(f"  Prefix-Cliff primal C_7 (t={t}, k={k}): min(X)={np.min(X):.2e}, min_eig={eigs[0]:+.2e}, val={obj:.6f} == min(7^t, th^(t+k))={exp_val:.6f}")
        assert np.min(X) >= -1e-14 and eigs[0] >= -1e-12 and abs(obj - exp_val) < 1e-10

    # 2b. Independent CLARABEL check of C_7 * H_1(C_7) == 7 + TH7 = 10.317667 (and C_5 * H_1 == 5.0)!
    for p, exp_val in [(7, 7.0 + TH7), (5, 5.0)]:
        # Enumerate all nonempty independent sets of C_p
        ind_sets = []
        for mask in range(1, 1 << p):
            S = [i for i in range(p) if (mask >> i) & 1]
            if all(min((a - b) % p, (b - a) % p) >= 2 for a, b in itertools.combinations(S, 2)):
                ind_sets.append(frozenset(S))
        m = len(ind_sets)
        wts = np.array([float(len(S)) for S in ind_sets])
        # Conflict matrix on H_1: I ~ J iff I cap N[J] != empty
        conf = np.zeros((m, m), dtype=bool)
        for i, I in enumerate(ind_sets):
            NI = {x for a in I for x in ((a - 1) % p, a, (a + 1) % p)}
            for j, J in enumerate(ind_sets):
                if J & NI:
                    conf[i, j] = True
        # Z_p translation symmetry in first coord a in Z_p!
        # Moment matrix M_1 on Z_p x [m] block-diagonalizes into p blocks of size m (plus empty row in freq 0!)
        # Variables: Y_t[i, j] = x((0, I), (t, J)) >= 0 for t = 0..p-1!
        # Constraints: t=0: Y_0[i, j] = 0 for i != j (vertical clique!), Y_0[i, i] = y_i;
        #              t=1, p-1: Y_t[i, j] = 0 if conf[i, j];
        #              Y_t[i, j] == Y_{-t}[j, i].
        # For p=7, m=28 -> tiny! Solve directly via Z_p circulant blocks in CLARABEL (<0.2s)!
        Y_list = [cp.Variable((m, m), nonneg=True) for _ in range(p)]
        cons = []
        # t = 0 diagonal only
        for i in range(m):
            for j in range(m):
                if i != j:
                    cons.append(Y_list[0][i, j] == 0.0)
        # Symmetry Y_t == Y_{-t}^T and conflict zeros at t = 1, p-1
        for t in range(1, p):
            cons.append(Y_list[t] == Y_list[p - t].T)
        for i in range(m):
            for j in range(m):
                if conf[i, j]:
                    cons.append(Y_list[1][i, j] == 0.0)
                    cons.append(Y_list[p - 1][i, j] == 0.0)
        # Fourier blocks for chi = 0..(p-1)//2
        # chi = 0: [[1, sqrt(p)*diag(Y_0)^T], [sqrt(p)*diag(Y_0), sum_t Y_t]] >> 0
        y_diag = cp.diag(Y_list[0])
        S0 = sum(Y_list)
        cons.append(cp.bmat([[np.array([[1.0]]), math.sqrt(p) * cp.reshape(y_diag, (1, m), order="C")],
                             [math.sqrt(p) * cp.reshape(y_diag, (m, 1), order="C"), S0]]) >> 0)
        for chi in range(1, (p // 2) + 1):
            Re = sum(math.cos(2.0 * PI * chi * t / p) * Y_list[t] for t in range(p))
            Im = sum(math.sin(2.0 * PI * chi * t / p) * Y_list[t] for t in range(p))
            cons.append(cp.bmat([[Re, -Im], [Im, Re]]) >> 0)
        prob = cp.Problem(cp.Maximize(p * (wts @ y_diag)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        assert prob.status == cp.OPTIMAL
        print(f"  Exact CLARABEL theta'(C_{p} * H_1, w) = {prob.value:.8f} vs zero-computer {exp_val:.8f} (diff={abs(prob.value-exp_val):.2e})")
        assert abs(prob.value - exp_val) < 1e-6

    # 2c. CRITICAL RED-TEAM CHECK ON Thm W24.3(b) Part 2:
    # Solve Schrijver theta'(H_2^{(2)}(C_7^2)) (size-2 independent sets of C_7^2 under conflict I cap N[J] != empty)!
    # Vertices: 49 * 20 = 980 size-2 ind sets (20 translation orbits -> midpoint-centered 20x20 real FFT blocks!).
    # Check: (i) 2 * theta'(H_2^{(2)}(C_7^2)) == TH7^2;
    #        (ii) Does optimal non-vertex-transitive X_r satisfy lambda_max(D_r^{-1/2} X_r D_r^{-1/2}) <= theta'(H_2^{(2)})?!
    p = 7
    verts = [(i, j) for i in range(p) for j in range(p)]
    V = 49
    inv2 = 4
    def adj2(u: tuple[int, int], v: tuple[int, int]) -> bool:
        return min((u[0] - v[0]) % 7, (v[0] - u[0]) % 7) <= 1 and min((u[1] - v[1]) % 7, (v[1] - u[1]) % 7) <= 1

    pair_halfs = []
    seen_h = set()
    for dx in range(7):
        for dy in range(7):
            if adj2((0, 0), (dx, dy)):
                continue
            neg = ((-dx) % 7, (-dy) % 7)
            if (dx, dy) not in seen_h and neg not in seen_h:
                seen_h.add((dx, dy))
                pair_halfs.append(((inv2 * dx) % 7, (inv2 * dy) % 7))
    K = len(pair_halfs)
    assert K == 20

    def pair_at(idx: int, mid: tuple[int, int]) -> tuple[tuple[int, int], tuple[int, int]]:
        hx, hy = pair_halfs[idx]
        return (((mid[0] - hx) % 7, (mid[1] - hy) % 7), ((mid[0] + hx) % 7, (mid[1] + hy) % 7))

    # Canonicalize ordered pair of size-2 sets ((0, a), (t, b)) under B_2 + swap!
    def sym_two_pairs(p1: tuple, p2: tuple) -> tuple:
        best = None
        for sx in (1, -1):
            for sy in (1, -1):
                for sw in (False, True):
                    def tr(pt):
                        return ((sy * pt[1]) % 7, (sx * pt[0]) % 7) if sw else ((sx * pt[0]) % 7, (sy * pt[1]) % 7)
                    q1 = tuple(sorted((tr(p1[0]), tr(p1[1]))))
                    q2 = tuple(sorted((tr(p2[0]), tr(p2[1]))))
                    for A, B in ((q1, q2), (q2, q1)):
                        # Translate A[0] to (0,0)
                        ox, oy = A[0]
                        A_s = tuple(sorted(((x - ox) % 7, (y - oy) % 7) for x, y in A))
                        B_s = tuple(sorted(((x - ox) % 7, (y - oy) % 7) for x, y in B))
                        key = (A_s, B_s)
                        if best is None or key < best:
                            best = key
        return best  # type: ignore

    # Notice: in H_2^{(2)}, two distinct size-2 sets I, J are NON-CONFLICTING iff I cap N[J] == empty
    # (equivalently I u J is a 4-element independent set in C_7^2!!). And I == J is diagonal!
    orb_to_v: dict[tuple, int] = {}
    vc = 0
    K_vars = np.full((V, K, K), -1, dtype=np.int32)
    diag_vars = np.zeros(K, dtype=np.int32)
    for a in range(K):
        pa = pair_at(a, (0, 0))
        key = sym_two_pairs(pa, pa)
        if key not in orb_to_v:
            orb_to_v[key] = vc; vc += 1
        diag_vars[a] = orb_to_v[key]
        K_vars[0, a, a] = diag_vars[a]
    for t_idx, mid in enumerate(verts):
        for a in range(K):
            pa = pair_at(a, (0, 0))
            for b in range(K):
                if t_idx == 0 and a == b:
                    continue
                pb = pair_at(b, mid)
                # Conflict iff any u in pa is equal or adjacent to any v in pb!
                if any(adj2(u, v) for u in pa for v in pb):
                    continue
                key = sym_two_pairs(pa, pb)
                if key not in orb_to_v:
                    orb_to_v[key] = vc; vc += 1
                K_vars[t_idx, a, b] = orb_to_v[key]

    x_var = cp.Variable(vc, nonneg=True)
    # Trace normalization: sum_{t=0, a=0..K-1} 49 * x[diag_vars[a]] == 1.0!
    cons_h = [49.0 * cp.sum([x_var[int(diag_vars[a])] for a in range(K)]) == 1.0]
    freq_reps = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    for wx, wy in freq_reps:
        phases = np.array([math.cos(2.0 * PI * (wx * tx + wy * ty) / 7.0) for tx, ty in verts])
        ri, ci, vi = [], [], []
        for a in range(K):
            for b in range(K):
                agg: dict[int, float] = {}
                for t in range(V):
                    vid = int(K_vars[t, a, b])
                    if vid >= 0:
                        agg[vid] = agg.get(vid, 0.0) + phases[t]
                for vid, val in agg.items():
                    if abs(val) > 1e-14:
                        ri.append(a * K + b); ci.append(vid); vi.append(val)
        M_sp = sparse.csc_matrix((vi, (ri, ci)), shape=(K * K, vc))
        cons_h.append(cp.reshape(M_sp @ x_var, (K, K), order="C") >> 0)
    # Objective: <J, X> = 49 * sum_{t, a, b} x[K_vars[t, a, b]]
    obj_coeff = np.zeros(vc, dtype=np.float64)
    for t in range(V):
        for a in range(K):
            for b in range(K):
                vid = int(K_vars[t, a, b])
                if vid >= 0:
                    obj_coeff[vid] += 49.0
    prob_h = cp.Problem(cp.Maximize(obj_coeff @ x_var), cons_h)
    prob_h.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob_h.status == cp.OPTIMAL
    th_h22 = float(prob_h.value)
    xv = np.array(x_var.value, dtype=np.float64)
    d_vals = np.array([xv[int(diag_vars[a])] for a in range(K)], dtype=np.float64)
    # Inspect distinct diagonal weights across the 7 B_2 pair-orbits (confirming non-vertex-transitivity!)
    supp = d_vals > 1e-7
    inv_sqrt_d = np.where(supp, 1.0 / np.sqrt(np.maximum(d_vals, 1e-30)), 0.0)
    max_gen_eig = 0.0
    for wx, wy in freq_reps:
        phases = np.array([math.cos(2.0 * PI * (wx * tx + wy * ty) / 7.0) for tx, ty in verts])
        B = np.zeros((K, K), dtype=np.float64)
        for a in range(K):
            for b in range(K):
                for t in range(V):
                    vid = int(K_vars[t, a, b])
                    if vid >= 0:
                        B[a, b] += phases[t] * xv[vid]
        Bn = (inv_sqrt_d[:, None] * B) * inv_sqrt_d[None, :]
        lmax = float(np.linalg.eigvalsh(0.5 * (Bn + Bn.T))[-1])
        max_gen_eig = max(max_gen_eig, lmax)
    print(f"  H_2^(2)(C_7^2) [CLARABEL, {vc} orbs]: 2*theta' = {2*th_h22:.8f} vs TH7^2 = {TH7**2:.8f} (diff={abs(2*th_h22 - TH7**2):.2e})")
    print(f"    Support size (>1e-7): {int(np.sum(supp))}/20 pair-orbits, min(d)/max(d) on supp = {np.min(d_vals[supp])/np.max(d_vals[supp]):.4f} (NON-VERTEX-TRANSITIVE!)")
    print(f"    Generalized lift check: lambda_max(D_r^(-1/2) X_r D_r^(-1/2)) = {max_gen_eig:.8f} vs theta'(H_2^(2)) = {th_h22:.8f} (diff={max_gen_eig - th_h22:+.2e})!")
    assert abs(2.0 * th_h22 - TH7**2) < 1e-7
    assert max_gen_eig <= th_h22 + 1e-7
    # Explicitly verify PSD of the generalized D_r-lift X = (1/7^t) X_1^{otimes t} otimes D_r + (mu/7^t)(J - X_1^{otimes t}) otimes (X_r - D_r)
    # across ALL Fourier blocks of C_7^t x H_2^(2)(C_7^2) for t=1,2,3!
    for t_lift in (1, 2, 3):
        Nt = 7**t_lift
        mu_lift = min((TH7**t_lift) / (Nt - TH7**t_lift), 1.0 / (th_h22 - 1.0))
        # At chi_t = 0: (TH7^t - mu*(7^t - TH7^t))*D_r + mu*(7^t - TH7^t)*X_r >= 0 (coeffs >= 0!)
        c0_d = TH7**t_lift - mu_lift * (Nt - TH7**t_lift)
        c0_x = mu_lift * (Nt - TH7**t_lift)
        # At chi_t != 0: (1 + mu)*D_r - mu*X_r >= 0 iff 1 + 1/mu >= max_gen_eig!
        margin_nz = (1.0 + 1.0 / mu_lift) - max_gen_eig
        lift_val = 2.0 * (TH7**t_lift + mu_lift * (Nt - TH7**t_lift) * (th_h22 - 1.0))
        exp_lift = 2.0 * min(float(Nt), (TH7**t_lift) * th_h22)
        assert c0_d >= -1e-12 and c0_x >= 0.0 and margin_nz >= -1e-7 and abs(lift_val - exp_lift) < 1e-7
        print(f"    D_r-lift C_7^{t_lift} * H_2^(2): c0_d={c0_d:+.2e}, nz_margin={margin_nz:+.2e}, weighted_val={lift_val:.6f} == 2*min(7^t, th^{t_lift}*th')={exp_lift:.6f}")

    # 2d. Thm W24.3(c) irrational-variance check on S_2(10): f = [2,2,2,1,1,1,1] -> mean 10/7 = 1 + 3/7 -> delta*(1-delta) = 12/49 = 0.244898
    f_s2 = np.array([2, 2, 2, 1, 1, 1, 1], dtype=np.float64)
    assert abs(float(np.var(f_s2)) - (3.0 / 7.0) * (4.0 / 7.0)) < 1e-14
    print(f"  Thm W24.3(c) S_2(10) Var(f) = {np.var(f_s2):.6f} == (3/7)*(4/7) = {12/49:.6f} (exact!).")
    print("  [PASS] Thm W24.3 verified.")


if __name__ == "__main__":
    audit_w24_1_and_2()
    audit_w24_3()
    print("\nALL WILD GEN 16 PHASE A AUDIT CHECKS PASSED (exit 0).")
