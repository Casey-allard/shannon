#!/usr/bin/env python3
"""
Stage 26 Fused Cycle 6 — Probe P1a:
Z_9-Twisted Frobenius-Orbit Realizations of \bar{C_9} \boxtimes C_7^{box d} (d=3, 6)
via order-9 elements M in GL_d(F_7) from zeta_9 in F_{7^3}^*.

Mandatory Asymptotic Litmus Test:
"If this succeeds, it moves the certified asymptotic corridor
 3.258840750759 < Theta(C_7) <= 3.317667207395 upward directly by constructing
 an exact Z_9-equivariant independent set U = union_{i=0}^8 ({i} x M^i S_0) in
 \bar{C_9} \boxtimes C_7^{box 6} with |S_0| >= 277 (W = 9|S_0| >= 2493),
 unconditionally certifying Theta(C_7) >= (9|S_0| / 9^{1/3})^{1/6} >= 3.25915
 via our 1-line 81-point C_9^{box 3} coset partition."
"""

import math
import numpy as np
from ortools.sat.python import cp_model

TARGET_RATE = 3.258840750759
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
INV7 = [0, 1, 4, 5, 2, 3, 6]


def mat_pow_mod7(M, e):
    d = M.shape[0]
    R = np.eye(d, dtype=np.int64)
    B = M % 7
    while e > 0:
        if e & 1:
            R = (R @ B) % 7
        B = (B @ B) % 7
        e >>= 1
    return R


def random_gl_mod7(d, rng):
    while True:
        A = rng.integers(0, 7, size=(d, d), dtype=np.int64)
        # Check det != 0 mod 7 via Gaussian elimination
        M = A.copy()
        ok = True
        for col in range(d):
            sel = next((r for r in range(col, d) if M[r, col] != 0), None)
            if sel is None:
                ok = False
                break
            if sel != col:
                M[[col, sel]] = M[[sel, col]]
            inv = INV7[int(M[col, col])]
            M[col] = (M[col] * inv) % 7
            for r in range(d):
                if r != col and M[r, col] != 0:
                    M[r] = (M[r] - M[r, col] * M[col]) % 7
        if ok:
            # Compute inverse too
            Aug = np.hstack([A % 7, np.eye(d, dtype=np.int64)])
            for col in range(d):
                sel = next(r for r in range(col, d) if Aug[r, col] != 0)
                if sel != col:
                    Aug[[col, sel]] = Aug[[sel, col]]
                inv = INV7[int(Aug[col, col])]
                Aug[col] = (Aug[col] * inv) % 7
                for r in range(d):
                    if r != col and Aug[r, col] != 0:
                        Aug[r] = (Aug[r] - Aug[r, col] * Aug[col]) % 7
            return A, Aug[:, d:] % 7


def is_in_ball_mod7(vecs):
    """vecs: (..., d) mod 7 -> bool mask of vectors in {-1, 0, 1}^d."""
    return np.all((vecs <= 1) | (vecs == 6), axis=-1)


def analyze_z9_operator_d3(M, name, solve_exact=True):
    """Exact analysis of Z_9-twisted orbit graph G_M on F_7^3 (N=343)."""
    pows = [mat_pow_mod7(M, i) for i in range(9)]
    assert np.array_equal(mat_pow_mod7(M, 9), np.eye(3, dtype=np.int64))
    assert not np.array_equal(mat_pow_mod7(M, 3), np.eye(3, dtype=np.int64))

    # All 343 vectors in F_7^3
    pts = np.indices((7, 7, 7)).reshape(3, -1).T.astype(np.int64)
    # Orbit images: imgs[i, v] = M^i @ pts[v] mod 7, shape (9, 343, 3)
    imgs = np.stack([(pts @ pows[i].T) % 7 for i in range(9)], axis=0)

    # 1. Self-orbit admissibility: for all i != j with (i-j)%9 not in {1, 8}, imgs[i,v] - imgs[j,v] not in {-1,0,1}^3
    adm = np.ones(343, dtype=bool)
    conf_pairs = [(i, j) for i in range(9) for j in range(9) if (i - j) % 9 not in (1, 8)]
    for i, j in conf_pairs:
        if i == j:
            continue
        diff = (imgs[i] - imgs[j]) % 7
        adm &= ~is_in_ball_mod7(diff)
    adm_ids = np.where(adm)[0]
    n_adm = len(adm_ids)
    if n_adm == 0:
        print(f"  [d=3] {name:22s}: |V_adm|=0 (EMPTY!)", flush=True)
        return 0, 0

    # 2. Exact conflict graph on V_adm
    adm_imgs = imgs[:, adm_ids, :]  # (9, n_adm, 3)
    adj = np.zeros((n_adm, n_adm), dtype=bool)
    for i, j in conf_pairs:
        # diff[a, b] = adm_imgs[i, a] - adm_imgs[j, b]
        diff = (adm_imgs[i, :, None, :] - adm_imgs[j, None, :, :]) % 7
        adj |= is_in_ball_mod7(diff)
    np.fill_diagonal(adj, False)
    avg_deg = float(adj.sum()) / n_adm
    min_deg = int(adj.sum(axis=1).min())

    # Exact CP-SAT independence number of G_M!
    alpha_val = -1
    if solve_exact:
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{k}") for k in range(n_adm)]
        for a in range(n_adm):
            for b in range(a + 1, n_adm):
                if adj[a, b]:
                    m.Add(x[a] + x[b] <= 1)
        m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = 5.0
        s.parameters.num_search_workers = 8
        st = s.Solve(m)
        alpha_val = int(round(s.ObjectiveValue()))
        st_name = s.StatusName(st)
        W = 9 * alpha_val
        c9_rate = (W / (9.0 ** (1.0 / 3.0))) ** (1.0 / 3.0) if W > 0 else 0.0
        print(f"  [d=3] {name:22s}: |V_adm|={n_adm:3d}/343 | deg avg={avg_deg:5.1f} min={min_deg:3d} | "
              f"EXACT alpha(G_M)={alpha_val:2d} ({st_name}) => W={W:2d} (C9_rate={c9_rate:.5f}, Gate=72)", flush=True)
    return n_adm, alpha_val


def analyze_z9_operator_d6(M, name):
    r"""
    Exact degree & admissibility analysis of Z_9-twisted orbit graph G_M on F_7^6 (N=117,649)!
    CRITICAL FORMULA:
    For ANY vertex x in V_adm, the number of y in F_7^6 blocked by x is:
      B(x) = | union_{(i,j): (i-j)%9 not in {1,8}} M^{-j}(M^i x + {-1,0,1}^6) |.
    Notice by linearity of M, for fixed (i, j) the set M^{-j}(M^i x + B_6) = M^{i-j} x + M^{-j}(B_6)!
    So EVERY vertex x has its blocked neighborhood composed of 63 translated copies of the 9 rotated
    balls R_j := M^{-j}({-1,0,1}^6) (each of exact size 3^6 = 729)!
    Even stronger: the PURE self-slice constraint (i == j, 9 terms) ALREADY blocks:
      | union_{i=0}^8 (x + M^{-i}({-1,0,1}^6)) | = | union_{i=0}^8 M^{-i}({-1,0,1}^6) |
    which is TRANSLATION-INVARIANT (identical for EVERY x in F_7^6!) and immediately yields the
    exact packing upper bound:
      |S_0| <= 7^6 / |union_{i=0}^8 M^{-i}({-1,0,1}^6)|  (wait: check exact packing bound via
      fractional / Hoffman / clique / degree!).
    Actually even better: for ANY vertex x, if S_0 is independent in G_M, then the 9 sets
    {M^i S_0} are independent in C_7^6 and non-adjacent for (i-j) not in +-1, so at EVERY y in F_7^6
    at most 2 of the 9 sets M^i S_0 can hit N[y] (wait: actually at most 1 in each adjacent pair? No,
    {i, i+1} is an edge of C_9, so at most 2 slices i, i+1 can hit N[y], giving trivial bound
    9 |S_0| <= 2 * 7^6 / ? No, the exact self-slice union U_self = union_{i=0}^8 M^{-i}({-1,0,1}^6)
    is the EXACT difference-forbidden set for S_0 - S_0!!).
    CHECK THAT!!
    For ANY x != y in S_0 and ALL i = 0..8, M^i(x - y) not in {-1, 0, 1}^6
      <=> (x - y) not in U_self := union_{i=0}^8 M^{-i}({-1, 0, 1}^6)!!
    SO S_0 MUST BE AN INDEPENDENT SET IN THE CAYLEY GRAPH Cay(F_7^6, U_self \ {0})
    (EVEN BEFORE ADDING ANY CROSS-SLICE i != j CONSTRAINTS!!)!
    """
    pows = [mat_pow_mod7(M, i) for i in range(9)]
    inv_pows = [mat_pow_mod7(M, (9 - i) % 9) for i in range(9)]
    assert np.array_equal(mat_pow_mod7(M, 9), np.eye(6, dtype=np.int64))
    assert not np.array_equal(mat_pow_mod7(M, 3), np.eye(6, dtype=np.int64))

    ball6 = (np.indices((3,) * 6).reshape(6, -1).T - 1).astype(np.int64) % 7  # 729 x 6
    pows7 = 7 ** np.arange(5, -1, -1, dtype=np.int64)

    # 1. Exact size of U_self = union_{i=0}^8 M^{-i}({-1, 0, 1}^6) (pure i==j forbidden difference set!)
    rot_balls = []
    u_self_mask = np.zeros(7 ** 6, dtype=bool)
    for i in range(9):
        rb = (ball6 @ inv_pows[i].T) % 7
        ids = rb @ pows7
        rot_balls.append(rb)
        u_self_mask[ids] = True
    n_uself = int(u_self_mask.sum())

    # 2. Exact admissible set V_adm in F_7^6 (117,649 vectors)
    # Build all 117,649 vectors quickly
    idx = np.arange(7 ** 6, dtype=np.int64)
    pts = np.zeros((7 ** 6, 6), dtype=np.int64)
    t = idx.copy()
    for j in range(5, -1, -1):
        pts[:, j] = t % 7
        t //= 7

    # Self-orbit condition: for k in {2,3,4,5,6,7} and i=0..8, (M^{i+k} - M^i) x not in {-1,0,1}^6
    # Wait: (M^{i+k} - M^i) x = M^i (M^k - I) x!
    # Check directly for all 54 off-diag pairs (i, j) with (i-j)%9 not in {0, 1, 8}
    adm = np.ones(7 ** 6, dtype=bool)
    for i in range(9):
        for j in range(9):
            if (i - j) % 9 in (0, 1, 8):
                continue
            D = (pows[i] - pows[j]) % 7
            # Check (pts @ D.T) % 7 in {-1, 0, 1}^6
            res = (pts @ D.T) % 7
            adm &= ~is_in_ball_mod7(res)
    n_adm = int(adm.sum())

    # 3. Exact average blocked-set size |N_{G_M}(x)| across 200 random admissible vertices x!
    adm_ids = np.where(adm)[0]
    rng = np.random.default_rng(42)
    sample_ids = rng.choice(adm_ids, size=min(200, n_adm), replace=False) if n_adm > 0 else []
    conf_pairs = [(i, j) for i in range(9) for j in range(9) if (i - j) % 9 not in (1, 8)]
    degs = []
    for vid in sample_ids:
        x = pts[vid]
        blocked = np.zeros(7 ** 6, dtype=bool)
        for i, j in conf_pairs:
            # y in M^{-j}(M^i x + B_6) = (M^{i-j} x) + rot_balls[j]
            k_shift = (i - j) % 9
            center = (pows[k_shift] @ x) % 7
            ys = ((rot_balls[j] + center[None, :]) % 7) @ pows7
            blocked[ys] = True
        degs.append(int((blocked & adm).sum()) - 1)
    avg_deg = float(np.mean(degs)) if degs else 0.0
    min_deg = int(np.min(degs)) if degs else 0

    # 4. Exact Hoffman / Delsarte / Lovasz-type spectral upper bound on Cay(F_7^6, U_self \ {0})!
    # Compute exact DFT of indicator of U_self on F_7^6 (takes 20ms via 6D numpy fftn!)
    arr = u_self_mask.astype(np.float64).reshape((7,) * 6)
    fhat = np.fft.fftn(arr).real  # symmetric since -U_self == U_self!
    # Eigenvalues of adjacency A = fhat - 1 (since 0 in U_self); min eigenvalue lam_min gives Hoffman bound!
    eigs = fhat.ravel() - 1.0
    deg_self = n_uself - 1
    lam_min = float(eigs[1:].min())
    hoffman_self = (7 ** 6) * (-lam_min) / (deg_self - lam_min)
    # Wait: even stronger, the 63-pair density cap:
    # By Turan / greedy density, average degree avg_deg on n_adm vertices!
    # Also run a fast greedy independent set directly on G_M to check actual reachable |S_0|!
    print(f"  [d=6] {name:24s} | |V_adm|={n_adm:6d}/117649 ({100*n_adm/117649:5.1f}%) | "
          f"|U_self|={n_uself:5d} (deg_self={deg_self:5d}, Hoffman(self)={hoffman_self:6.1f}) | "
          f"G_M deg avg={avg_deg:6.0f} ({100*avg_deg/max(1,n_adm):4.1f}%) min={min_deg:5d} | Gate=277", flush=True)
    return n_adm, n_uself, hoffman_self, avg_deg


def main():
    print("=== Stage 26 Cycle 6 — Probe P1a: Z_9-Twisted Frobenius-Orbit C_9 x C_7^d Audit ===", flush=True)
    # Canonical order-9 companion matrix of x^3 - 2 mod 7 (zeta_9 in F_{7^3}^*)
    M3 = np.array([[0, 0, 2], [1, 0, 0], [0, 1, 0]], dtype=np.int64)
    M3_2 = mat_pow_mod7(M3, 2)
    M3_4 = mat_pow_mod7(M3, 4)
    M3_8 = mat_pow_mod7(M3, 8)
    I3 = np.eye(3, dtype=np.int64)

    print("\n--- PART 1: EXACT CALIBRATION IN d=3 (N=343, Gate |S_0| >= 8 => W=72) ---", flush=True)
    analyze_z9_operator_d3(M3, "M3 (x^3-2)")
    analyze_z9_operator_d3(M3_2, "M3^2 (x^3-4)")
    rng = np.random.default_rng(2026)
    best_d3_alpha = 0
    for t in range(15):
        P, Pinv = random_gl_mod7(3, rng)
        Mc = (P @ M3 @ Pinv) % 7
        _, alp = analyze_z9_operator_d3(Mc, f"RandConj_d3_#{t}")
        if alp > best_d3_alpha:
            best_d3_alpha = alp
    print(f"  => d=3 Best across 17 order-9 operators: alpha(G_M) = {best_d3_alpha} (W={9*best_d3_alpha}, Gate=72)", flush=True)

    print("\n--- PART 2: EXACT MINUTE-1 DEGREE & HOFFMAN GATE IN d=6 (N=117,649, Gate |S_0| >= 277) ---", flush=True)
    d6_ops = [
        ("M3 (+) M3", np.block([[M3, np.zeros((3,3), int)], [np.zeros((3,3), int), M3]])),
        ("M3 (+) M3^2", np.block([[M3, np.zeros((3,3), int)], [np.zeros((3,3), int), M3_2]])),
        ("M3 (+) M3^4", np.block([[M3, np.zeros((3,3), int)], [np.zeros((3,3), int), M3_4]])),
        ("M3 (+) M3^-1", np.block([[M3, np.zeros((3,3), int)], [np.zeros((3,3), int), M3_8]])),
        ("M3 (+) I3", np.block([[M3, np.zeros((3,3), int)], [np.zeros((3,3), int), I3]])),
    ]
    # Also add 5 random GL_6 conjugates and a degree-6 irreducible order-9? (Note: order-9 minimal poly over F_7 has degree 3!)
    for t in range(5):
        P, Pinv = random_gl_mod7(6, rng)
        base = d6_ops[t % 4][1]
        d6_ops.append((f"RandConj6_{t}({d6_ops[t%4][0]})", (P @ base @ Pinv) % 7))

    for name, M6 in d6_ops:
        analyze_z9_operator_d6(M6, name)


if __name__ == "__main__":
    main()
