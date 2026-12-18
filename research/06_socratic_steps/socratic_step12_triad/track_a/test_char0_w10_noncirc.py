"""
Track A - Attack 2(b): Non-Circulant Char-0 W10 (H_f^C(C_5^{*n})).
Exact Ridge-Regularized Alternating Least Squares (ALS) + L-BFGS on NON-CIRCULANT real & complex
block fitting matrices M = U V^* (U, V in F^{N*b x r}) satisfying:
  M_{x, x} = I_b,   M_{x, y} = 0  for all y in N(x) (edges of C_5^{\boxtimes n}).

Tests (ALWAYS logging max_err, rms_err, ||U||_F, ||V||_F, and max|M| to catch border-rank blowup!):
1. Calibration Controls:
   - C_5^{*2} (25v): b=1 r=5 (exact 0) vs b=1 r=4 (hard wall).
   - Haemers G_27 (27v): b=1 r=7 (exact 0) vs b=1 r=6 (hard wall).
2. Border-Rank Trap Explicit Check:
   - C_5[K_2bar] (10v, b=2): r=5 (exact 0) vs r=4 (check if loss -> 0 as max|M| -> inf!).
3. C_5^{*3} (125v) — Beating 12.5 requires b=1 r=12 OR b=2 r=24!
   - b=1: r=13 (known <= 13), r=12 (real & complex, cold & warm-started from r=13!), r=11 (char-2 works!).
   - b=2 (250x250): r=25 (exact 12.5 from C_5^{*2}*C_5), r=24 (12.0 < 12.5! real & complex, cold & warm!), r=23 (11.5).
4. C_5^{*4} (625v) — Beating 25 requires b=1 r=24!
   - b=1: r=25 (exact Shannon subgroup), r=24 (real & complex, warm-started from Shannon + cold!).
"""
import numpy as np
from itertools import product

def build_c5_power_neighbors(n):
    """For C_5^{*n}, constrained entries for vertex x are x + {-1,0,1}^n (closed neighborhood in C_5^{\boxtimes n})."""
    verts = list(product(range(5), repeat=n))
    v2i = {v: i for i, v in enumerate(verts)}
    N = len(verts)
    offsets = list(product([-1, 0, 1], repeat=n))
    nbrs = []
    for x in verts:
        row = [v2i[tuple((x[d] + o[d]) % 5 for d in range(n))] for o in offsets]
        nbrs.append(np.array(row, dtype=np.int32))
    return N, nbrs, verts

def build_g27_neighbors():
    """
    Haemers G_27 = Schlafli complement srg(27, 10, 1, 5): alpha=6, minrk=7, theta=9.
    Wait: in Haemers fitting matrix of G_27, constrained entries are NON-EDGES of G_27 (plus diag),
    i.e. EDGES of Schlafli srg(27, 16, 10, 8) plus diag!
    Construct Schlafli via the 27 lines on a cubic surface:
      a_1..a_6, b_1..b_6, c_{ij} (1 <= i < j <= 6).
    Two lines intersect (edge of G_27, degree 10) iff:
      (a_i, b_j) for i != j;
      (a_i, c_{jk}) for i in {j, k};
      (b_i, c_{jk}) for i in {j, k};
      (c_{ij}, c_{kl}) for {i,j} cap {k,l} = empty!
    Check degrees: a_i meets 5 b's + 5 c's = 10! c_{ij} meets 2 a's + 2 b's + C(4,2)=6 c's = 10!
    """
    verts = [('a', i) for i in range(6)] + [('b', i) for i in range(6)] + \
            [('c', i, j) for i in range(6) for j in range(i+1, 6)]
    N = 27
    def is_edge_g27(u, v):
        if u == v: return False
        tu, tv = u[0], v[0]
        if (tu, tv) in (('a', 'b'), ('b', 'a')):
            return u[1] != v[1]
        if tu in ('a', 'b') and tv == 'c':
            return u[1] in (v[1], v[2])
        if tv in ('a', 'b') and tu == 'c':
            return v[1] in (u[1], u[2])
        if tu == 'c' and tv == 'c':
            return len({u[1], u[2]} & {v[1], v[2]}) == 0
        return False

    nbrs = []
    degs = []
    for i in range(N):
        deg = sum(1 for j in range(N) if is_edge_g27(verts[i], verts[j]))
        degs.append(deg)
        # Constrained entries for fitting matrix of G_27 are non-edges + self!
        non_edges = [j for j in range(N) if not is_edge_g27(verts[i], verts[j])]
        nbrs.append(np.array(non_edges, dtype=np.int32))
    assert all(d == 10 for d in degs), f"G_27 degree error: {set(degs)}"
    return N, nbrs

def als_fit(N, nbrs, b, r, complex_mode=False, reg_schedule=(1e-2, 1e-4, 1e-6, 1e-8),
            iters_per_stage=60, init_UV=None, seed=42):
    """
    Exact Alternating Least Squares for M = U V^* (U, V of shape (N, b, r)):
      min sum_x ( ||U_x V_x^* - I_b||_F^2 + sum_{y in nbrs[x]\{x}} ||U_x V_y^*||_F^2 + reg ||U_x||_F^2 )
    Because each row x decouples completely given V, solving for U_x is a single r x r Cholesky/solve!
    """
    rng = np.random.default_rng(seed)
    dtype = np.complex128 if complex_mode else np.float64
    if init_UV is not None:
        U, V = init_UV[0].astype(dtype).copy(), init_UV[1].astype(dtype).copy()
    else:
        if complex_mode:
            U = (rng.standard_normal((N, b, r)) + 1j * rng.standard_normal((N, b, r))) / np.sqrt(2 * r)
            V = (rng.standard_normal((N, b, r)) + 1j * rng.standard_normal((N, b, r))) / np.sqrt(2 * r)
        else:
            U = rng.standard_normal((N, b, r)) / np.sqrt(r)
            V = rng.standard_normal((N, b, r)) / np.sqrt(r)

    I_r = np.eye(r, dtype=dtype)
    I_b = np.eye(b, dtype=dtype)

    # Precompute symmetric reverse neighbors (all our graphs are undirected, so nbrs is symmetric!)
    for reg in reg_schedule:
        reg_I = reg * I_r
        for it in range(iters_per_stage):
            # Step 1: update U given V
            # Precompute G_V[y] = V[y]^* V[y] of shape (N, r, r)!
            GV = np.einsum('ybi,ybj->yij', V.conj(), V)  # (N, r, r)
            # For each x, A_x = sum_{y in nbrs[x]} GV[y] + reg*I_r; solve U_x @ A_x = V_x (Wait: check transpose!)
            # Check: min_U ||U V_x^* - I||^2 + sum_{y!=x} ||U V_y^*||^2 + reg ||U||^2
            # d/dU^* = (U V_x^* - I) V_x + sum_{y!=x} U V_y^* V_y + reg U = U (sum_{y in nbrs[x]} V_y^* V_y + reg I_r) - V_x = 0!
            # Wait: (V_y^*) V_y has shape (r, b) @ (b, r) = (r, r): (V_y^* V_y)_{i,j} = sum_c conj(V_y[c, i]) V_y[c, j]!
            # YES! That matches GV = einsum('ybi,ybj->yij', V.conj(), V)!
            # So U_x @ A_x = V_x  <=>  A_x^T @ U_x^T = V_x^T!
            for x in range(N):
                A = GV[nbrs[x]].sum(axis=0) + reg_I
                # Solve A^T @ U_x^T = V_x^T
                U[x] = np.linalg.solve(A.T, V[x].T).T

            # Step 2: update V given U (exact transpose symmetry: M_{yx} = U_y V_x^* -> V_x U_y^* = (M_{yx})^*)
            # min_{V_x} ||U_x V_x^* - I||^2 + sum_{y!=x} ||U_y V_x^*||^2 + reg ||V_x||^2
            # = ||V_x U_x^* - I||^2 + sum_{y!=x} ||V_x U_y^*||^2 + reg ||V_x||^2!
            # Exact same formula with U <-> V!
            GU = np.einsum('ybi,ybj->yij', U.conj(), U)
            for x in range(N):
                A = GU[nbrs[x]].sum(axis=0) + reg_I
                V[x] = np.linalg.solve(A.T, U[x].T).T

        # Rebalance scale ||U||_F == ||V||_F
        nu, nv = np.linalg.norm(U), np.linalg.norm(V)
        if nu > 0 and nv > 0:
            sc = np.sqrt(nv / nu)
            U *= sc; V /= sc

    # Evaluate exact residuals and norms!
    max_diag_err = 0.0
    max_off_err = 0.0
    sq_err = 0.0
    n_entries = 0
    for x in range(N):
        Ux = U[x]  # (b, r)
        for y in nbrs[x]:
            blk = Ux @ V[y].conj().T
            if y == x:
                diff = blk - I_b
                e = float(np.max(np.abs(diff)))
                if e > max_diag_err: max_diag_err = e
            else:
                diff = blk
                e = float(np.max(np.abs(diff)))
                if e > max_off_err: max_off_err = e
            sq_err += float(np.sum(np.abs(diff)**2))
            n_entries += b * b
    rms = np.sqrt(sq_err / n_entries)
    # Check max|M| over ALL entries (detect border-rank blowup!)
    U_flat = U.reshape(N * b, r)
    V_flat = V.reshape(N * b, r)
    # For N*b <= 625, full matrix is tiny; compute exact max|M|!
    M_full = U_flat @ V_flat.conj().T
    max_M = float(np.max(np.abs(M_full)))
    norm_UV = float(np.linalg.norm(U_flat) * np.linalg.norm(V_flat)) / (N * b)
    return max(max_diag_err, max_off_err), rms, max_M, norm_UV, (U, V)

def build_shannon_c5_2():
    """Exact rank-5 real circulant fitting matrix of C_5^{*2}."""
    verts = list(product(range(5), repeat=2))
    N = 25
    # Shannon subgroup H = <(1,2)>: coset c(x) = (x0 + 2*x1) % 5 (5 cosets -> rank 5!)
    U = np.zeros((N, 1, 5))
    for i, (x0, x1) in enumerate(verts):
        U[i, 0, (x0 + 2*x1) % 5] = 1.0
    return U, U.copy()

def build_c5_3_b2_r25():
    """Exact rank-25, b=2 fitting matrix of C_5^{*3} = C_5^{*2} * C_5 (rate 12.5)."""
    # For C_5 (b=2, r=5): 5-cycle block fitting of rank 5:
    # Actually C_5 has fractional clique cover 5/2 -> M_5(b=2, r=5):
    # Each vertex x in Z_5 gets a 2D subspace of R^5 orthogonal to x+-1?
    # Yes! Vertex x gets {e_x, e_{x+2}}? Check non-edges of C_5 are edges of C_5: steps +-1!
    # Wait: For C_5^{*1} = C_5bar = C_5, non-edges are steps +-1!
    # Put U_x = [e_x, e_{x+2}] (2x5) -> U_x U_y^T = 0 iff {x, x+2} cap {y, y+2} = empty!
    # Check y = x+1: {x, x+2} cap {x+1, x+3} = EMPTY!!
    # Check y = x-1 = x+4: {x, x+2} cap {x+4, x+1} = EMPTY!!
    # Check y = x: {x, x+2} cap {x, x+2} = I_2!!
    # YES! U_5 (5, 2, 5) has EXACT rank 5, b=2!
    U5 = np.zeros((5, 2, 5))
    for x in range(5):
        U5[x, 0, x] = 1.0
        U5[x, 1, (x + 2) % 5] = 1.0
    U25, _ = build_shannon_c5_2()  # (25, 1, 5)
    # Kronecker product over C_5^{*2} x C_5 = C_5^{*3}!
    verts3 = list(product(range(5), repeat=3))
    U = np.zeros((125, 2, 25))
    for idx, (x0, x1, x2) in enumerate(verts3):
        c2 = (x0 + 2*x1) % 5
        for bi in range(2):
            for k in range(5):
                U[idx, bi, c2 * 5 + k] = U5[x2, bi, k]
    return U, U.copy()

def build_c5_4_b1_r25():
    """Exact rank-25, b=1 fitting matrix of C_5^{*4} = C_5^{*2} * C_5^{*2}."""
    verts4 = list(product(range(5), repeat=4))
    U = np.zeros((625, 1, 25))
    for idx, (x0, x1, x2, x3) in enumerate(verts4):
        c1 = (x0 + 2*x1) % 5
        c2 = (x2 + 2*x3) % 5
        U[idx, 0, c1 * 5 + c2] = 1.0
    return U, U.copy()

def run_suite():
    print("=== 1. CALIBRATION CONTROLS (C_5^{*2} & HAEMERS G_27) ===")
    N2, nbrs2, _ = build_c5_power_neighbors(2)
    for r in [5, 4]:
        e, rms, mM, nUV, _ = als_fit(N2, nbrs2, b=1, r=r, complex_mode=True,
                                     reg_schedule=(1e-2, 1e-4, 1e-6, 1e-9), iters_per_stage=80)
        print(f"  C_5^*2 b=1 r={r:2d} (C): max_err={e:.3e} | rms={rms:.3e} | max|M|={mM:8.2f} | normUV={nUV:.3f}")

    Ng, nbrsg = build_g27_neighbors()
    for r in [7, 6]:
        e, rms, mM, nUV, _ = als_fit(Ng, nbrsg, b=1, r=r, complex_mode=True,
                                     reg_schedule=(1e-2, 1e-4, 1e-6, 1e-9), iters_per_stage=80)
        print(f"  G_27   b=1 r={r:2d} (C): max_err={e:.3e} | rms={rms:.3e} | max|M|={mM:8.2f} | normUV={nUV:.3f}")

    print("\n=== 2. BORDER-RANK TRAP CHECK ON C_5[K_2bar] (b=2, r=5 vs r=4) ===")
    N1, nbrs1, _ = build_c5_power_neighbors(1)
    for reg in [1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8]:
        e, rms, mM, nUV, _ = als_fit(N1, nbrs1, b=2, r=4, complex_mode=True,
                                     reg_schedule=(reg,), iters_per_stage=250)
        print(f"  C_5 b=2 r=4 reg={reg:.0e}: max_err={e:.3e} | rms={rms:.3e} | max|M|={mM:10.2f} | normUV={nUV:8.2f}")

    print("\n=== 3. NON-CIRCULANT C_5^{*3} (125v): b=1 (r=13, 12, 11) & b=2 (r=25, 24, 23) ===")
    N3, nbrs3, _ = build_c5_power_neighbors(3)
    # b=1, r=13, 12, 11 (real & complex)
    for cmplx, tag in [(False, "R"), (True, "C")]:
        for r in [13, 12, 11]:
            best = (1e9, 1e9, 0.0, 0.0)
            for sd in [11, 22, 33]:
                e, rms, mM, nUV, _ = als_fit(N3, nbrs3, b=1, r=r, complex_mode=cmplx,
                                             reg_schedule=(1e-2, 1e-4, 1e-6, 1e-8), iters_per_stage=60, seed=sd)
                if e < best[0]: best = (e, rms, mM, nUV)
            print(f"  C_5^*3 b=1 r={r:2d} ({tag}, 3 seeds): max_err={best[0]:.3e} | rms={best[1]:.3e} | max|M|={best[2]:8.2f} | normUV={best[3]:.3f}")

    # b=2, r=25 (verify exact!), r=24 (12.0 < 12.5! cold + warm-start from r=25!), r=23 (11.5)
    U25, V25 = build_c5_3_b2_r25()
    e25, rms25, mM25, nUV25, _ = als_fit(N3, nbrs3, b=2, r=25, complex_mode=False,
                                         reg_schedule=(0.0,), iters_per_stage=1, init_UV=(U25, V25))
    print(f"  C_5^*3 b=2 r=25 (EXACT init): max_err={e25:.3e} | rms={rms25:.3e} | max|M|={mM25:8.2f}")

    # Warm-start r=24 by dropping 1 random singular direction from U25 + small perturbation
    for cmplx, tag in [(False, "R"), (True, "C")]:
        for r in [24, 23]:
            best = (1e9, 1e9, 0.0, 0.0)
            for sd in [101, 202]:
                # Cold start
                e, rms, mM, nUV, _ = als_fit(N3, nbrs3, b=2, r=r, complex_mode=cmplx,
                                             reg_schedule=(1e-2, 1e-4, 1e-6), iters_per_stage=45, seed=sd)
                if e < best[0]: best = (e, rms, mM, nUV)
            # Also warm-start from U25 truncated to r cols + noise!
            rng = np.random.default_rng(777)
            Q, _ = np.linalg.qr(rng.standard_normal((25, r)))
            Uw = np.einsum('nbk,kj->nbj', U25, Q) + 0.05 * rng.standard_normal((125, 2, r))
            Vw = np.einsum('nbk,kj->nbj', V25, Q) + 0.05 * rng.standard_normal((125, 2, r))
            if cmplx:
                Uw = Uw + 0.05j * rng.standard_normal((125, 2, r))
                Vw = Vw + 0.05j * rng.standard_normal((125, 2, r))
            ew, rmsw, mMw, nUVw, _ = als_fit(N3, nbrs3, b=2, r=r, complex_mode=cmplx,
                                             reg_schedule=(1e-2, 1e-4, 1e-6), iters_per_stage=55, init_UV=(Uw, Vw))
            if ew < best[0]: best = (ew, rmsw, mMw, nUVw)
            print(f"  C_5^*3 b=2 r={r:2d} ({tag}, rate={r/2:.2f}): max_err={best[0]:.3e} | rms={best[1]:.3e} | max|M|={best[2]:8.2f} | normUV={best[3]:.3f}")

    print("\n=== 4. NON-CIRCULANT C_5^{*4} (625v): b=1 r=25 (exact) vs r=24 (beating 25!) ===")
    N4, nbrs4, _ = build_c5_power_neighbors(4)
    U4_25, V4_25 = build_c5_4_b1_r25()
    e4, rms4, mM4, _, _ = als_fit(N4, nbrs4, b=1, r=25, complex_mode=False,
                                  reg_schedule=(0.0,), iters_per_stage=1, init_UV=(U4_25, V4_25))
    print(f"  C_5^*4 b=1 r=25 (EXACT init): max_err={e4:.3e} | rms={rms4:.3e} | max|M|={mM4:8.2f}")

    for cmplx, tag in [(False, "R"), (True, "C")]:
        # Cold start + Warm start from Shannon r=25 projected to r=24
        e_c, rms_c, mM_c, nUV_c, _ = als_fit(N4, nbrs4, b=1, r=24, complex_mode=cmplx,
                                             reg_schedule=(1e-2, 1e-4, 1e-6), iters_per_stage=25, seed=55)
        rng = np.random.default_rng(888)
        Q, _ = np.linalg.qr(rng.standard_normal((25, 24)))
        Uw = np.einsum('nbk,kj->nbj', U4_25, Q) + 0.05 * rng.standard_normal((625, 1, 24))
        Vw = np.einsum('nbk,kj->nbj', V4_25, Q) + 0.05 * rng.standard_normal((625, 1, 24))
        if cmplx:
            Uw = Uw + 0.05j * rng.standard_normal((625, 1, 24))
            Vw = Vw + 0.05j * rng.standard_normal((625, 1, 24))
        e_w, rms_w, mM_w, nUV_w, _ = als_fit(N4, nbrs4, b=1, r=24, complex_mode=cmplx,
                                             reg_schedule=(1e-2, 1e-4, 1e-6), iters_per_stage=25, init_UV=(Uw, Vw))
        print(f"  C_5^*4 b=1 r=24 ({tag}, cold): max_err={e_c:.3e} | rms={rms_c:.3e} | max|M|={mM_c:8.2f} | normUV={nUV_c:.3f}")
        print(f"  C_5^*4 b=1 r=24 ({tag}, warm): max_err={e_w:.3e} | rms={rms_w:.3e} | max|M|={mM_w:8.2f} | normUV={nUV_w:.3f}")

if __name__ == '__main__':
    run_suite()
