"""
Track A - Attack 2(b): Properly Calibrated L-BFGS Non-Circulant Char-0 W10 Probe.
Key fix vs ALS: Optimize exact objective
  L(U, V) = sum_{x} ( ||U_x V_x^* - I_b||_F^2 + sum_{y in nbrs[x]\{x}} ||U_x V_y^*||_F^2 ) + reg * (||U||_F^2 + ||V||_F^2)
via scipy L-BFGS-B with exact vectorized analytical gradient (NO shrinking to U=V=0!).
Mandatory calibration gate: MUST hit < 1e-10 on C_5^{*2} r=5 AND G_27 r=7 from COLD random starts!
Also tests explicit border-rank behavior on C_5[K_2bar] (b=2, r=4) as reg -> 0.
"""
import numpy as np
from scipy.optimize import minimize
from itertools import product

def build_c5_power_edges(n):
    verts = list(product(range(5), repeat=n))
    v2i = {v: i for i, v in enumerate(verts)}
    N = len(verts)
    offsets = list(product([-1, 0, 1], repeat=n))
    rows, cols = [], []
    for i, x in enumerate(verts):
        for o in offsets:
            j = v2i[tuple((x[d] + o[d]) % 5 for d in range(n))]
            rows.append(i); cols.append(j)
    return N, np.array(rows, dtype=np.int32), np.array(cols, dtype=np.int32)

def build_g27_edges():
    verts = [('a', i) for i in range(6)] + [('b', i) for i in range(6)] + \
            [('c', i, j) for i in range(6) for j in range(i+1, 6)]
    N = 27
    def is_edge(u, v):
        if u == v: return False
        tu, tv = u[0], v[0]
        if (tu, tv) in (('a','b'),('b','a')): return u[1] != v[1]
        if tu in ('a','b') and tv == 'c': return u[1] in (v[1], v[2])
        if tv in ('a','b') and tu == 'c': return v[1] in (u[1], u[2])
        if tu == 'c' and tv == 'c': return len({u[1], u[2]} & {v[1], v[2]}) == 0
        return False
    rows, cols = [], []
    for i in range(N):
        for j in range(N):
            if not is_edge(verts[i], verts[j]):
                rows.append(i); cols.append(j)
    return N, np.array(rows, dtype=np.int32), np.array(cols, dtype=np.int32)

def lbfgs_fit(N, rows, cols, b, r, complex_mode=False, reg=1e-6, maxiter=1200,
              init_UV=None, seed=42, symmetric=False):
    """
    Fast vectorized L-BFGS-B for M = U V^* on constrained pairs (rows, cols).
    If symmetric=True (indefinite symmetric M = U J U^T? Here general U V^*).
    """
    rng = np.random.default_rng(seed)
    is_diag = (rows == cols)
    n_pairs = len(rows)
    I_b = np.eye(b)

    sz = N * b * r
    if init_UV is not None:
        U0, V0 = init_UV
        if complex_mode:
            v0 = np.concatenate([U0.real.ravel(), U0.imag.ravel(), V0.real.ravel(), V0.imag.ravel()])
        else:
            v0 = np.concatenate([U0.real.ravel(), V0.real.ravel()])
    else:
        scale = 1.0 / np.sqrt(r)
        if complex_mode:
            v0 = rng.standard_normal(4 * sz) * (scale / np.sqrt(2))
        else:
            v0 = rng.standard_normal(2 * sz) * scale

    # Group pairs by row/col for fast scatter-add using np.add.at or sparse-like matrix multiply!
    # For b=1, M_vals = sum_k U[rows, k] * conj(V[cols, k]) -> super fast!
    # Even for b=2, einsum on (n_pairs, b, r) is tiny (125*27 = 3375 pairs)!
    def unpack(v):
        if complex_mode:
            U = (v[:sz] + 1j * v[sz:2*sz]).reshape(N, b, r)
            V = (v[2*sz:3*sz] + 1j * v[3*sz:]).reshape(N, b, r)
        else:
            U = v[:sz].reshape(N, b, r)
            V = v[sz:].reshape(N, b, r)
        return U, V

    # Precompute target tensor T of shape (n_pairs, b, b)
    T = np.zeros((n_pairs, b, b), dtype=np.complex128 if complex_mode else np.float64)
    T[is_diag] = I_b

    # Build sparse incidence CSR? No, since graph is regular/small, just use np.add.at!
    # Wait: for C_5^*4 (625*81 = 50,625 pairs, b=1, r=24), let's make b=1 ULTRA-FAST via matrix multiply
    # using dense adjacency mask? 625x625 is ONLY 0.4M floats — ONE BLAS matmul U @ V^* takes 0.2ms!!
    # YES!! For N*b <= 625, dense (N*b) x (N*b) BLAS matmul is 50x faster than np.add.at!!
    mask = np.zeros((N, N), dtype=bool)
    mask[rows, cols] = True
    mask_blk = np.kron(mask, np.ones((b, b), dtype=bool))
    target_full = np.eye(N * b, dtype=np.complex128 if complex_mode else np.float64)

    def loss_and_grad(v):
        U, V = unpack(v)
        Uf = U.reshape(N * b, r)
        Vf = V.reshape(N * b, r)
        M = Uf @ Vf.conj().T
        E = np.where(mask_blk, M - target_full, 0.0)
        loss = float(np.sum(np.abs(E)**2).real) + reg * float((np.sum(np.abs(Uf)**2) + np.sum(np.abs(Vf)**2)).real)
        # dL/dU^* = 2 E V + 2 reg U,  dL/dV^* = 2 E^* U + 2 reg V
        gU = 2.0 * (E @ Vf) + 2.0 * reg * Uf
        gV = 2.0 * (E.conj().T @ Uf) + 2.0 * reg * Vf
        if complex_mode:
            g = np.concatenate([gU.real.ravel(), gU.imag.ravel(), gV.real.ravel(), gV.imag.ravel()])
        else:
            g = np.concatenate([gU.real.ravel(), gV.real.ravel()])
        return loss, g

    res = minimize(loss_and_grad, v0, jac=True, method='L-BFGS-B',
                   options={'maxiter': maxiter, 'ftol': 1e-16, 'gtol': 1e-11, 'maxcor': 20})
    U, V = unpack(res.x)
    Uf = U.reshape(N * b, r); Vf = V.reshape(N * b, r)
    M = Uf @ Vf.conj().T
    E = np.where(mask_blk, M - target_full, 0.0)
    max_err = float(np.max(np.abs(E)))
    rms = float(np.sqrt(np.sum(np.abs(E)**2).real / np.sum(mask_blk)))
    max_M = float(np.max(np.abs(M)))
    norm_UV = float(np.linalg.norm(Uf) * np.linalg.norm(Vf)) / (N * b)
    return max_err, rms, max_M, norm_UV, (U, V)

def build_c5_3_b2_r25():
    U5 = np.zeros((5, 2, 5))
    for x in range(5):
        U5[x, 0, x] = 1.0
        U5[x, 1, (x + 2) % 5] = 1.0
    verts3 = list(product(range(5), repeat=3))
    U = np.zeros((125, 2, 25))
    for idx, (x0, x1, x2) in enumerate(verts3):
        c2 = (x0 + 2*x1) % 5
        U[idx, :, c2*5:(c2+1)*5] = U5[x2]
    return U, U.copy()

def build_c5_4_b1_r25():
    verts4 = list(product(range(5), repeat=4))
    U = np.zeros((625, 1, 25))
    for idx, (x0, x1, x2, x3) in enumerate(verts4):
        U[idx, 0, ((x0 + 2*x1) % 5) * 5 + ((x2 + 2*x3) % 5)] = 1.0
    return U, U.copy()

def run_calibrated_suite():
    print("=== 1. CALIBRATION CONTROLS (MUST PASS < 1e-10 FROM COLD RANDOM STARTS!) ===")
    N2, r2, c2 = build_c5_power_edges(2)
    for r in [5, 4]:
        for reg in [1e-6, 0.0]:
            e, rms, mM, nUV, _ = lbfgs_fit(N2, r2, c2, b=1, r=r, complex_mode=True, reg=reg, maxiter=1000, seed=11)
            print(f"  C_5^*2 b=1 r={r} (C, reg={reg:.0e}): max_err={e:.3e} | rms={rms:.3e} | max|M|={mM:9.2f} | normUV={nUV:.3f}")

    Ng, rg, cg = build_g27_edges()
    for r in [7, 6]:
        for reg in [1e-6, 0.0]:
            e, rms, mM, nUV, _ = lbfgs_fit(Ng, rg, cg, b=1, r=r, complex_mode=False, reg=reg, maxiter=1500, seed=12)
            print(f"  G_27   b=1 r={r} (R, reg={reg:.0e}): max_err={e:.3e} | rms={rms:.3e} | max|M|={mM:9.2f} | normUV={nUV:.3f}")

    print("\n=== 2. BORDER-RANK CHECK ON C_5[K_2bar] (b=2, r=5 vs r=4, reg -> 0) ===")
    N1, r1, c1 = build_c5_power_edges(1)
    for r in [5, 4]:
        for reg in [1e-2, 1e-4, 1e-6, 1e-9, 0.0]:
            if r == 5 and reg not in (1e-6, 0.0): continue
            e, rms, mM, nUV, _ = lbfgs_fit(N1, r1, c1, b=2, r=r, complex_mode=True, reg=reg, maxiter=2000, seed=21)
            print(f"  C_5 b=2 r={r} reg={reg:.0e}: max_err={e:.3e} | rms={rms:.3e} | max|M|={mM:11.2f} | normUV={nUV:9.2f}")

    print("\n=== 3. NON-CIRCULANT C_5^{*3} (125v): b=1 (r=13, 12, 11) & b=2 (r=24, 23) ===")
    N3, r3, c3 = build_c5_power_edges(3)
    for cmplx, tag in [(False, "R"), (True, "C")]:
        for r in [13, 12, 11]:
            for reg in [1e-5, 0.0]:
                best = (1e9, 1e9, 0, 0)
                for sd in [31, 32]:
                    e, rms, mM, nUV, _ = lbfgs_fit(N3, r3, c3, b=1, r=r, complex_mode=cmplx, reg=reg, maxiter=1200, seed=sd)
                    if e < best[0]: best = (e, rms, mM, nUV)
                print(f"  C_5^*3 b=1 r={r:2d} ({tag}, reg={reg:.0e}): max_err={best[0]:.3e} | rms={best[1]:.3e} | max|M|={best[2]:10.2f} | normUV={best[3]:7.2f}")

    U25, V25 = build_c5_3_b2_r25()
    for cmplx, tag in [(False, "R"), (True, "C")]:
        for r in [24, 23]:
            for reg in [1e-5, 0.0]:
                # Cold + Warm-start from r=25
                e_c, rms_c, mM_c, nUV_c, _ = lbfgs_fit(N3, r3, c3, b=2, r=r, complex_mode=cmplx, reg=reg, maxiter=800, seed=41)
                rng = np.random.default_rng(777)
                Q, _ = np.linalg.qr(rng.standard_normal((25, r)))
                Uw = np.einsum('nbk,kj->nbj', U25, Q) + 0.05 * rng.standard_normal((125, 2, r))
                Vw = np.einsum('nbk,kj->nbj', V25, Q) + 0.05 * rng.standard_normal((125, 2, r))
                if cmplx:
                    Uw = Uw + 0.05j * rng.standard_normal((125, 2, r))
                    Vw = Vw + 0.05j * rng.standard_normal((125, 2, r))
                e_w, rms_w, mM_w, nUV_w, _ = lbfgs_fit(N3, r3, c3, b=2, r=r, complex_mode=cmplx, reg=reg, maxiter=800, init_UV=(Uw, Vw))
                e, rms, mM, nUV, src = (e_w, rms_w, mM_w, nUV_w, "warm") if e_w < e_c else (e_c, rms_c, mM_c, nUV_c, "cold")
                print(f"  C_5^*3 b=2 r={r:2d} ({tag}, {src}, reg={reg:.0e}): max_err={e:.3e} | rms={rms:.3e} | max|M|={mM:10.2f} | normUV={nUV:7.2f}")

    print("\n=== 4. NON-CIRCULANT C_5^{*4} (625v): b=1 r=24 (beating 25!) ===")
    N4, r4, c4 = build_c5_power_edges(4)
    U4, V4 = build_c5_4_b1_r25()
    for cmplx, tag in [(False, "R"), (True, "C")]:
        for reg in [1e-5, 0.0]:
            rng = np.random.default_rng(888)
            Q, _ = np.linalg.qr(rng.standard_normal((25, 24)))
            Uw = np.einsum('nbk,kj->nbj', U4, Q) + 0.05 * rng.standard_normal((625, 1, 24))
            Vw = np.einsum('nbk,kj->nbj', V4, Q) + 0.05 * rng.standard_normal((625, 1, 24))
            if cmplx:
                Uw = Uw + 0.05j * rng.standard_normal((625, 1, 24))
                Vw = Vw + 0.05j * rng.standard_normal((625, 1, 24))
            e_w, rms_w, mM_w, nUV_w, _ = lbfgs_fit(N4, r4, c4, b=1, r=24, complex_mode=cmplx, reg=reg, maxiter=400, init_UV=(Uw, Vw))
            e_c, rms_c, mM_c, nUV_c, _ = lbfgs_fit(N4, r4, c4, b=1, r=24, complex_mode=cmplx, reg=reg, maxiter=400, seed=55)
            e, rms, mM, nUV, src = (e_w, rms_w, mM_w, nUV_w, "warm") if e_w < e_c else (e_c, rms_c, mM_c, nUV_c, "cold")
            print(f"  C_5^*4 b=1 r=24 ({tag}, {src}, reg={reg:.0e}): max_err={e:.3e} | rms={rms:.3e} | max|M|={mM:10.2f} | normUV={nUV:7.2f}")

if __name__ == '__main__':
    run_calibrated_suite()
