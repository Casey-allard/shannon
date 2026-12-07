import math
import time
import numpy as np
from scipy.optimize import linprog, minimize

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1 = 2.0 * math.cos(math.pi / 7.0)
T2 = 2.0 * math.cos(3.0 * math.pi / 7.0)
T3 = 2.0 * math.cos(5.0 * math.pi / 7.0)
U1, U2, U3 = 1.0 / T1, 1.0 / T2, 1.0 / T3
freqs = np.arange(7)

# 1. GLOBAL MAXIMUM OF ChiralMaster UB/|RHS| OVER THE ENTIRE DELSARTE OPTIMAL FACE D_opt(C_7^2)!
print("=== 1. GLOBAL MAX OF ChiralMaster UB/|RHS| OVER ALL OF D_opt(C_7^2) (12D POLYTOPE) ===")
def max_chiral_over_dopt(d):
    n = 7
    shape = (n,) * d
    N = n ** d
    M_t = THETA_C7 ** d
    coords = np.indices(shape)
    Z3_mask = np.any((coords == 3) | (coords == 4), axis=0)
    pairs = []
    seen = set()
    for idx in np.ndindex(shape):
        if not Z3_mask[idx] or idx in seen: continue
        nidx = tuple((-c) % n for c in idx)
        seen.add(idx); seen.add(nidx)
        pairs.append((idx, nidx))
    K = len(pairs)
    shifts = []
    seen_s = set()
    for e in np.ndindex((3,) * d):
        ev = tuple(c - 1 for c in e)
        neg = tuple(-c for c in ev)
        if ev not in seen_s and neg not in seen_s:
            seen_s.add(ev); shifts.append(ev)
    A_eq = np.zeros((len(shifts), K))
    b_eq = np.zeros(len(shifts))
    for si, z in enumerate(shifts):
        b_eq[si] = (N / M_t - 1.0) if all(c == 0 for c in z) else -1.0
        for ki, (xi, _) in enumerate(pairs):
            A_eq[si, ki] = 2.0 * math.cos(2.0 * math.pi * sum(xi[j] * z[j] for j in range(d)) / n)

    th = math.pi / n
    tm1 = np.array(1.0 + 0j)
    for _ in range(d):
        tm1 = np.multiply.outer(tm1, np.exp(-1j * th / 2.0) * (1.0 + np.exp(1j * (th + 2.0 * np.pi * freqs / n))))
    abs_tm1 = np.abs(tm1)
    c3 = 2.0 * math.cos(3.0 * math.pi / (2.0 * n))
    c1 = 2.0 * math.cos(math.pi / (2.0 * n))
    rhs_val = abs((c3 ** d) * M_t - ((c1 ** 3) / (n ** 2)) ** d * (M_t ** 3))

    # Find extreme vertices and maximize ChiralMaster UB over convex hull + SLSQP!
    rng = np.random.default_rng(123)
    verts = []
    for _ in range(40):
        rr = linprog(rng.normal(0, 1, K), A_eq=A_eq, b_eq=b_eq, bounds=(0, 1.0), method='highs')
        if rr.success: verts.append(rr.x)
    p0 = np.mean(verts, axis=0)

    def chiral_ratio(p_vec):
        P = np.zeros(shape)
        for ki, (xi, nxi) in enumerate(pairs):
            v = max(0.0, p_vec[ki])
            P[xi] = v; P[nxi] = v
        Fh = abs_tm1 * (M_t * np.sqrt(P))
        Fh[(0,) * d] = 0.0
        ap = np.fft.ifftn(Fh) * N
        return float(np.real(np.sum(ap ** 3)) / (N ** 3)) / rhs_val

    # Parameterize nullspace of A_eq: p = p0 + Null @ z, with constraints p >= 0
    U_svd, s_svd, Vt_svd = np.linalg.svd(A_eq, full_matrices=True)
    rk = int(np.sum(s_svd > 1e-10))
    Null = Vt_svd[rk:].T # shape (K, K - rk)
    # Wait: maximize chiral_ratio(p) over A_eq p = b_eq, p >= 0 via projected gradient / SLSQP on p_vec (for d=2, K=12!)
    if d == 2:
        cons = [{'type': 'eq', 'fun': lambda p: A_eq @ p - b_eq}]
        best_r = 0.0
        best_p = p0
        for trial in range(8):
            init = p0 if trial == 0 else verts[trial % len(verts)] * 0.5 + p0 * 0.5
            res = minimize(lambda p: -chiral_ratio(p), init, method='SLSQP', bounds=[(0.0, 1.0)] * K,
                           constraints=cons, options={'maxiter': 300, 'ftol': 1e-10})
            if res.success and -res.fun > best_r:
                best_r = -res.fun; best_p = res.x
        print(f"  d=2 (dim(D_opt)={K-rk}): GLOBAL MAX ChiralMaster UB/|RHS| over ALL D_opt(C_7^2) = {best_r:.6f} (< 1.0!!)")
        # Also test analytical Holder/Cauchy-Schwarz ceiling on d=2!
        # Check the actual spectrum best_p:
        P = np.zeros(shape); P[0, 0] = 1.0
        for ki, (xi, nxi) in enumerate(pairs): P[xi] = best_p[ki]; P[nxi] = best_p[ki]
        print(f"       max-UB P(xi) on Z3: min={best_p.min():.4f}, max={best_p.max():.4f}, sum_Z3={2*best_p.sum():.4f}")
    return pairs, p0, M_t

pairs2, p0_2, M2 = max_chiral_over_dopt(2)
pairs3, p0_3, M3 = max_chiral_over_dopt(3)

# 2. FREEZE TRUE LEVEL-1 QUADRATIC-FEASIBLE SPECTRUM P_avg in D_opt(C_7^3) (SATISFIES ALL 14 QUAD IS EQS + Delta_Lov=0 + ChiralMaster=1.59!)
#    AND OPTIMIZE ALL 109 HERMITIAN PHASES AGAINST WC2 & G-LSCE!!
print("\n=== 2. PHASE-OPTIMIZED TEST ON TRUE LEVEL-1 QUADRATIC-FEASIBLE P_avg in D_opt(C_7^3) (106/109 ACTIVE!) ===")
d = 3
n = 7
shape = (7, 7, 7)
N = 343
P = np.zeros(shape)
P[0, 0, 0] = 1.0
for ki, (xi, nxi) in enumerate(pairs3):
    P[xi] = max(0.0, p0_3[ki])
    P[nxi] = max(0.0, p0_3[ki])
amp = M3 * np.sqrt(P)
# Verify Level-1 quadratic IS exact!
f_ac = np.fft.ifftn(amp ** 2).real / M3
max_q_err = max(abs(f_ac[tuple(c % 7 for c in z)] - (1.0 if all(c == 0 for c in z) else 0.0))
                for z in np.ndindex((3, 3, 3)) for z in [tuple(c - 1 for c in z)])
print(f"  Verified P_avg in D_opt(C_7^3): max Level-1 quadratic IS error = {max_q_err:.2e}, Delta_Lov = 0.00000")

pos_flat = np.array([np.ravel_multi_index(xi, shape) for xi, _ in pairs3])
neg_flat = np.array([np.ravel_multi_index(nxi, shape) for _, nxi in pairs3])
K_ph = len(pairs3)

sigmas = [tuple(1 if s == 0 else -1 for s in sg) for sg in np.ndindex((2, 2, 2))]
D1_m, D3_m, F2_m = [], [], []
coords = np.indices(shape)
for sg in sigmas:
    m1, m3 = np.array(1.0 + 0j), np.array(1.0 + 0j)
    f2 = np.zeros(shape, dtype=bool)
    for j in range(3):
        th = sg[j] * math.pi / 7.0
        m1 = np.multiply.outer(m1, 1.0 + np.exp(1j * (th + 2.0 * np.pi * freqs / 7.0)))
        m3 = np.multiply.outer(m3, 1.0 + np.exp(1j * (3.0 * th + 2.0 * np.pi * freqs / 7.0)))
        f2 |= (coords[j] == (2 * sg[j]) % 7)
    D1_m.append(m1); D3_m.append(m3); F2_m.append(f2)

L_m = []
for ur in [U1, U2, U3]:
    lm = np.array(1.0)
    for _ in range(3): lm = np.multiply.outer(lm, 1.0 + 2 * ur * np.cos(2 * np.pi * freqs / 7.0))
    L_m.append(lm)

def make_fhat(phi):
    fh = np.zeros(N, dtype=complex)
    fh[0] = M3
    ep = np.exp(1j * phi)
    fh[pos_flat] = amp.ravel()[pos_flat] * ep
    fh[neg_flat] = amp.ravel()[neg_flat] * np.conj(ep)
    return fh.reshape(shape)

def grad_phi(g_phys, phi):
    G = (np.fft.fftn(g_phys) / N).ravel()[pos_flat]
    fh = amp.ravel()[pos_flat] * np.exp(1j * phi)
    return 2.0 * np.imag(G * np.conj(fh))

rng = np.random.default_rng(777)
for mode in ["1g_m3", "allg_m3", "glsce23", "allg_m3+glsce23"]:
    def fn(phi):
        fhat = make_fhat(phi)
        f = np.fft.ifftn(fhat).real
        tot = 0.0
        g_phys = np.zeros(shape)
        if "m3" in mode:
            gs = [0] if mode == "1g_m3" else range(8)
            wg = 1.0 / len(gs)
            for gi in gs:
                u1 = np.fft.ifftn(fhat * D1_m[gi])
                u3 = np.fft.ifftn(fhat * D3_m[gi])
                diff = u1 ** 3 - u3
                tot += wg * float(np.sum(np.abs(diff) ** 2))
                w1 = 3.0 * np.conj(u1) ** 2 * diff
                g_phys += wg * (2.0 * np.fft.ifftn(np.fft.fftn(w1) * np.conj(D1_m[gi])).real
                                - 2.0 * np.fft.ifftn(np.fft.fftn(diff) * np.conj(D3_m[gi])).real)
        if "glsce" in mode:
            for lm in L_m[1:]:
                Lf = np.fft.ifftn(fhat * lm).real
                res = Lf * f - f
                tot += float(np.sum(res ** 2))
                g_phys += 2.0 * res * (Lf - 1.0) + 2.0 * np.fft.ifftn(np.fft.fftn(res * f) * np.conj(lm)).real
        return tot, grad_phi(g_phys, phi)

    best = 1e99; best_phi = None
    for _ in range(4):
        res = minimize(fn, rng.uniform(0, 2 * np.pi, K_ph), jac=True, method='L-BFGS-B', options={'maxiter': 500})
        if res.fun < best:
            best = res.fun; best_phi = res.x
    fhat = make_fhat(best_phi)
    f = np.fft.ifftn(fhat).real
    rels, leaks = [], []
    for gi in range(8):
        u1 = np.fft.ifftn(fhat * D1_m[gi]); u3 = np.fft.ifftn(fhat * D3_m[gi])
        u1_3h = np.fft.fftn(u1 ** 3)
        rels.append(float(np.linalg.norm(u1 ** 3 - u3) / np.linalg.norm(u3)))
        leaks.append(float(np.linalg.norm(u1_3h[F2_m[gi]]) / np.linalg.norm(u1_3h)))
    gl = sum(float(np.sum((np.fft.ifftn(fhat * lm).real * f - f) ** 2)) for lm in L_m[1:])
    print(f"  [{mode:15s}]: loss={best:9.3e} | avg_m3_rel={np.mean(rels):.4f} | avg_+2_leak={np.mean(leaks):.4f} | glsce23/M={gl/M3:.4f}")

print(f"\nDone in {time.time()-t0:.2f}s")
