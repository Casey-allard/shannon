import math
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1 = 2.0 * math.cos(math.pi / 7.0)
T2 = 2.0 * math.cos(3.0 * math.pi / 7.0)
T3 = 2.0 * math.cos(5.0 * math.pi / 7.0)
U1, U2, U3 = 1.0 / T1, 1.0 / T2, 1.0 / T3
W1_LOV = np.array([1.0, T1 - 1.0, 1.0 / (T1 + 1.0), 0.0, 0.0, 1.0 / (T1 + 1.0), T1 - 1.0])

def build_zlov_mask(n, d):
    shape = (n,) * d
    top = (n - 1) // 2
    coords = np.indices(shape)
    mask = np.any((coords == top) | (coords == n - top), axis=0)
    mask[(0,) * d] = False
    return mask

def project_zlov(g, mask):
    return np.fft.ifftn(np.where(mask, np.fft.fftn(g), 0.0)).real

# 1. PHASE-OPTIMIZED DIFFUSE SEAM TEST (freeze exact power spectrum P = p(0.7,0.1^3) + sigma_flat(Z_3), optimize ALL phases!)
print("=== 1. PHASE-OPTIMIZED DIFFUSE SEAM (p(0.7,0.1^3) + sigma_flat(Z_3)) vs WC2 & G-LSCE ===")
rng = np.random.default_rng(17)
p1_ref = np.array([0.7, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05])
freqs = np.arange(7)

for d in [2, 3, 4]:
    shape = (7,) * d
    N = 7 ** d
    M = 0.99 * (THETA_C7 ** d)
    Delta = (THETA_C7 ** d) / M - 1.0
    W = np.array(1.0)
    Pref = np.array(1.0)
    for _ in range(d):
        W = np.multiply.outer(W, W1_LOV)
        Pref = np.multiply.outer(Pref, p1_ref)
    S0_mask = (W > 1e-12)
    S0_mask[(0,) * d] = False
    Z3_mask = (W <= 1e-12)
    P = np.zeros(shape)
    P[S0_mask] = Pref[S0_mask] * (Delta / float(np.sum(W[S0_mask] * Pref[S0_mask])))
    P[Z3_mask] = ((N / M - 1.0) - float(np.sum(P[S0_mask]))) / int(np.sum(Z3_mask))
    amp = M * np.sqrt(P)
    amp[(0,) * d] = M

    # Build Hermitian phase parameterization: pair each xi != 0 with (-xi) mod 7
    pos_idx = []
    neg_idx = []
    seen = set()
    for idx in np.ndindex(shape):
        if all(c == 0 for c in idx) or idx in seen:
            continue
        nidx = tuple((-c) % 7 for c in idx)
        seen.add(idx)
        seen.add(nidx)
        pos_idx.append(idx)
        neg_idx.append(nidx)
    pos_flat = np.array([np.ravel_multi_index(i, shape) for i in pos_idx])
    neg_flat = np.array([np.ravel_multi_index(i, shape) for i in neg_idx])
    K_ph = len(pos_flat)

    # Multipliers for all 2^d gauges (or 1 gauge) and G-LSCE ch2, ch3
    sigmas = [tuple(1 if s == 0 else -1 for s in sg) for sg in np.ndindex((2,) * d)]
    D1_m, D3_m, F2_masks = [], [], []
    coords = np.indices(shape)
    for sg in sigmas:
        m1, m3 = np.array(1.0 + 0j), np.array(1.0 + 0j)
        f2 = np.zeros(shape, dtype=bool)
        for j in range(d):
            th = sg[j] * np.pi / 7.0
            m1 = np.multiply.outer(m1, 1.0 + np.exp(1j * (th + 2.0 * np.pi * freqs / 7.0)))
            m3 = np.multiply.outer(m3, 1.0 + np.exp(1j * (3.0 * th + 2.0 * np.pi * freqs / 7.0)))
            forb_k = (2 * sg[j]) % 7
            f2 |= (coords[j] == forb_k)
        D1_m.append(m1)
        D3_m.append(m3)
        F2_masks.append(f2)

    L_mults = []
    for ur in [U1, U2, U3]:
        lm = np.array(1.0)
        for _ in range(d):
            lm = np.multiply.outer(lm, 1.0 + 2.0 * ur * np.cos(2.0 * np.pi * freqs / 7.0))
        L_mults.append(lm)

    def make_fhat(phi):
        fh = np.zeros(N, dtype=complex)
        fh[0] = M
        ep = np.exp(1j * phi)
        fh[pos_flat] = amp.ravel()[pos_flat] * ep
        fh[neg_flat] = amp.ravel()[neg_flat] * np.conj(ep)
        return fh.reshape(shape)

    def grad_phi_from_fhat_grad(g_fhat, phi):
        # For real loss L(fhat) where dL = 2 Re sum_xi conj(g_fhat[xi]) * dfhat[xi]
        #Wait: if g_phys is dL/df (real), then df = ifft(dfhat) => dL = sum_x g_phys * df = (1/N) sum_xi conj(fft(g_phys)[xi]) * dfhat[xi]
        # Let G = fft(g_phys) / N (Hermitian). For xi in pos_idx:
        # contribution from xi and -xi is 2 Re(conj(G[xi]) * amp[xi] * i e^{i phi} dphi) = -2 Im(conj(G[xi]) * fhat[xi]) dphi = 2 Im(G[xi] * conj(fhat[xi])) dphi!
        gf = g_fhat.ravel()[pos_flat]
        fh = amp.ravel()[pos_flat] * np.exp(1j * phi)
        return 2.0 * np.imag(gf * np.conj(fh))

    def opt_phases(mode):
        def fn(phi):
            fhat = make_fhat(phi)
            f = np.fft.ifftn(fhat).real
            tot = 0.0
            g_phys = np.zeros(shape)
            if mode in ("1g_m3", "allg_m3", "allg_m3+glsce"):
                gauges = [0] if mode == "1g_m3" else range(len(sigmas))
                w_g = 1.0 / len(gauges)
                for gi in gauges:
                    m1, m3 = D1_m[gi], D3_m[gi]
                    u1 = np.fft.ifftn(fhat * m1)
                    u3 = np.fft.ifftn(fhat * m3)
                    diff = u1 ** 3 - u3
                    tot += w_g * float(np.sum(np.abs(diff) ** 2))
                    w1 = 3.0 * np.conj(u1) ** 2 * diff
                    g_phys += w_g * (2.0 * np.fft.ifftn(np.fft.fftn(w1) * np.conj(m1)).real
                                     - 2.0 * np.fft.ifftn(np.fft.fftn(diff) * np.conj(m3)).real)
            if mode in ("glsce", "allg_m3+glsce"):
                for lm in L_mults[1:]:
                    Lf = np.fft.ifftn(fhat * lm).real
                    res = Lf * f - f
                    tot += float(np.sum(res ** 2))
                    g_phys += 2.0 * res * (Lf - 1.0) + 2.0 * np.fft.ifftn(np.fft.fftn(res * f) * np.conj(lm)).real
            G_fhat = np.fft.fftn(g_phys) / N
            return tot, grad_phi_from_fhat_grad(G_fhat, phi)

        best = 1e99
        best_phi = None
        for _ in range(3):
            res = minimize(fn, rng.uniform(0, 2 * np.pi, K_ph), jac=True, method='L-BFGS-B', options={'maxiter': 300})
            if res.fun < best:
                best = res.fun
                best_phi = res.x
        fhat = make_fhat(best_phi)
        # Measure forbidden +2 leak (avg over all gauges) and rel_err (avg over all gauges)
        leaks, rels = [], []
        for gi in range(len(sigmas)):
            u1 = np.fft.ifftn(fhat * D1_m[gi])
            u3 = np.fft.ifftn(fhat * D3_m[gi])
            u1_3_hat = np.fft.fftn(u1 ** 3)
            leaks.append(float(np.linalg.norm(u1_3_hat[F2_masks[gi]]) / (np.linalg.norm(u1_3_hat) + 1e-30)))
            rels.append(float(np.linalg.norm(u1 ** 3 - u3) / (np.linalg.norm(u3) + 1e-30)))
        f = np.fft.ifftn(fhat).real
        gl23 = sum(float(np.sum((np.fft.ifftn(fhat * lm).real * f - f) ** 2)) for lm in L_mults[1:])
        return best, np.mean(rels), np.mean(leaks), gl23 / M

    for mode in ["1g_m3", "allg_m3", "glsce", "allg_m3+glsce"]:
        if d == 4 and mode == "allg_m3+glsce":
            pass
        best, rel, leak, gl = opt_phases(mode)
        print(f"  d={d} [{mode:13s}]: loss={best:9.3e} | avg_m3_rel={rel:.4f} | avg_+2_leak={leak:.4f} | glsce23/M={gl:.4f}")

# 2. FUSED ALL-GAUGE WC2 + G-LSCE ON Z_Lov(C_7^d) vs C_5^2, C_5^4 (d=2, 3, 4)!
print("\n=== 2. FUSED ALL-GAUGE WC2 (m=3) + G-LSCE (ch2,3) ON Z_Lov (NO PARSEVAL, CONTINUOUS SIGNED f!) ===")
for n, d, M_t in [(5, 2, 5.0), (7, 2, THETA_C7**2), (7, 3, THETA_C7**3), (7, 4, THETA_C7**4)]:
    shape = (n,) * d
    N = n ** d
    mask = build_zlov_mask(n, d)
    f0 = np.full(shape, M_t / N)
    fq = np.arange(n)
    sigmas = [tuple(1 if s == 0 else -1 for s in sg) for sg in np.ndindex((2,) * d)]
    D1_m, D3_m = [], []
    for sg in sigmas:
        m1, m3 = np.array(1.0 + 0j), np.array(1.0 + 0j)
        for j in range(d):
            th = sg[j] * np.pi / n
            m1 = np.multiply.outer(m1, 1.0 + np.exp(1j * (th + 2.0 * np.pi * fq / n)))
            m3 = np.multiply.outer(m3, 1.0 + np.exp(1j * (3.0 * th + 2.0 * np.pi * fq / n)))
        D1_m.append(m1)
        D3_m.append(m3)
    us = [U1, U2, U3] if n == 7 else [1.0 / (2 * math.cos(math.pi / 5)), 1.0 / (2 * math.cos(3 * math.pi / 5))]
    L_m = []
    for ur in us:
        lm = np.array(1.0)
        for _ in range(d):
            lm = np.multiply.outer(lm, 1.0 + 2.0 * ur * np.cos(2.0 * np.pi * fq / n))
        L_m.append(lm)

    def loss_fused(x_flat):
        f = f0 + project_zlov(x_flat.reshape(shape), mask)
        fhat = np.fft.fftn(f)
        tot = 0.0
        g = np.zeros(shape)
        w_g = 1.0 / len(sigmas)
        for m1, m3 in zip(D1_m, D3_m):
            u1 = np.fft.ifftn(fhat * m1)
            u3 = np.fft.ifftn(fhat * m3)
            diff = u1 ** 3 - u3
            tot += w_g * float(np.sum(np.abs(diff) ** 2))
            w1 = 3.0 * np.conj(u1) ** 2 * diff
            g += w_g * (2.0 * np.fft.ifftn(np.fft.fftn(w1) * np.conj(m1)).real
                        - 2.0 * np.fft.ifftn(np.fft.fftn(diff) * np.conj(m3)).real)
        for lm in L_m[1:]:
            Lf = np.fft.ifftn(fhat * lm).real
            res = Lf * f - f
            tot += float(np.sum(res ** 2))
            g += 2.0 * res * (Lf - 1.0) + 2.0 * np.fft.ifftn(np.fft.fftn(res * f) * np.conj(lm)).real
        return tot, project_zlov(g, mask).ravel()

    best = 1e99
    best_f = None
    restarts = 4 if d <= 3 else 2
    maxiter = 500 if d <= 3 else 250
    for r in range(restarts):
        res = minimize(loss_fused, rng.normal(0, 0.3, N), jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        if res.fun < best:
            best = res.fun
            best_f = f0 + project_zlov(res.x.reshape(shape), mask)
    fhat = np.fft.fftn(best_f)
    m3_avg = np.mean([float(np.sum(np.abs(np.fft.ifftn(fhat*m1)**3 - np.fft.ifftn(fhat*m3))**2)) for m1, m3 in zip(D1_m, D3_m)])
    gl_sum = sum(float(np.sum((np.fft.ifftn(fhat*lm).real * best_f - best_f)**2)) for lm in L_m[1:])
    print(f"  C_{n}^{d} (M={M_t:7.3f}): fused_loss={best:10.4e} | loss/M={best/M_t:8.4f} | avg_m3/(2^d M)={m3_avg/((2**d)*M_t):.5f} | glsce/M={gl_sum/M_t:.4f} | ||f||_2^2/M={np.sum(best_f**2)/M_t:.4f}")

# 3. 7-CYCLE COUPLED GCLP WASHOUT VERIFICATION (f_lov(t) Parry-wave construction)
print("\n=== 3. 7-CYCLE COUPLED GCLP PARRY-SHELL WASHOUT VERIFICATION ===")
f_lov_1d = np.array([1.0, 0.0, T1 - 1.0, 1.0 / (T1 + 1.0), 1.0 / (T1 + 1.0), T1 - 1.0, 0.0])
# Verify L_1 * f_lov_1d == 1 identically!
psi_check = np.array([f_lov_1d[t] + U1 * f_lov_1d[(t-1)%7] + U1 * f_lov_1d[(t+1)%7] for t in range(7)])
assert np.max(np.abs(psi_check - 1.0)) < 1e-14
for d in [2, 3, 4, 6, 10, 15, 20]:
    h = max(1, round((2.0 * U1 / (1.0 + 2.0 * U1)) * (d - 1)))
    c_h = np.round(f_lov_1d * (U1 ** (-h))).astype(int)
    Phi = c_h * (U1 ** h)
    K = c_h * (0.5 ** h)
    Psi = np.array([Phi[t] + U1 * Phi[(t-1)%7] + U1 * Phi[(t+1)%7] for t in range(7)])
    max_adj_K = max(K[t] + K[(t+1)%7] for t in range(7))
    sum_K = float(np.sum(K))
    mse = float(np.mean((Psi - 1.0) ** 2))
    print(f"  d={d:2d} (h={h:2d}): max(K_t+K_{'{t+1}'})={max_adj_K:.4f} (<=1?), sum(K)={sum_K:.4f} (<=3?), mean(Psi-1)^2={mse:.3e}")

print(f"\nTotal time: {time.time()-t0:.2f}s")
