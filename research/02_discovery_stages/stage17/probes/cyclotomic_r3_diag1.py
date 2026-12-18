import math
import numpy as np
from scipy.optimize import minimize

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
U2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
U3 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))

def build_zlov_mask(n, d):
    shape = (n,) * d
    top = (n - 1) // 2
    mask = np.zeros(shape, dtype=bool)
    for idx in np.ndindex(shape):
        if all(c == 0 for c in idx):
            continue
        if any(c == top or c == (n - top) for c in idx):
            mask[idx] = True
    return mask

def project_zlov(g, mask):
    ghat = np.fft.fftn(g)
    return np.fft.ifftn(np.where(mask, ghat, 0.0)).real

# 1. Inspect the EXACT structure of pure G-LSCE minimizer at d=2, 3 (with more restarts & stronger convergence)
print("=== 1. DEEP AUDIT OF PURE G-LSCE ON Z_Lov(C_7^d) (d=2, 3) ===")
rng = np.random.default_rng(7)
for d in [2, 3]:
    n = 7
    shape = (n,) * d
    N = n ** d
    M_t = THETA_C7 ** d
    mask = build_zlov_mask(n, d)
    f0 = np.full(shape, M_t / N, dtype=float)
    freqs = np.arange(n)
    L_mults = []
    for ur in [U1, U2, U3]:
        lm = np.array(1.0)
        for _ in range(d):
            lm = np.multiply.outer(lm, 1.0 + 2.0 * ur * np.cos(2.0 * np.pi * freqs / n))
        L_mults.append(lm)

    def loss_glsce(x_flat):
        f = f0 + project_zlov(x_flat.reshape(shape), mask)
        fhat = np.fft.fftn(f)
        tot = 0.0
        g = np.zeros(shape)
        for lm in L_mults:
            Lf = np.fft.ifftn(fhat * lm).real
            res = Lf * f - f
            tot += float(np.sum(res ** 2))
            g += 2.0 * res * (Lf - 1.0) + 2.0 * np.fft.ifftn(np.fft.fftn(res * f) * np.conj(lm)).real
        return tot, project_zlov(g, mask).ravel()

    # Try scales 0.1, 0.5, 1.5, plus real-IS projection initialization!
    best_g = 1e99
    best_f = None
    for trial in range(15):
        scale = [0.05, 0.2, 0.5, 1.0, 2.0][trial % 5]
        res = minimize(loss_glsce, rng.normal(0, scale, N), jac=True, method='L-BFGS-B',
                       options={'maxiter': 1500, 'ftol': 1e-18, 'gtol': 1e-12})
        if res.fun < best_g:
            best_g = res.fun
            best_f = f0 + project_zlov(res.x.reshape(shape), mask)
    fhat = np.fft.fftn(best_f)
    chs = [float(np.sum((np.fft.ifftn(fhat * lm).real * best_f - best_f) ** 2)) for lm in L_mults]
    # Check what f looks like!
    print(f"  d={d}: best_loss={best_g:.6e} (loss/M={best_g/M_t:.6f}) | ch1={chs[0]:.2e}, ch2={chs[1]:.4e}, ch3={chs[2]:.4e}")
    print(f"       ||f||_2^2={np.sum(best_f**2):.4f} (M={M_t:.4f}), f in [{best_f.min():.4f}, {best_f.max():.4f}]")
    # Also check: what does constant f = f0 give?!
    fhat0 = np.fft.fftn(f0)
    chs0 = [float(np.sum((np.fft.ifftn(fhat0 * lm).real * f0 - f0) ** 2)) for lm in L_mults]
    print(f"       [const f=M/7^d baseline]: sum={sum(chs0):.4e} (sum/M={sum(chs0)/M_t:.4f}) | ch2={chs0[1]:.4e}, ch3={chs0[2]:.4e}")
    # Check inner products <L^(r) f, f> vs M:
    ips = [float(np.sum(np.fft.ifftn(fhat * lm).real * best_f)) for lm in L_mults]
    print(f"       <L^(r) f, f> = {[round(v, 4) for v in ips]} (target M={M_t:.4f})")
    # Check spectral energy distribution across (n0, n1, n2, n3)
    P = np.abs(fhat) ** 2 / (M_t ** 2)
    coords = np.indices(shape)
    n3 = np.sum((coords == 3) | (coords == 4), axis=0)
    n2 = np.sum((coords == 2) | (coords == 5), axis=0)
    n1 = np.sum((coords == 1) | (coords == 6), axis=0)
    print(f"       P(n3=d)={np.sum(P[n3==d]):.4f}, P(n1=0,n3>=1)={np.sum(P[(n1==0)&(n3>=1)]):.4f}, P(n2=0,n3>=1)={np.sum(P[(n2==0)&(n3>=1)]):.4f}, sumP={np.sum(P):.4f}")

# 2. Check G-LSCE at d=2, 3 WITH M as a FREE parameter! For which M does pure G-LSCE on Z_Lov have loss = 0?!
print("\n=== 2. PURE G-LSCE ON Z_Lov(C_7^3): DOES A SMALLER M ALLOW ZERO LOSS?! ===")
d = 3
n = 7
shape = (7, 7, 7)
N = 343
mask = build_zlov_mask(7, 3)
freqs = np.arange(7)
L_mults = []
for ur in [U1, U2, U3]:
    lm = np.array(1.0)
    for _ in range(d):
        lm = np.multiply.outer(lm, 1.0 + 2.0 * ur * np.cos(2.0 * np.pi * freqs / 7))
    L_mults.append(lm)

for M_try in [36.5173, 33.0, 20.0, 10.0, 1.0]:
    f0 = np.full(shape, M_try / N)
    # Wait: if M != theta^3, L^(1)*f0 = M/theta^3 != 1, so ch1 != 0!
    # Test ONLY ch2 + ch3!
    def loss_23(x_flat):
        f = f0 + project_zlov(x_flat.reshape(shape), mask)
        fhat = np.fft.fftn(f)
        tot = 0.0
        g = np.zeros(shape)
        for lm in L_mults[1:]:
            Lf = np.fft.ifftn(fhat * lm).real
            res = Lf * f - f
            tot += float(np.sum(res ** 2))
            g += 2.0 * res * (Lf - 1.0) + 2.0 * np.fft.ifftn(np.fft.fftn(res * f) * np.conj(lm)).real
        return tot, project_zlov(g, mask).ravel()
    best = 1e99
    for _ in range(5):
        res = minimize(loss_23, rng.normal(0, 0.5, N), jac=True, method='L-BFGS-B', options={'maxiter': 1000})
        best = min(best, res.fun)
    print(f"  d=3 M={M_try:7.4f}: min (ch2+ch3) loss = {best:.6e} (loss/M = {best/M_try:.6f})")
