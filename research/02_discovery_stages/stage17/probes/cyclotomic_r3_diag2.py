import math
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
U2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
U3 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))

def build_zlov_mask(n, d):
    shape = (n,) * d
    top = (n - 1) // 2
    coords = np.indices(shape)
    is_top = (coords == top) | (coords == n - top)
    mask = np.any(is_top, axis=0)
    mask[(0,) * d] = False
    return mask

def project_zlov(g, mask):
    return np.fft.ifftn(np.where(mask, np.fft.fftn(g), 0.0)).real

print("=== 1. INDIVIDUAL CHANNELS OF G-LSCE (ch2 alone, ch3 alone, ch2+ch3) ON Z_Lov(C_7^d), d=1,2,3,4 ===")
rng = np.random.default_rng(2026)
for d in [1, 2, 3, 4]:
    n = 7
    shape = (n,) * d
    N = n ** d
    M_t = THETA_C7 ** d
    mask = build_zlov_mask(n, d)
    f0 = np.full(shape, M_t / N)
    freqs = np.arange(n)
    L_mults = []
    for ur in [U1, U2, U3]:
        lm = np.array(1.0)
        for _ in range(d):
            lm = np.multiply.outer(lm, 1.0 + 2.0 * ur * np.cos(2.0 * np.pi * freqs / n))
        L_mults.append(lm)

    restarts = 6 if d <= 3 else 3
    maxiter = 800 if d <= 3 else 400
    for tag, idxs in [("ch2 ONLY", [1]), ("ch3 ONLY", [2]), ("ch2+ch3", [1, 2])]:
        sel = [L_mults[i] for i in idxs]
        def loss_fn(x_flat):
            f = f0 + project_zlov(x_flat.reshape(shape), mask)
            fhat = np.fft.fftn(f)
            tot = 0.0
            g = np.zeros(shape)
            for lm in sel:
                Lf = np.fft.ifftn(fhat * lm).real
                res = Lf * f - f
                tot += float(np.sum(res ** 2))
                g += 2.0 * res * (Lf - 1.0) + 2.0 * np.fft.ifftn(np.fft.fftn(res * f) * np.conj(lm)).real
            return tot, project_zlov(g, mask).ravel()
        best = 1e99
        best_f = None
        for r in range(restarts):
            scale = [0.1, 0.4, 1.0][r % 3]
            res = minimize(loss_fn, rng.normal(0, scale, N), jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
            if res.fun < best:
                best = res.fun
                best_f = f0 + project_zlov(res.x.reshape(shape), mask)
        print(f"  d={d} {tag:8s}: loss={best:11.4e}, loss/M={best/M_t:9.5f}, ||f||_2^2/M={np.sum(best_f**2)/M_t:7.4f}, f in [{best_f.min():+.3f},{best_f.max():+.3f}]")

print("\n=== 2. SINGLE-GAUGE WC2 (m=3) + PARSEVAL (||f||_2^2=M) ON Z_Lov(C_7^d), d=1,2,3,4 ===")
for d in [1, 2, 3, 4]:
    n = 7
    shape = (n,) * d
    N = n ** d
    M_t = THETA_C7 ** d
    mask = build_zlov_mask(n, d)
    f0 = np.full(shape, M_t / N)
    freqs = np.arange(n)
    m1 = np.array(1.0 + 0j)
    m3 = np.array(1.0 + 0j)
    for _ in range(d):
        th = np.pi / n
        m1 = np.multiply.outer(m1, 1.0 + np.exp(1j * (th + 2.0 * np.pi * freqs / n)))
        m3 = np.multiply.outer(m3, 1.0 + np.exp(1j * (3.0 * th + 2.0 * np.pi * freqs / n)))

    def loss_wc2_1g(x_flat):
        f = f0 + project_zlov(x_flat.reshape(shape), mask)
        fhat = np.fft.fftn(f)
        u1 = np.fft.ifftn(fhat * m1)
        u3 = np.fft.ifftn(fhat * m3)
        diff = u1 ** 3 - u3
        tot = float(np.sum(np.abs(diff) ** 2))
        w1 = 3.0 * np.conj(u1) ** 2 * diff
        g = 2.0 * np.fft.ifftn(np.fft.fftn(w1) * np.conj(m1)).real
        g -= 2.0 * np.fft.ifftn(np.fft.fftn(diff) * np.conj(m3)).real
        # Parseval ||f||_2^2 = M_t
        rp = float(np.sum(f ** 2)) - M_t
        tot += rp * rp
        g += 4.0 * rp * f
        return tot, project_zlov(g, mask).ravel()

    best = 1e99
    best_f = None
    restarts = 5 if d <= 3 else 3
    for r in range(restarts):
        res = minimize(loss_wc2_1g, rng.normal(0, 0.3, N), jac=True, method='L-BFGS-B', options={'maxiter': 500})
        if res.fun < best:
            best = res.fun
            best_f = f0 + project_zlov(res.x.reshape(shape), mask)
    fhat = np.fft.fftn(best_f)
    u1 = np.fft.ifftn(fhat * m1)
    u3 = np.fft.ifftn(fhat * m3)
    m3_err = float(np.sum(np.abs(u1 ** 3 - u3) ** 2))
    p_err = abs(float(np.sum(best_f ** 2)) - M_t)
    print(f"  d={d} WC2-1gauge+Parseval: tot={best:10.4e} | m3_loss/(2^d M)={m3_err/((2**d)*M_t):.5f} | |Parseval_err|={p_err:.3e}")

print(f"\nDone in {time.time()-t0:.2f}s")
