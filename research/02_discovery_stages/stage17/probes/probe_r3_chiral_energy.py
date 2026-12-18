import math, cmath
import numpy as np
from scipy.optimize import minimize

print("=================================================================")
print("R3-B PROBE 1: Dissecting Torus-Averaged & 2^d-Lovasz-Gauge Pointwise Chiral Energy")
print("=================================================================")

def box_mult_1d(n, phi):
    # D_phi f(x) = f(x) + e^{i phi} f(x+1)
    # In numpy fft (exp(-2pi i k x / n)), f(x+1) has multiplier exp(+2pi i k / n)
    return np.array([1.0 + cmath.exp(1j * (phi + 2.0 * math.pi * k / n)) for k in range(n)])

def apply_D(f_hat, phis):
    n = f_hat.shape[0]
    d = f_hat.ndim
    m = box_mult_1d(n, phis[0])
    for j in range(1, d):
        m = np.multiply.outer(m, box_mult_1d(n, phis[j]))
    return np.fft.ifftn(f_hat * m)

def make_zlov_mask(n, d):
    # Z_Lov = {0}^d union {xi : exists j, xi_j in {+(n-1)/2, -(n-1)/2}}
    top = ((n - 1) // 2, (n + 1) // 2)
    mask = np.zeros((n,) * d, dtype=bool)
    mask[(0,) * d] = True
    for idx in np.ndindex(*((n,) * d)):
        if any(c in top for c in idx):
            mask[idx] = True
    return mask

def real_param_spec(n, d, mask):
    # Parameterize all Hermitian arrays f_hat supported on mask with fixed DC f_hat[0]=M
    # Pairs of (idx, -idx) mod n
    pairs = []
    seen = set([(0,) * d])
    for idx in np.ndindex(*((n,) * d)):
        if not mask[idx] or idx in seen:
            continue
        neg = tuple((-c) % n for c in idx)
        pairs.append((idx, neg))
        seen.add(idx)
        seen.add(neg)
    return pairs

def build_fhat_from_x(x, n, d, M, pairs):
    f_hat = np.zeros((n,) * d, dtype=complex)
    f_hat[(0,) * d] = M
    for k, (idx, neg) in enumerate(pairs):
        z = x[2 * k] + 1j * x[2 * k + 1]
        f_hat[idx] = z
        f_hat[neg] = np.conj(z)
    return f_hat

# Exact analytical torus-averaged E_2^torus(f) and E_3^torus(f) in real space!
def E2_torus_exact(f):
    # E2(f) = ||B_d(f^2 - f)||_2^2 + sum_{v in {-1,0,1}^d \ {0}} ||B_{perp v}(f * T_v f)||_2^2
    # Wait: let's compute directly via exact Parseval in phi (using 4-point grid? No, exact real-space sum!)
    # Check: |D_phi f(x)|^2 - B_d f(x) has frequencies v in {-1, 0, 1}^d!
    # So a 3^d DFT in phi (3 points per axis: 0, 2pi/3, 4pi/3) computes the EXACT integral over T^d!!
    d = f.ndim
    n = f.shape[0]
    f_hat = np.fft.fftn(f)
    # B_d f
    S = np.real(apply_D(f_hat, [0.0] * d))
    pts = [0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0]
    tot = 0.0
    for idxs in np.ndindex(*((3,) * d)):
        phis = [pts[i] for i in idxs]
        u = apply_D(f_hat, phis)
        tot += np.sum(np.abs(np.abs(u)**2 - S)**2)
    return float(tot / (3 ** d))

def E3_torus_exact(f):
    # (D_phi f)^3 - D_{3 phi} f has frequencies m in {0, 1, 2, 3}^d!
    # So a 4^d DFT in phi (4 points per axis: 0, pi/2, pi, 3pi/2) computes the EXACT integral over T^d!!
    d = f.ndim
    f_hat = np.fft.fftn(f)
    pts = [0.0, 0.5 * math.pi, math.pi, 1.5 * math.pi]
    tot = 0.0
    for idxs in np.ndindex(*((4,) * d)):
        phis = [pts[i] for i in idxs]
        u1 = apply_D(f_hat, phis)
        u3 = apply_D(f_hat, [3.0 * p for p in phis])
        tot += np.sum(np.abs(u1**3 - u3)**2)
    return float(tot / (4 ** d))

def E3_lov_exact(f):
    # Average over 2^d Lovasz gauges phi = sigma * pi / n!
    # Also decompose into: (a) total, (b) +2*sigma extinction leak, (c) non-extinction residual,
    # (d) quadratic mismatch ||u1||_2^2 - 2^d M and ||u3||_2^2 - 2^d M!
    n = f.shape[0]
    d = f.ndim
    f_hat = np.fft.fftn(f)
    M = np.real(f_hat[(0,) * d])
    tot = 0.0
    leak2 = 0.0
    nonleak = 0.0
    u1_l2_err = 0.0
    u3_l2_err = 0.0
    u1_l4_err = 0.0
    # Ext2 zone for sigma: exists j with zeta_j == (n-3)/2 * sigma_j mod n (for n=7: +2*sigma_j; for n=5: +1*sigma_j)
    k_ext2 = (n - 3) // 2
    for bits in np.ndindex(*((2,) * d)):
        sig = [1 if b == 0 else -1 for b in bits]
        phis = [s * math.pi / n for s in sig]
        u1 = apply_D(f_hat, phis)
        u3 = apply_D(f_hat, [3.0 * p for p in phis])
        diff = u1**3 - u3
        tot += np.sum(np.abs(diff)**2)
        u1_l2_err += (np.sum(np.abs(u1)**2) - (2**d) * M)**2
        u3_l2_err += (np.sum(np.abs(u3)**2) - (2**d) * M)**2
        u1_l4_err += np.sum((np.abs(u1)**2 - np.abs(u1)**4)**2)
        # Decompose diff in Fourier space into extinction zone vs rest
        d_hat = np.fft.fftn(diff)
        ext_mask = np.zeros((n,) * d, dtype=bool)
        targets = [(k_ext2 * s) % n for s in sig]
        for idx in np.ndindex(*((n,) * d)):
            if any(idx[j] == targets[j] for j in range(d)):
                ext_mask[idx] = True
        leak2 += np.sum(np.abs(d_hat[ext_mask])**2) / (n ** d)
        nonleak += np.sum(np.abs(d_hat[~ext_mask])**2) / (n ** d)
    cnt = 2 ** d
    return {
        "E3_lov": float(tot / cnt),
        "leak2": float(leak2 / cnt),
        "nonleak": float(nonleak / cnt),
        "u1_l2_err": float(u1_l2_err / cnt),
        "u3_l2_err": float(u3_l2_err / cnt),
    }

# Verify 0 on C_5^2 (I_5) and C_7^2 (M=10)
f_c5 = np.zeros((5, 5))
for t in range(5): f_c5[t, (2*t)%5] = 1.0
f_c7 = np.zeros((7, 7))
for x, y in [(0,0),(3,1),(5,1),(1,2),(4,3),(6,3),(2,4),(4,5),(6,5),(2,6)]:
    f_c7[x, y] = 1.0

for name, f in [("C_5^2 (I_5)", f_c5), ("C_7^2 (M=10)", f_c7)]:
    e2t = E2_torus_exact(f)
    e3t = E3_torus_exact(f)
    r = E3_lov_exact(f)
    print(f"{name}: E2_torus={e2t:.2e}, E3_torus={e3t:.2e}, E3_lov={r['E3_lov']:.2e}, leak2={r['leak2']:.2e}")

# Now optimize on Z_Lov for C_5^2 (M=5), C_7^2 (M=theta^2), C_7^3 (M=theta^3)
# Testing BOTH:
# (A) E3_lov + Parseval (||f||_2^2 = M) on Z_Lov!
# (B) E3_lov + FULL Zero-Edge Autocorrelation (every edge R_f(v) = 0, ||f||_2^2 = M) on Z_Lov!
# (C) PURE E2_torus on Z_Lov (NO extra Parseval penalty — E2_torus ALREADY enforces ||f||_2^2 = M via DC!)
# (D) PURE E3_torus on Z_Lov (NO extra Parseval penalty — E3_torus ALREADY enforces f^3 = f via 2^d ||f^3-f||^2!)
# WAIT A SECOND!! Check (C) and (D) on C_5^2 vs C_7^2 vs C_7^3!
theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
theta5 = math.sqrt(5.0)

def optimize_on_zlov(n, d, M, mode="E2_torus", restarts=4):
    mask = make_zlov_mask(n, d)
    pairs = real_param_spec(n, d, mask)
    nvars = 2 * len(pairs)
    # Precompute 1D multipliers for fast objective + exact gradient via finite-diff or BFGS
    # Actually let's use exact analytical gradients for speed!
    # Wait: for d=2 (n=7, nvars=24) and d=3 (n=7, nvars=218), L-BFGS-B with analytical gradient takes <1s!
    if mode in ("E2_torus", "E3_torus", "E3_lov_parseval"):
        # Compute exact gradient cleanly!
        pass

    # Precompute multiplier arrays
    if mode == "E2_torus":
        pts = [0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0]
        grid = list(np.ndindex(*((3,) * d)))
    elif mode == "E3_torus":
        pts = [0.0, 0.5 * math.pi, math.pi, 1.5 * math.pi]
        grid = list(np.ndindex(*((4,) * d)))
    else:
        grid = list(np.ndindex(*((2,) * d)))

    M_arrays = []
    M3_arrays = []
    for g in grid:
        if mode == "E2_torus":
            phis = [pts[i] for i in g]
        elif mode == "E3_torus":
            phis = [pts[i] for i in g]
        else:
            phis = [(1 if i == 0 else -1) * math.pi / n for i in g]
        m1 = box_mult_1d(n, phis[0])
        for j in range(1, d): m1 = np.multiply.outer(m1, box_mult_1d(n, phis[j]))
        M_arrays.append(m1)
        if mode != "E2_torus":
            m3 = box_mult_1d(n, 3.0 * phis[0])
            for j in range(1, d): m3 = np.multiply.outer(m3, box_mult_1d(n, 3.0 * phis[j]))
            M3_arrays.append(m3)

    B_mult = box_mult_1d(n, 0.0)
    for j in range(1, d): B_mult = np.multiply.outer(B_mult, box_mult_1d(n, 0.0))

    # Pair indexing arrays for fast vectorization
    pos_idx = tuple(np.array([p[0][j] for p in pairs]) for j in range(d))
    neg_idx = tuple(np.array([p[1][j] for p in pairs]) for j in range(d))
    N_tot = n ** d
    G_cnt = len(grid)

    def obj_and_grad(x):
        f_hat = np.zeros((n,) * d, dtype=complex)
        f_hat[(0,) * d] = M
        z = x[0::2] + 1j * x[1::2]
        f_hat[pos_idx] = z
        f_hat[neg_idx] = np.conj(z)

        loss = 0.0
        grad_fhat = np.zeros((n,) * d, dtype=complex) # dL / d(conj(f_hat)) * 2? Let's use Wirtinger: dL = 2 Re sum (G * conj(df_hat))

        if mode == "E2_torus":
            S = np.real(np.fft.ifftn(f_hat * B_mult))
            for m1 in M_arrays:
                u = np.fft.ifftn(f_hat * m1)
                r = np.abs(u)**2 - S # real!
                loss += np.sum(r**2) / G_cnt
                # dr = 2 Re(conj(u) du) - dS
                # d(sum r^2) = 2 sum r (2 Re(conj(u) du) - dS)
                # In Fourier: sum g(x) conj(h(x)) = (1/N) sum g_hat conj(h_hat)
                # Here du = ifftn(df_hat * m1), dS = ifftn(df_hat * B_mult)
                # sum 2 r (u conj(du) + conj(u) du) -> gradient wrt f_hat:
                # Let A = 2 * r * u, B_term = -r
                # d(loss) = (2/G_cnt) Re sum_x (2 r u conj(du) - r conj(dS))
                # = (2 / (G_cnt * N)) Re sum_xi (fft(2 r u) conj(m1) - fft(r) conj(B_mult)) conj(df_hat)
                g_hat = (np.fft.fftn(2.0 * r * u) * np.conj(m1) - np.fft.fftn(r) * np.conj(B_mult)) / (G_cnt * N_tot)
                grad_fhat += 2.0 * g_hat
        else:
            for m1, m3 in zip(M_arrays, M3_arrays):
                u1 = np.fft.ifftn(f_hat * m1)
                u3 = np.fft.ifftn(f_hat * m3)
                r = u1**3 - u3
                loss += np.sum(np.abs(r)**2) / G_cnt
                # d(|r|^2) = 2 Re(r conj(dr)) = 2 Re(r (3 conj(u1)^2 conj(du1) - conj(du3)))
                # Wait: sum (3 r conj(u1)^2) conj(du1) = (1/N) sum fft(3 r conj(u1)^2) conj(m1) conj(df_hat)
                g_hat = (np.fft.fftn(3.0 * r * np.conj(u1)**2) * np.conj(m1) - np.fft.fftn(r) * np.conj(m3)) / (G_cnt * N_tot)
                grad_fhat += 2.0 * g_hat
            if mode == "E3_lov_parseval":
                # Parseval penalty: (||f||_2^2 - M)^2, ||f||_2^2 = sum |f_hat|^2 / N
                l2 = np.sum(np.abs(f_hat)**2).real / N_tot
                p_err = l2 - M
                loss += 10.0 * (p_err ** 2)
                grad_fhat += 10.0 * 2.0 * p_err * (2.0 * f_hat / N_tot)
            elif mode == "E3_lov_only":
                pass

        # Convert grad_fhat (where dL = Re sum grad_fhat * conj(df_hat)) to real vector x!
        # Since f_hat[pos] = a + i b, f_hat[neg] = a - i b:
        # Re(g_pos (da - i db) + g_neg (da + i db)) = Re(g_pos + g_neg) da + Im(g_pos - g_neg) db!
        gp = grad_fhat[pos_idx]
        gn = grad_fhat[neg_idx]
        grad = np.empty(nvars)
        grad[0::2] = np.real(gp + gn)
        grad[1::2] = np.imag(gp - gn)
        return float(loss), grad

    rng = np.random.default_rng(101)
    best_loss = 1e30
    best_f = None
    for r in range(restarts):
        x0 = rng.normal(0, M / math.sqrt(len(pairs) + 1), size=nvars)
        res = minimize(obj_and_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": 600, "ftol": 1e-14, "gtol": 1e-10})
        if res.fun < best_loss:
            best_loss = res.fun
            f_hat = build_fhat_from_x(res.x, n, d, M, pairs)
            best_f = np.real(np.fft.ifftn(f_hat))
    return best_loss, best_f

print("\n=== Minimizing EXACT Torus-Averaged E2_torus(f) & E3_torus(f) on Z_Lov (NO extra Parseval!) ===")
for name, n, d, M in [("C_5^2 (M=5)", 5, 2, 5.0), ("C_7^2 (M=theta^2)", 7, 2, theta7**2), ("C_7^3 (M=theta^3)", 7, 3, theta7**3)]:
    l2, f2 = optimize_on_zlov(n, d, M, mode="E2_torus", restarts=3)
    f2_l2 = float(np.sum(f2**2))
    print(f"E2_torus  on {name:18s}: min_loss={l2:10.4f}, loss/M={l2/M:8.4f}, ||f||_2^2/M={f2_l2/M:.4f}, min(f)={np.min(f2):.3f}, max(f)={np.max(f2):.3f}")

for name, n, d, M in [("C_5^2 (M=5)", 5, 2, 5.0), ("C_7^2 (M=theta^2)", 7, 2, theta7**2), ("C_7^3 (M=theta^3)", 7, 3, theta7**3)]:
    l3, f3 = optimize_on_zlov(n, d, M, mode="E3_torus", restarts=3)
    f3_l2 = float(np.sum(f3**2))
    print(f"E3_torus  on {name:18s}: min_loss={l3:10.4f}, loss/M={l3/M:8.4f}, ||f||_2^2/M={f3_l2/M:.4f}, min(f)={np.min(f3):.3f}, max(f)={np.max(f3):.3f}")

for name, n, d, M in [("C_5^2 (M=5)", 5, 2, 5.0), ("C_7^2 (M=theta^2)", 7, 2, theta7**2), ("C_7^3 (M=theta^3)", 7, 3, theta7**3)]:
    ll, fl = optimize_on_zlov(n, d, M, mode="E3_lov_parseval", restarts=3)
    dec = E3_lov_exact(fl)
    print(f"E3_lov+P  on {name:18s}: min_loss={ll:10.4f}, E3_lov={dec['E3_lov']:8.4f}, leak2={dec['leak2']:8.4f} ({100*dec['leak2']/(dec['E3_lov']+1e-12):.1f}%), nonleak={dec['nonleak']:8.4f}, E3_lov/M={dec['E3_lov']/M:.4f}")
