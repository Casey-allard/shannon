import math, cmath
import numpy as np
from scipy.optimize import minimize

print("==========================================================")
print("PROBE 1: Flat U(1)-Bundle Lovasz Number on Ind(C_5), Ind(C_7), Ind(C_7^c)")
print("==========================================================")

def flat_lovasz_cycle(n):
    # Flat U(1) connection on Ind(C_n):
    # For C_5: edges (a, a+2) have phase e^{i phi}. No triangles!
    # For C_7: edges (a, a+2) have e^{i phi}, (a, a+4) = e^{2 i phi} => (a, a+3) = e^{-2 i phi}.
    # Wait: for general odd n, Ind(C_n) is a clique-complex of C_n^c!
    # Let's check exact flat condition on C_n^c:
    # For n=5: dist 2 only -> U_{a, a+2} = e^{i phi}.
    # For n=7: dist 2 -> e^{i phi}, dist 3 -> e^{-2 i phi} (since {a, a+2, a+4} is indep => U_{a,a+4}=e^{2i phi}).
    def max_eig(params):
        phi, r, psi = params
        eigs = []
        for k in range(n):
            val = 1.0 + 2.0 * r * math.cos(2 * math.pi * k / n + psi)
            if n == 5:
                val += 2.0 * math.cos(4 * math.pi * k / n + phi)
            elif n == 7:
                val += 2.0 * math.cos(4 * math.pi * k / n + phi) + 2.0 * math.cos(6 * math.pi * k / n - 2 * phi)
            eigs.append(val)
        return max(eigs)

    best = 999.0
    best_p = None
    for phi0 in np.linspace(0, 2 * math.pi, 29):
        for r0 in [-1.5, -0.8, 0.0, 0.8]:
            for psi0 in np.linspace(0, 2 * math.pi, 13):
                res = minimize(max_eig, [phi0, r0, psi0], method="Nelder-Mead", options={"maxiter": 2000})
                if res.fun < best:
                    best = res.fun
                    best_p = res.x
    print(f"C_{n}: flat-bundle U(1) Lovasz min lambda_max = {best:.6f} (alpha={n//2}, lovasz={(n*math.cos(math.pi/n))/(1+math.cos(math.pi/n)):.6f})")
    print(f"   optimal params (phi, r, psi) = ({best_p[0]:.5f}, {best_p[1]:.5f}, {best_p[2]:.5f}), holonomy 7*phi/pi = {n*best_p[0]/math.pi:.4f}")

flat_lovasz_cycle(5)
flat_lovasz_cycle(7)

# Check H^1(Ind(C_7^2); Z) / Z_7^2-equivariant flat U(1) bundles on Ind(C_7^2) AND Ind(C_5^2)!
print("\n=== Checking Z_n^2-equivariant flat U(1) bundles on Ind(C_n^2) ===")
def check_equivariant_flat_torus(n, d=2):
    # Non-edges of C_n^d: displacements v != 0 with max_i d_Cn(0, v_i) >= 2.
    # A Z_n^d-invariant U(1) connection assigns angle theta(v) in R/2piZ to each non-edge v,
    # with theta(-v) = -theta(v).
    # Flatness on every independent triangle {0, u, v} (where u, v, v-u are all non-edges) requires:
    # theta(u) + theta(v - u) - theta(v) == 0 (mod 2pi).
    # Equivalently, let's find the kernel of the boundary map over R (H^1_inv(Ind(C_n^d); R))
    # AND over Z (torsion!) by building the matrix of triangle constraints modulo exact coboundaries!
    # Wait: for a Z_n^d-invariant connection, ANY exact coboundary phi(x) - phi(y) that is invariant must be linear:
    # wait: phi(x) = <a, x> mod 2pi? No, phi: Z_n^d -> R/2piZ has phi(x+v) - phi(x) independent of x iff phi is a homomorphism Z_n^d -> R/2piZ (which only gives discrete multiples of 2pi/n!).
    # Wait: over R (continuous deformations theta(v) in R with theta(-v) = -theta(v)), there are NO continuous exact invariant coboundaries!
    def is_nonedge(v):
        return any(min(c % n, n - (c % n)) >= 2 for c in v)
    verts = list(np.ndindex(*([n] * d)))
    nonedges = [v for v in verts if any(c != 0 for c in v) and is_nonedge(v)]
    # Pair up v and -v
    pos_ne = []
    ne_idx = {}
    for v in nonedges:
        mv = tuple((-c) % n for c in v)
        if v < mv:
            ne_idx[v] = (len(pos_ne), +1)
            ne_idx[mv] = (len(pos_ne), -1)
            pos_ne.append(v)
    m = len(pos_ne)
    rows = []
    for u in nonedges:
        for v in nonedges:
            if u < v:
                diff = tuple((v[i] - u[i]) % n for i in range(d))
                if is_nonedge(diff):
                    row = np.zeros(m)
                    iu, su = ne_idx[u]
                    idiff, sdiff = ne_idx[diff]
                    iv, sv = ne_idx[v]
                    row[iu] += su
                    row[idiff] += sdiff
                    row[iv] -= sv
                    rows.append(row)
    M = np.array(rows) if rows else np.zeros((0, m))
    rank = np.linalg.matrix_rank(M) if len(rows) else 0
    print(f"C_{n}^{d}: #nonedge pairs = {m}, #triangles = {len(rows)}, rank over R = {rank}, continuous flat H^1_inv dim = {m - rank}")
    # Also check Z_2 torsion (mod 2 rank)!
    if len(rows):
        M2 = (np.abs(M).astype(int)) % 2
        # Gaussian elimination over GF(2)
        A = M2.copy()
        r = 0
        for col in range(m):
            piv = None
            for i in range(r, A.shape[0]):
                if A[i, col]:
                    piv = i
                    break
            if piv is None:
                continue
            A[[r, piv]] = A[[piv, r]]
            for i in range(A.shape[0]):
                if i != r and A[i, col]:
                    A[i] ^= A[r]
            r += 1
        print(f"   rank over GF(2) = {r}, GF(2) flat H^1_inv dim = {m - r}")

check_equivariant_flat_torus(5, 1)
check_equivariant_flat_torus(7, 1)
check_equivariant_flat_torus(5, 2)
check_equivariant_flat_torus(7, 2)

print("\n==========================================================")
print("PROBE 2: Chiral Hilbert-Spin Semigroup (U_theta S)^m = U_{m theta} S")
print("==========================================================")

def build_U_theta_mult(n, d, thetas):
    # Multiplier lambda_theta(xi) = prod_j cos(theta_j - pi*xi_j/n) / cos(pi*xi_j/n)
    # Wait: with DFT exp(-2pi i k x / n), let's check exact sign of (T_j S)(z) = sum_{r=1}^{n-1} (-1)^r S(z - r e_j)
    # Check 1D: f(z) + f(z-1) = S(z) => (1 + w^{-k}) f_hat(k) = S_hat(k), where w = exp(2pi i / n)
    # Wait: numpy fft uses exp(-2pi i k x / n), so shift by -1 multiplies by exp(-2pi i k / n)!
    # Then (f(z) - f(z-1))_hat = (1 - exp(-2pi i k/n)) / (1 + exp(-2pi i k/n)) * S_hat(k)
    # = (exp(i pi k/n) - exp(-i pi k/n)) / (exp(i pi k/n) + exp(-i pi k/n)) * S_hat(k)
    # = +i tan(pi k / n) * S_hat(k)!
    # Therefore (cos theta + i sin theta * T) has multiplier: cos(theta) - sin(theta) * tan(pi k / n)
    # = cos(theta + pi k / n) / cos(pi k / n)!
    # Let's build 1D multipliers directly from exact real-space T_1!
    t1 = np.zeros(n)
    for r in range(1, n):
        t1[r] = (-1) ** r
    t1_hat = np.fft.fft(t1)
    # Verify t1_hat matches +i tan(pi k / n)
    m1 = [math.cos(th) + 1j * math.sin(th) * t1_hat for th in thetas]
    mult = m1[0]
    for j in range(1, d):
        mult = np.multiply.outer(mult, m1[j])
    return mult

def apply_U_theta(S, thetas):
    n = S.shape[0]
    d = S.ndim
    mult = build_U_theta_mult(n, d, thetas)
    return np.fft.ifftn(np.fft.fftn(S) * mult)

def box_cover(f):
    # S(z) = sum_{u in {0,1}^d} f(z - u)
    S = f.copy()
    for axis in range(f.ndim):
        S = S + np.roll(S, 1, axis=axis)
    return S

# Test on C_5^2 (I_5, M=5) and C_7^2 (M=10)
f_c5_2 = np.zeros((5, 5))
for t in range(5):
    f_c5_2[t, (2 * t) % 5] = 1.0
S_c5_2 = box_cover(f_c5_2)

f_c7_2 = np.zeros((7, 7))
pts10 = [(0, 0), (3, 1), (5, 1), (1, 2), (4, 3), (6, 3), (2, 4), (4, 5), (6, 5), (2, 6)]
for x, y in pts10:
    f_c7_2[x, y] = 1.0
S_c7_2 = box_cover(f_c7_2)

for name, S in [("C_5^2 (M=5)", S_c5_2), ("C_7^2 (M=10)", S_c7_2)]:
    th = [0.37, -0.51]
    U1 = apply_U_theta(S, th)
    U2 = apply_U_theta(S, [2 * t for t in th])
    U3 = apply_U_theta(S, [3 * t for t in th])
    err_mod = np.max(np.abs(np.abs(U1) - S))
    err_m2 = np.max(np.abs(U1**2 - U2))
    err_m3 = np.max(np.abs(U1**3 - U3))
    print(f"{name}: max||U_th S|-S|={err_mod:.2e}, max|(U_th S)^2 - U_2th S|={err_m2:.2e}, max|(U_th S)^3 - U_3th S|={err_m3:.2e}")

# Now test on Lovasz product f_lov^d, Bernoulli, and Ghost on C_7^d (d=2, 3, 4)!
print("\n=== Testing Chiral Hilbert-Spin defects on Adversaries (d=2,3,4) ===")
# Lovasz optimal f_lov on C_7: theta = 3.3176672, f_lov = (theta/7) * (1 + ...)?
# Wait: Lovasz umbrella gives a PSD Gram matrix X, with autocorrelation f*f_tilde = (M/7^d) * ...
# Better: check on the Stage 15/16 spectral adversaries directly in Fourier space!
# For a real signal f (with S = B_d f), let's test:
# 1. Exact Lovasz-profile fractional f_lov (with B_1 f_lov = const? No, f_lov(x) = theta/7 uniform -> S = 2*theta/7 uniform, trivial)
#    Wait: what IS Stage 16's f_lov^d? In Stage 16, f_lov is the autocorrelation profile f_lov(0)=1, f_lov(+-1)=0, f_lov(+-2)=..., wait:
#    Let's test: (a) Bernoulli(p = (theta/7)^d) indicator f, S = B_d f;
#    (b) Stage 16 Ghost spectrum |S_hat(xi)|^2 with random Hermitian phases!
theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
rng = np.random.default_rng(42)

for d in [2, 3, 4]:
    # 1. Bernoulli f with density (theta7/7)^d
    p = (theta7 / 7.0) ** d
    f_bern = (rng.random((7,) * d) < p).astype(float)
    S_bern = box_cover(f_bern)
    M_bern = np.sum(f_bern)
    th = [math.pi / 2] * d # pure top spin T_{[d]} S!
    U_top = apply_U_theta(S_bern, th)
    # Wait: at th = pi/2, U_{pi/2} S = i^d * sigma_{[d]}
    # Check ||T_{[d]} S||_inf vs 1, and L4/L2 ratio!
    max_amp = np.max(np.abs(U_top))
    l2 = np.sum(np.abs(U_top)**2)
    l4 = np.sum(np.abs(U_top)**4)
    # Also check chiral cubic sum at th = (pi/6, ..., pi/6): for true IS, sum (U_{pi/6} S)^3 = 0,
    # and at th = (-pi/14, ..., -pi/14), sum (U_th S)^3 / (cos(3*pi/14)^d * 2^d * M) == 1.0!
    th_ch = [-math.pi / 14] * d
    U_ch = apply_U_theta(S_bern, th_ch)
    rhs_ch = (math.cos(3 * math.pi / 14) ** d) * np.sum(S_bern)
    ratio_ch = np.real(np.sum(U_ch**3)) / (rhs_ch + 1e-12)
    print(f"Bernoulli d={d} (M={int(M_bern)}): max|T_[d]S|={max_amp:.3f} (IS=1.0), L4/L2={l4/(l2+1e-12):.3f} (IS=1.0), chiral_cubic_ratio={ratio_ch:.3f} (IS=1.0)")

    # 2. Stage 15/16 Ghost: p_1D = (0.7, 0.1, 0.1, 0.1) for |k|=0,1,2,3 (Wait: p_0=0.7, p_{+-1}=0.1, p_{+-2}=0.1, p_{+-3}=0.1 => sum = 0.7+0.2+0.2+0.2? No, 0.7 + 3*0.1 = 1.0 per orbit! So each +-k gets 0.05!)
    # Let's construct a Ghost S_hat with energy distributed as 0.7 on k=0, 0.05 on each +-1, +-2, +-3 + extra on {+-3}^d
    # Actually let's test the pure product Ghost p=(0.7, 0.05, 0.05, 0.05) + 50% mass on {+-3}^d with random Hermitian phases!
    shape = (7,) * d
    # Build random Hermitian phases
    noise = rng.standard_normal(shape)
    phases = np.fft.fftn(noise)
    phases = phases / (np.abs(phases) + 1e-12)
    # Build power spectrum P_S(xi) matching M = theta7^d:
    # sum |S_hat|^2 = 7^d * 2^d * M, and S_hat(0) = 2^d * M
    M_target = theta7 ** d
    S0 = (2 ** d) * M_target
    total_E = (7 ** d) * S0
    rem_E = total_E - S0**2
    # Put 20% of rem_E on {+-3}^d and 80% on product (0.7, 0.05, 0.05, 0.05)
    w1 = np.array([0.7, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05])
    W = w1.copy()
    for _ in range(d - 1):
        W = np.multiply.outer(W, w1)
    W[(0,) * d] = 0.0
    W = W / np.sum(W)
    # Add {+-3}^d weight
    top_mask = np.zeros(shape)
    for idx in np.ndindex(*shape):
        if all(c in (3, 4) for c in idx):
            top_mask[idx] = 1.0
    top_mask /= np.sum(top_mask)
    P_S = (0.5 * W + 0.5 * top_mask) * rem_E
    P_S[(0,) * d] = S0**2
    S_hat_ghost = np.sqrt(P_S) * phases
    S_hat_ghost[(0,) * d] = S0
    S_ghost = np.real(np.fft.ifftn(S_hat_ghost))
    U_top_g = apply_U_theta(S_ghost, th)
    print(f"Ghost     d={d} (M={M_target:.1f}): max|T_[d]S|={np.max(np.abs(U_top_g)):.2f} (IS=1.0), L2(T_[d]S)/L2(S)={np.sum(np.abs(U_top_g)**2)/np.sum(S_ghost**2):.2f} (IS=1.0)")
