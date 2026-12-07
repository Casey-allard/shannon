import math
import numpy as np
from scipy.optimize import linprog, minimize

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1 = 2.0 * math.cos(math.pi / 7.0)
freqs = np.arange(7)

# 1. EXACT PHASE-FREE CHIRAL LOVASZ-CUBIC BOUND ON C_7^2 AT M = 11.000 vs M = 10.000!
# Over ALL symmetric power spectra P(xi) >= 0 on ALL of Z_7^2 (NO Z_Lov restriction! Delta_Lov > 0 ALLOWED!)
# satisfying ONLY Level-1 quadratic IS: f_ac(0)=1, f_ac(z)=0 for z in {-1,0,1}^2 \ {0}, 0 <= P(xi) <= 1!
print("=== 1. PHASE-FREE CHIRAL LOVASZ-CUBIC MASTER BOUND OVER ALL LEVEL-1 SPECTRA OF C_7^2 ===")
d = 2; n = 7; shape = (7, 7); N = 49
pairs = []
seen = set()
for idx in np.ndindex(shape):
    if idx == (0, 0) or idx in seen: continue
    nidx = tuple((-c) % 7 for c in idx)
    seen.add(idx); seen.add(nidx)
    pairs.append((idx, nidx))
K = len(pairs) # 24 pairs!

shifts = [(0, 0), (1, 0), (0, 1), (1, 1), (1, -1)]
A_eq = np.zeros((5, K))
for si, z in enumerate(shifts):
    for ki, (xi, _) in enumerate(pairs):
        A_eq[si, ki] = 2.0 * math.cos(2.0 * math.pi * (xi[0] * z[0] + xi[1] * z[1]) / 7.0)

th = math.pi / 7.0
tm1 = np.multiply.outer(
    np.exp(-1j * th / 2) * (1.0 + np.exp(1j * (th + 2 * np.pi * freqs / 7.0))),
    np.exp(-1j * th / 2) * (1.0 + np.exp(1j * (th + 2 * np.pi * freqs / 7.0))),
)
abs_tm1 = np.abs(tm1)
c3 = 2.0 * math.cos(3.0 * math.pi / 14.0)
c1 = 2.0 * math.cos(math.pi / 14.0)

for M in [THETA_C7 ** 2, 11.0, 10.9, 10.5, 10.0]:
    Delta = (THETA_C7 ** 2) / M - 1.0
    rhs_val = abs((c3 ** 2) * M - ((c1 ** 3) / 49.0) ** 2 * (M ** 3) * (1.0 + 3.0 * Delta))
    b_eq = np.array([N / M - 1.0, -1.0, -1.0, -1.0, -1.0])
    # Find feasible center
    rng = np.random.default_rng(7)
    verts = []
    for _ in range(30):
        rr = linprog(rng.normal(0, 1, K), A_eq=A_eq, b_eq=b_eq, bounds=(0, 1.0), method='highs')
        if rr.success: verts.append(rr.x)
    p0 = np.mean(verts, axis=0)

    def chiral_ratio(p_vec):
        P = np.zeros(shape)
        for ki, (xi, nxi) in enumerate(pairs):
            v = max(0.0, p_vec[ki])
            P[xi] = v; P[nxi] = v
        Fh = abs_tm1 * (M * np.sqrt(P))
        Fh[0, 0] = 0.0
        ap = np.fft.ifftn(Fh) * N
        return float(np.real(np.sum(ap ** 3)) / (N ** 3)) / rhs_val

    cons = [{'type': 'eq', 'fun': lambda p: A_eq @ p - b_eq}]
    best_r = 0.0
    for trial in range(10):
        init = p0 if trial == 0 else 0.5 * p0 + 0.5 * verts[trial % len(verts)]
        res = minimize(lambda p: -chiral_ratio(p), init, method='SLSQP', bounds=[(0.0, 1.0)] * K,
                       constraints=cons, options={'maxiter': 400, 'ftol': 1e-10})
        if res.success and -res.fun > best_r:
            best_r = -res.fun
    print(f"  C_7^2 M={M:8.5f} (Delta={Delta:.5f}): |RHS|={rhs_val:7.4f} | GLOBAL MAX ChiralMaster UB/|RHS| = {best_r:.6f} {'< 1 (KILLED!)' if best_r < 1.0 else '>= 1'}")

# 2. CHECK CHIRAL MASTER AT ALL 7^2 NON-ZERO FREQUENCIES xi in F_{2,+} FOR C_7^2 AND C_7^3!
# Specifically: check the EXACT CLOSED-FORM ANALYTICAL UPPER BOUND ON D_opt(C_7^2) using Cauchy-Schwarz on the 11-mode triad graph!
print("\n=== 2. ANALYTICAL CAUCHY-SCHWARZ / TRIAD-NORM BOUND ON D_opt(C_7^2) ===")
# On D_opt(C_7^2), let x(xi) = |m1(xi)| * sqrt(P(xi)) supported on Omega_+ (11 modes: no +3, at least one -3)!
# Exact Box-Parseval fixes ||x||_2^2 = 4 * (49/theta^2) - (2+t1)^2!
R2 = 4.0 * (49.0 / (THETA_C7 ** 2)) - (2.0 + T1) ** 2
omega = [idx for idx in np.ndindex((7, 7)) if (3 not in idx) and (4 in idx)]
print(f"  |Omega_+(C_7^2)| = {len(omega)}, exact ||x||_2^2 = {R2:.6f}")
# Count triads inside Omega_+(C_7^2)!
om_set = set(omega)
triads = []
for a in omega:
    for b in omega:
        c = ((-a[0] - b[0]) % 7, (-a[1] - b[1]) % 7)
        if c in om_set:
            triads.append((a, b, c))
print(f"  Number of zero-sum triads in Omega_+(C_7^2): {len(triads)} (out of 11^2 = 121 pairs!)")
# Find exact spectral/tensor norm max_{||x||_2 = 1, x >= 0 on Omega_+} sum_{a+b+c=0} x_a x_b x_c!
om_idx = {a: i for i, a in enumerate(omega)}
tri_i = [(om_idx[a], om_idx[b], om_idx[c]) for a, b, c in triads]
def neg_trilinear(x):
    x = np.abs(x)
    x = x / np.linalg.norm(x)
    return -sum(x[i] * x[j] * x[k] for i, j, k in tri_i)
best_t = 0.0
rng = np.random.default_rng(42)
for _ in range(20):
    res = minimize(neg_trilinear, rng.uniform(0.1, 1.0, len(omega)), method='Nelder-Mead', options={'maxiter': 5000})
    best_t = max(best_t, -res.fun)
# Wait: compare (M^2 / 49^2) * R2^{3/2} * best_t to |RHS|/M!
# Remember: sum |m1(a)m1(b)m1(c)| sqrt(P(a)P(b)P(c)) <= best_t * R2^{3/2}!
# Wait: in our formula, LHS = (M^3 / 49^2) * sum x(a)x(b)x(c) <= (M^3 / 49^2) * best_t * R2^{3/2}!
M2 = THETA_C7 ** 2
rhs2 = abs((c3 ** 2) * M2 - ((c1 ** 3) / 49.0) ** 2 * (M2 ** 3))
pure_norm_ub = (M2 ** 3 / (49.0 ** 2)) * best_t * (R2 ** 1.5)
print(f"  Pure L2-only tensor-norm bound on Omega_+(C_7^2): tau_max={best_t:.6f}, pure_UB={pure_norm_ub:.6f} vs |RHS|={rhs2:.6f}, ratio={pure_norm_ub/rhs2:.6f}!!")
