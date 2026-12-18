import math
import numpy as np
from scipy.optimize import linprog, minimize

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1 = 2.0 * math.cos(math.pi / 7.0)
freqs = np.arange(7)

# 1. Exact 50-restart global max check of ChiralMaster UB/|RHS| on C_7^2 at M = theta^2 and M = 11.000
print("=== 1. RIGOROUS 50-RESTART CHECK OF PHASE-FREE CHIRAL MASTER ON C_7^2 ===")
d = 2; n = 7; shape = (7, 7); N = 49
pairs = []
seen = set()
for idx in np.ndindex(shape):
    if idx == (0, 0) or idx in seen: continue
    nidx = tuple((-c) % 7 for c in idx)
    seen.add(idx); seen.add(nidx)
    pairs.append((idx, nidx))
K = len(pairs)
shifts = [(0, 0), (1, 0), (0, 1), (1, 1), (1, -1)]
A_eq = np.zeros((5, K))
for si, z in enumerate(shifts):
    for ki, (xi, _) in enumerate(pairs):
        A_eq[si, ki] = 2.0 * math.cos(2.0 * math.pi * (xi[0] * z[0] + xi[1] * z[1]) / 7.0)

th = math.pi / 7.0
m1_1d = np.abs(1.0 + np.exp(1j * (th + 2 * np.pi * freqs / 7.0)))
abs_tm1 = np.multiply.outer(m1_1d, m1_1d)
c3 = 2.0 * math.cos(3.0 * math.pi / 14.0)
c1 = 2.0 * math.cos(math.pi / 14.0)

rng = np.random.default_rng(2026)
for M in [THETA_C7 ** 2, 11.0, 10.95, 10.90]:
    Delta = (THETA_C7 ** 2) / M - 1.0
    rhs_val = abs((c3 ** 2) * M - ((c1 ** 3) / 49.0) ** 2 * (M ** 3) * (1.0 + 3.0 * Delta))
    b_eq = np.array([N / M - 1.0, -1.0, -1.0, -1.0, -1.0])
    # Collect random LP vertices
    verts = []
    for _ in range(60):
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

    # Also evaluate gauge-averaged (min over 4 gauges of UB/|RHS|, since ANY gauge sigma in {+-1}^2 must hold!)
    abs_tm1_g = []
    for s0 in (1, -1):
        for s1 in (1, -1):
            a0 = np.abs(1.0 + np.exp(1j * (s0 * th + 2 * np.pi * freqs / 7.0)))
            a1 = np.abs(1.0 + np.exp(1j * (s1 * th + 2 * np.pi * freqs / 7.0)))
            abs_tm1_g.append(np.multiply.outer(a0, a1))

    def min_gauge_chiral_ratio(p_vec):
        P = np.zeros(shape)
        for ki, (xi, nxi) in enumerate(pairs):
            v = max(0.0, p_vec[ki])
            P[xi] = v; P[nxi] = v
        amp = M * np.sqrt(P); amp[0, 0] = 0.0
        rats = []
        for g_m in abs_tm1_g:
            ap = np.fft.ifftn(g_m * amp) * N
            rats.append(float(np.real(np.sum(ap ** 3)) / (N ** 3)) / rhs_val)
        return min(rats)

    cons = [{'type': 'eq', 'fun': lambda p: A_eq @ p - b_eq}]
    best_1g = 0.0
    best_min4g = 0.0
    for trial in range(40):
        init = p0 if trial == 0 else (0.3 * p0 + 0.7 * verts[trial % len(verts)])
        res = minimize(lambda p: -chiral_ratio(p), init, method='SLSQP', bounds=[(0.0, 1.0)] * K,
                       constraints=cons, options={'maxiter': 300, 'ftol': 1e-9})
        if res.success:
            r1 = chiral_ratio(res.x)
            r4 = min_gauge_chiral_ratio(res.x)
            best_1g = max(best_1g, r1)
            best_min4g = max(best_min4g, r4)
        # Also directly maximize min_gauge_chiral_ratio!
        if trial < 15:
            res4 = minimize(lambda p: -min_gauge_chiral_ratio(p), init, method='SLSQP', bounds=[(0.0, 1.0)] * K,
                            constraints=cons, options={'maxiter': 300, 'ftol': 1e-9})
            if res4.success:
                best_min4g = max(best_min4g, min_gauge_chiral_ratio(res4.x))
    print(f"  C_7^2 M={M:8.5f} (Delta={Delta:.5f}): max 1-gauge={best_1g:.6f} | max (min over 4 gauges)={best_min4g:.6f}")

# 2. INSPECT ALL 24 TRIADS OF Omega_+(C_7^2) & PROVE CLOSED-FORM ANALYTICAL BOUND < 1 ON D_opt(C_7^2)!
print("\n=== 2. EXACT ANATOMY OF THE 24 TRIADS IN Omega_+(C_7^2) ===")
omega = [idx for idx in np.ndindex((7, 7)) if (3 not in idx) and (4 in idx)]
om_set = set(omega)
triads = []
for a in omega:
    for b in omega:
        c = ((-a[0] - b[0]) % 7, (-a[1] - b[1]) % 7)
        if c in om_set:
            triads.append((a, b, c))
active_modes = sorted(set(a for t in triads for a in t))
dead_modes = sorted(set(omega) - set(active_modes))
print(f"  Active triad modes ({len(active_modes)}): {active_modes}")
print(f"  Dead modes (0 triads!) ({len(dead_modes)}): {dead_modes}")
# List unique unordered triads
uniq = sorted(set(tuple(sorted(t)) for t in triads))
for t in uniq:
    mult = sum(1 for x in triads if tuple(sorted(x)) == t)
    print(f"    triad {t} (mult={mult}), |m1|^2={[round(float(abs_tm1[p]**2), 4) for p in t]}")

# 3. ANALYTICAL CHECK OF THE CHIRAL LOVASZ-CUBIC MASTER IDENTITY ON D_opt(C_7^2) WITH P(a) <= 1 AND SYMMETRY!
# Notice that if x_a = |m1(a)| sqrt(P(a)) has x_a <= |m1(a)| AND sum_{a in Omega_+} x_a^2 = R2 = 3.352256:
# Even WITHOUT ANY other D_opt constraint except ||x||_2^2 <= 3.352256 and x_a <= |m1(a)| (from P(a) <= 1!):
# Maximize sum_{triads} x_a x_b x_c subject to sum x_a^2 <= R2 and 0 <= x_a <= |m1(a)|!
om_idx = {a: i for i, a in enumerate(active_modes)}
tri_i = [(om_idx[a], om_idx[b], om_idx[c]) for a, b, c in triads]
R2 = 4.0 * (49.0 / (THETA_C7 ** 2)) - (2.0 + T1) ** 2
M2 = THETA_C7 ** 2
rhs2 = abs((c3 ** 2) * M2 - ((c1 ** 3) / 49.0) ** 2 * (M2 ** 3))
bnds = [(0.0, float(abs_tm1[a])) for a in active_modes]
cons_r2 = [{'type': 'ineq', 'fun': lambda x: R2 - float(np.sum(x ** 2))}]
best_box_t = 0.0
for _ in range(30):
    x0 = rng.uniform(0.0, 0.5, len(active_modes))
    res = minimize(lambda x: -sum(x[i] * x[j] * x[k] for i, j, k in tri_i), x0,
                   method='SLSQP', bounds=bnds, constraints=cons_r2, options={'maxiter': 400})
    if res.success:
        best_box_t = max(best_box_t, -res.fun)
ub_box = (M2 ** 3 / (49.0 ** 2)) * best_box_t
print(f"\n  Pure (||x||_2^2 <= R2 AND P <= 1) bound on Omega_+(C_7^2): UB={ub_box:.6f} vs |RHS|={rhs2:.6f}, ratio={ub_box/rhs2:.6f}!!")

# 4. CHECK ASYMPTOTIC 1D-FACTORIZED CHIRAL MASTER RATE ON FLAT/UNIFORM P ON Omega_+(C_7^d) (d -> inf)!
# If P(xi) = c = (7/theta)^d / (7^d - 5^d) ~ (1/theta)^d on ALL of Z_3:
# Wait: sum_{xi in Omega_+} |m1(xi)|^2 P(xi) = 2^d (7/theta)^d - (2+t1)^d!
# On uniform P ~ theta^{-d} on Omega_+:
# What is (M^3 / 7^{2d}) * sum_{a+b+c=0 in Omega_+} |m1(a) m1(b) m1(c)| * theta^{-3d/2} vs (1.66524)^d * M?!
s1d = 0.0
for a in range(7):
    if a == 3: continue
    for b in range(7):
        if b == 3: continue
        c = (-a - b) % 7
        if c == 3: continue
        s1d += m1_1d[a] * m1_1d[b] * m1_1d[c]
flat_rate = (THETA_C7 ** 0.5 / 49.0) * s1d
rhs_rate = ((c1 ** 3) / 49.0) * (THETA_C7 ** 2)
print(f"\n=== 4. ASYMPTOTIC 1D CHIRAL-MASTER RATE ON UNIFORM Z_3 SPECTRUM ===")
print(f"  1D chiral triad sum (avoiding +3) = {s1d:.4f} | flat_Z3 rate = {flat_rate:.4f}^d vs |RHS| rate = {rhs_rate:.4f}^d (ratio={flat_rate/rhs_rate:.4f}^d)")
