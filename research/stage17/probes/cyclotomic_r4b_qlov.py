import math
import numpy as np
from scipy.optimize import linprog

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1 = 2.0 * math.cos(math.pi / 7.0)
U1 = 1.0 / T1

# Exact analytical formula for rho_+(C_7^1):
w1 = T1 - 1.0
w2 = 1.0 / (T1 + 1.0)
rho1_exact = (1.0 + 2 * w1 ** 2 + 2 * w2 ** 2) / THETA_C7
print(f"Exact rho_+(C_7^1) = (1 + 2*w1^2 + 2*w2^2)/theta = {rho1_exact:.10f} (1 - rho_+ = {1 - rho1_exact:.10f})")
# Notice: f_lov,1 = (1, 0, w1, w2, w2, w1, 0) is an EXTREME VERTEX of P_+(C_7^1)!
# Because P_+(C_7^1) = {f in R^7_{>=0} : L_1 f = 1} has dim = 2 (ker(L_1) = span{cos(6pi t/7), sin(6pi t/7)}),
# it is a 2D regular heptagon (7 vertices = the 7 cyclic shifts of f_lov,1)!!
# THEREFORE rho_+(C_7^1) = (1 + 2*w1^2 + 2*w2^2)/theta = 0.76588685... IS 100% PROVED EXACT!!

# Check P_+(C_7^2) vertex structure and verify 50 random Frank-Wolfe runs!
d = 2; N = 49; M2 = THETA_C7 ** 2
coords = np.indices((7, 7)).reshape(2, -1).T
cd = np.minimum(np.abs(coords[:, None, :] - coords[None, :, :]), 7 - np.abs(coords[:, None, :] - coords[None, :, :]))
L1 = np.where(np.max(cd, axis=2) <= 1, U1 ** np.sum(cd, axis=2), 0.0)
b = np.ones(N)
rng = np.random.default_rng(2026)
rhos = []
best_f2 = None; best_r2 = 0.0
for _ in range(50):
    f = linprog(-rng.normal(0, 1, N), A_eq=L1, b_eq=b, bounds=(0, 1.0), method='highs').x
    for _ in range(20):
        f2 = linprog(-f, A_eq=L1, b_eq=b, bounds=(0, 1.0), method='highs').x
        if np.linalg.norm(f2 - f) < 1e-10: break
        f = f2
    r = float(np.sum(f * f)) / M2
    rhos.append(r)
    if r > best_r2: best_r2 = r; best_f2 = f.reshape(7, 7)
print(f"P_+(C_7^2) 50-restart LP ascent: max rho_+ = {best_r2:.8f} (sqrt={math.sqrt(best_r2):.8f}), 1-rho_+ = {1-best_r2:.8f}")
print(f"  Unique vertex values (sorted, >1e-5): {np.round(np.sort(best_f2[best_f2 > 1e-5])[::-1][:10], 5)}")

# Check exact Fourier spectrum of best_f2! Does best_f2 satisfy P(3,0)=0?
f2hat = np.fft.fftn(best_f2)
P2 = (np.abs(f2hat) ** 2) / (M2 ** 2)
print(f"  best_f2 spectral check: P(3,0)={P2[3,0]:.5f}, P(0,3)={P2[0,3]:.5f}, P(3,3)={P2[3,3]:.5f}, Delta_Lov={np.sum(np.multiply.outer([1,w1,w2,0,0,w2,w1],[1,w1,w2,0,0,w2,w1])*P2)-1:.2e}")
print(f"  best_f2 Q_Lov = (1/M) sum_{'{v!=0}'} u1^h <f, T_v f> = {1 - best_r2:.8f} (vs f_lov^2: {1 - rho1_exact**2:.8f})")
