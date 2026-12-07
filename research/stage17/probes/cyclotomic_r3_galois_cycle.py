import math
import numpy as np
from scipy.optimize import linprog

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1 = 2.0 * math.cos(math.pi / 7.0)
T2 = 2.0 * math.cos(3.0 * math.pi / 7.0)
T3 = 2.0 * math.cos(5.0 * math.pi / 7.0)
U1, U2, U3 = 1.0 / T1, 1.0 / T2, 1.0 / T3
freqs = np.arange(7)

# Check all 3 orbits of the Chiral Galois Cubic Cycle: m in {1, 3, 5} -> 3m mod 14 in {3, 9=-5, 15=+1}!
# For ANY odd m in {1, 3, 5} (with r = (m+1)/2 in {1, 2, 3}):
#   tilde_m_m(k) = exp(-i m pi/14) * (1 + exp(i (m pi/7 + 2pi k/7)))
#   Note: tilde_m_m(k) * tilde_m_m(-k) = 2 cos(m pi/7) + 2 cos(2pi k/7) = t_r * lambda^(r)(k) !!
#   And tilde_m_m(0) = 2 cos(m pi / 14) (real!)
#   And tilde_m_{3m}(0) = exp(-i 3m pi / 14) * (1 + exp(i 3m pi / 7)) = 2 cos(3m pi / 14) (real!)
# Therefore, EXACT 3-ORBIT CHIRAL GALOIS CUBIC IDENTITY for ANY m in {1, 3, 5}:
#   (1/7^{2d}) sum_{a+b+c=0, !=0} tm_m(a) tm_m(b) tm_m(c) Shat(a)Shat(b)Shat(c)
#     = (2 cos(3m pi/14))^d M  -  (2 cos(m pi/14) / 7^{2/3})^{3d} M^3  -  3 * (2 cos(m pi/14))^d M * (t_r / 7^2)^d * (7^d M - (1+2u_r)^d M^2)
#   Wait: let's check the 1-zero term!
#   sum_{b != 0} lambda^(r)(b) |Shat(b)|^2 = 7^d * <L^(r) S, S> - lambda^(r)(0) M^2 = 7^d M - (1 + 2 u_r)^d M^2!
#   Multiply by 3 * (1/7^{2d}) * (2 cos(m pi/14))^d M * t_r^d:
#   Wait: t_r * (1 + 2 u_r) = t_r + 2 = (2 cos(m pi / 14))^2 !!
#   SO THE M^3 TERM IS: (1 - 3) * (2 cos(m pi/14))^{3d} M^3 / 7^{2d} = -2 * (2 cos(m pi/14))^{3d} M^3 / 7^{2d},
#   PLUS the M^2 term: -3 * (2 cos(m pi/14) * t_r / 7)^d M^2!
#   WAIT A SECOND! Check at m=1:
#   -3*(c1 * t1 / 7)^d M^2 + 2*(c1^3 / 49)^d M^3
#   Check! Earlier we had -(c1^3 / 49)^d M^3 (1 + 3 Delta) where 1 + Delta = theta^d / M = (7 t1 / (2+t1))^d / M = (7 t1 / c1^2)^d / M!
#   So (c1^3/49)^d M^3 * (1 + 3( (7 t1/c1^2)^d / M - 1 )) = (c1^3/49)^d M^3 * (-2) + 3 (c1 * t1 / 7)^d M^2!
#   IDENTICAL!! AND IT WORKS FOR ALL THREE GALOIS ORBITS m = 1, 3, 5!!

print("=== 1. VERIFY ALL 3 GALOIS ORBITS (m=1, 3, 5) OF CHIRAL CUBIC CYCLE ON C_7^2 (M=10) ===")
S2 = np.zeros((7, 7))
for p in [(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)]: S2[p] = 1.0
Shat2 = np.fft.fftn(S2)
ts = {1: T1, 3: T2, 5: T3}
for m in [1, 3, 5]:
    th = m * math.pi / 7.0
    tm1 = np.exp(-1j * th / 2) * (1.0 + np.exp(1j * (th + 2 * np.pi * freqs / 7.0)))
    tm_d = np.multiply.outer(tm1, tm1)
    Fh = tm_d * Shat2; Fh[0, 0] = 0.0
    lhs = np.sum((np.fft.ifftn(Fh) * 49) ** 3) / (49 ** 3)
    ub = float(np.real(np.sum((np.fft.ifftn(np.abs(Fh)) * 49) ** 3) / (49 ** 3)))
    c_m = 2.0 * math.cos(m * math.pi / 14.0)
    c_3m = 2.0 * math.cos(3 * m * math.pi / 14.0)
    M = 10.0; d = 2
    rhs = (c_3m ** d) * M - 3.0 * ((c_m * ts[m] / 7.0) ** d) * (M ** 2) + 2.0 * ((c_m ** 3 / 49.0) ** d) * (M ** 3)
    print(f"  C_7^2 m={m} (3m={3*m}): LHS={lhs.real:+.6f} (im={lhs.imag:.1e}) | RHS={rhs:+.6f} | err={abs(lhs-rhs):.2e} | UB/|RHS|={ub/abs(rhs):.4f}")

print("\n=== 2. TEST ALL 3 GALOIS ORBITS (m=1, 3, 5) ON D_opt(C_7^3) INTERIOR P_avg ===")
d = 3; n = 7; shape = (7, 7, 7); N = 343; M3 = THETA_C7 ** 3
coords = np.indices(shape)
Z3_mask = np.any((coords == 3) | (coords == 4), axis=0)
pairs = []; seen = set()
for idx in np.ndindex(shape):
    if not Z3_mask[idx] or idx in seen: continue
    nidx = tuple((-c) % 7 for c in idx)
    seen.add(idx); seen.add(nidx); pairs.append((idx, nidx))
K = len(pairs)
shifts = []; seen_s = set()
for e in np.ndindex((3, 3, 3)):
    ev = tuple(c - 1 for c in e); neg = tuple(-c for c in ev)
    if ev not in seen_s and neg not in seen_s: seen_s.add(ev); shifts.append(ev)
A_eq = np.zeros((len(shifts), K)); b_eq = np.zeros(len(shifts))
for si, z in enumerate(shifts):
    b_eq[si] = (N / M3 - 1.0) if all(c == 0 for c in z) else -1.0
    for ki, (xi, _) in enumerate(pairs):
        A_eq[si, ki] = 2.0 * math.cos(2.0 * math.pi * sum(xi[j] * z[j] for j in range(3)) / 7.0)
rng = np.random.default_rng(7)
verts = []
for _ in range(25):
    rr = linprog(rng.normal(0, 1, K), A_eq=A_eq, b_eq=b_eq, bounds=(0, 1.0), method='highs')
    if rr.success: verts.append(rr.x)
p_avg = np.mean(verts, axis=0)
P = np.zeros(shape); P[0, 0, 0] = 1.0
for ki, (xi, nxi) in enumerate(pairs): P[xi] = p_avg[ki]; P[nxi] = p_avg[ki]
amp = M3 * np.sqrt(P)

for m in [1, 3, 5]:
    th = m * math.pi / 7.0
    tm1 = np.abs(1.0 + np.exp(1j * (th + 2 * np.pi * freqs / 7.0)))
    tm_d = np.multiply.outer(np.multiply.outer(tm1, tm1), tm1)
    Fh = tm_d * amp; Fh[0, 0, 0] = 0.0
    ub = float(np.real(np.sum((np.fft.ifftn(Fh) * N) ** 3) / (N ** 3)))
    c_m = 2.0 * math.cos(m * math.pi / 14.0)
    c_3m = 2.0 * math.cos(3 * m * math.pi / 14.0)
    rhs = (c_3m ** d) * M3 - 3.0 * ((c_m * ts[m] / 7.0) ** d) * (M3 ** 2) + 2.0 * ((c_m ** 3 / 49.0) ** d) * (M3 ** 3)
    print(f"  D_opt(C_7^3) P_avg, orbit m={m}: |RHS|={abs(rhs):9.4f} | UB={ub:9.4f} | UB/|RHS|={ub/abs(rhs):.4f}")
