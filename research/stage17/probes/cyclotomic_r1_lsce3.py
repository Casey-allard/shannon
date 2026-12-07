import numpy as np

t1 = 2 * np.cos(np.pi / 7)
t2 = 2 * np.cos(3 * np.pi / 7)
t3 = 2 * np.cos(5 * np.pi / 7)
u1, u2, u3 = 1.0 / t1, 1.0 / t2, 1.0 / t3
theta7 = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
ks = np.arange(7)
ws = [
    (1.0 + 2 * u1 * np.cos(2 * np.pi * ks / 7)) / (1.0 + 2 * u1),
    (1.0 + 2 * u2 * np.cos(2 * np.pi * ks / 7)) / (1.0 + 2 * u2),
    (1.0 + 2 * u3 * np.cos(2 * np.pi * ks / 7)) / (1.0 + 2 * u3),
]
us = [u1, u2, u3]

def check_3ch(name, abs_a, d, M):
    for r in range(3):
        w_d = np.array(1.0)
        for _ in range(d):
            w_d = np.multiply.outer(w_d, ws[r])
        Delta = (7.0 ** d) / (((1.0 + 2 * us[r]) ** d) * M) - 1.0
        abs_b = np.abs(w_d) * abs_a
        abs_b[(0,) * d] = 0.0
        conv_abs = np.fft.ifftn(np.fft.fftn(abs_b) * np.fft.fftn(abs_a)).real
        nz = (abs_a > 1e-12)
        nz[(0,) * d] = False
        min_rat = np.min(conv_abs[nz] / (abs(Delta) * abs_a[nz]))
        l2_rat = np.sqrt(np.sum(conv_abs[nz] ** 2)) / (abs(Delta) * np.sqrt(np.sum(abs_a[nz] ** 2)))
        print(f"  {name:30s} ch{r+1} (|D|={abs(Delta):8.3f}): min_pt={min_rat:8.4f}, L2_rat={l2_rat:8.4f}")

# Test on C_7^2 (M=10)
pts2 = [(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)]
S2 = np.zeros((7, 7))
for p in pts2: S2[p] = 1.0
check_3ch("C_7^2 (M=10, REAL)", np.abs(np.fft.fftn(S2)) / 10.0, 2, 10)

# Test on d=4 Ghosts (M=0.99 * theta7^4)
d = 4
M = 0.99 * (theta7 ** d)
Delta1 = (theta7 ** d) / M - 1.0
total_P_nz = (7 ** d) / M - 1.0
w1_d = np.array(1.0)
for _ in range(d): w1_d = np.multiply.outer(w1_d, ws[0])
coords = np.indices((7,) * d)
n3 = np.sum((coords == 3) | (coords == 4), axis=0)

p_s0_1d = np.array([0.7, 0.05, 0.05, 0.0, 0.0, 0.05, 0.05])
p_s0 = np.array(1.0)
for _ in range(d): p_s0 = np.multiply.outer(p_s0, p_s0_1d)
p_s0[(0,) * d] = 0.0
p_s0 *= Delta1 / np.sum(w1_d * p_s0)

for zname, mask in [("Ghost({+-3}^4)", n3 == d), ("Ghost_n3dm1", n3 == d - 1), ("sigma_flat(Z_3)", n3 >= 1)]:
    P_adv = p_s0.copy()
    P_adv[(0,) * d] = 1.0
    P_adv[mask] += (total_P_nz - np.sum(p_s0)) / np.sum(mask)
    check_3ch(f"d=4 p(0.7,0.1^3)+{zname}", np.sqrt(P_adv), d, M)

# Also test f_lov^4!
q_lov = np.array([1.0, 0.0, 0.0, 1.0/t1, 1.0/t1, 0.0, 0.0])
P_lov = np.array(1.0)
for _ in range(d): P_lov = np.multiply.outer(P_lov, q_lov)
check_3ch("d=4 f_lov^4 (exact)", np.sqrt(P_lov), d, theta7 ** d)
