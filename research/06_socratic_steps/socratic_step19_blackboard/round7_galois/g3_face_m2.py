"""Gamma-seat.  Anatomy of the theta^2-optimal Delsarte face of C_7 x C_7 and its Galois-orbit
(line) triples.  Finds: the tight frequency set, the range of each line triple over the face,
and a D_7-wr-S_2 symmetric face point whose line triples are as deep inside R_7 as possible."""
import itertools
import numpy as np
from scipy.optimize import linprog

n, m, h = 7, 2, 3
base = "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/round7_galois/"
pts = np.array(list(itertools.product(range(n), repeat=m)))
N = len(pts)
idx = {tuple(p): i for i, p in enumerate(pts)}
C = np.cos(2 * np.pi * (pts @ pts.T % n) / n) / N
th = n * np.cos(np.pi / n) / (1 + np.cos(np.pi / n))
zeros = [idx[d] for d in itertools.product([0, 1, n - 1], repeat=m) if any(d)]
# group: sign flips and swap acting on frequencies
def orbit_maps():
    maps = []
    for s1, s2, sw in itertools.product([1, -1], [1, -1], [0, 1]):
        perm = []
        for x in pts:
            y = np.array([s1 * x[0], s2 * x[1]]) % n
            if sw:
                y = y[::-1]
            perm.append(idx[tuple(y)])
        maps.append(np.array(perm))
    return maps
G = orbit_maps()
# orbit-reduced variables
orb_id = -np.ones(N, int)
orbits = []
for i in range(N):
    if orb_id[i] < 0:
        o = sorted(set(g[i] for g in G))
        for j in o:
            orb_id[j] = len(orbits)
        orbits.append(o)
K = len(orbits)
E = np.zeros((N, K))
for i in range(N):
    E[i, orb_id[i]] = 1
Cr = C @ E
A_eq = np.vstack([Cr[0], Cr[zeros], E[0]])
b_eq = np.r_[1.0, np.zeros(len(zeros)), th ** 2]
# Schrijver f >= 0
A_ub0 = -Cr
b_ub0 = np.zeros(N)
lines = []
seen = set()
for p in pts:
    if not any(p):
        continue
    first = next(x for x in p if x)
    rep = tuple((pow(int(first), -1, n) * p) % n)
    if rep not in seen:
        seen.add(rep)
        lines.append(np.array(rep))
R = np.load(base + "R7_region.npz")
A_R, b_in, b_out = R["A_in"], R["b_in"], R["b_out"]
# maximize the minimal inner-slack s over all lines (on the optimal face, symmetric points)
nv = K + 1
rows, rhs = [], []
for xi in lines:
    cols = [idx[tuple((t * xi) % n)] for t in range(1, h + 1)]
    for a, b in zip(A_R, b_in):
        row = np.zeros(nv)
        for t in range(h):
            row[:K] += a[t] * E[cols[t]]
        row[:K] -= b * E[0]
        row[K] = th ** 2  # a.P*p0 - b p0 + s*p0 <= 0  (p0 fixed = th^2)
        rows.append(row)
        rhs.append(0.0)
A_ub = np.vstack([np.c_[A_ub0, np.zeros(N)], np.array(rows)])
b_ub = np.r_[b_ub0, rhs]
c = np.zeros(nv)
c[K] = -1
res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=np.c_[A_eq, np.zeros(len(A_eq))], b_eq=b_eq,
              bounds=[(0, None)] * K + [(None, 1)], method="highs")
print("status", res.status, "max min-slack on optimal face (symmetric) =", -res.fun)
p = E @ res.x[:K]
print("value p(0) =", p[0], " theta^2 =", th ** 2)
print("support (orbit reps, p):")
for o in orbits:
    if p[o[0]] > 1e-10:
        print("  ", tuple(pts[o[0]]), "orbit size", len(o), "p =", f"{p[o[0]]:.12f}")
print("line triples P_t = p(t xi)/p(0):")
for xi in lines:
    P = np.array([p[idx[tuple((t * xi) % n)]] for t in range(1, h + 1)]) / p[0]
    print("  ", tuple(xi), np.round(P, 9), " inner slack", f"{(b_in - A_R @ P).min():.3e}")
# range of coordinate-line ratio p(0,3)/p(0) over the whole (non-symmetric) optimal face
A_eq_full = np.vstack([C[0], C[zeros], np.eye(N)[0]])
b_eq_full = np.r_[1.0, np.zeros(len(zeros)), th ** 2]
for sgn in [1, -1]:
    cc = np.zeros(N)
    cc[idx[(0, 3)]] = sgn
    r2 = linprog(cc, A_ub=-C, b_ub=np.zeros(N), A_eq=A_eq_full, b_eq=b_eq_full, bounds=(0, None),
                 method="highs")
    print(("min" if sgn > 0 else "max"), "p(0,3)/p(0) over optimal face:", sgn * r2.fun / th ** 2,
          " q^2 =", 1 / (4 * np.cos(np.pi / 7) ** 2))
np.save(base + "ghost_m2_symmetric.npy", p)
