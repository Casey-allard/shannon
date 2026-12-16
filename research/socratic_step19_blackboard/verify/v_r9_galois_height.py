"""Does the averaged Galois product formula ever bind on real near-optimal codes?
For each off-code x: P_x(t) = sum_k c_k(x) t^k (codewords c with x-c in {0,+-1}^n, Hamming distance k).
Norm N(x) = prod_j (P_x(t_j) - 1) is a nonzero integer for x not in C (computed exactly as a resultant-free integer
via the symmetric functions of t_j). Report: max P_x(t1) off code, how often |N| = 1, and the averaged height
H = mean over off-code x of sum_j log|P_x(t_j)-1|  (>= 0 always)."""
import itertools, math, collections
import numpy as np
r = np.roots([1, -2, -1, 1]); t1 = min(x.real for x in r if 0 < x.real < 1); t3 = max(x.real for x in r); t2 = min(x.real for x in r)
ts = (t1, t2, t3)
def norm_int(c):  # exact integer norm of P(t)-1 over Z[t]/(t^3-2t^2-t+1)
    # represent P(t)-1 mod minpoly as a0+a1 t+a2 t^2 with integer a_i, then norm via 3x3 multiplication matrix determinant
    red = {0: (1,0,0), 1: (0,1,0), 2: (0,0,1)}
    def tp(k):
        if k in red: return red[k]
        a = tp(k-1)  # multiply by t: t^3 = 2t^2 + t - 1
        b = (0, a[0], a[1]); b = (b[0] - a[2], b[1] + a[2], b[2] + 2*a[2]); red[k] = b; return b
    v = [-1, 0, 0]
    for k, ck in enumerate(c):
        if ck:
            e = tp(k); v = [v[i] + ck*e[i] for i in range(3)]
    M = []
    for basis in range(3):  # matrix of multiplication by v on basis 1,t,t^2
        col = [0,0,0]
        e = [0,0,0]; e[basis] = 1
        # multiply polynomial v by t^basis and reduce
        poly = [0]*5
        for i in range(3):
            poly[i+basis] += v[i]
        for k in (4, 3):
            a = poly[k]; poly[k] = 0
            poly[k-1] += 2*a; poly[k-2] += a; poly[k-3] -= a
        M.append(poly[:3])
    return round(np.linalg.det(np.array(M, dtype=float).T))
def analyse(code, n):
    C = set(code); stats = collections.Counter(); maxY1 = 0.0; heights = []; tight = 0; off = 0
    offs = [v for v in itertools.product((0, 1, 6), repeat=n) if any(v)]
    for x in itertools.product(range(7), repeat=n):
        if x in C: continue
        c = [0]*(n+1)
        for v in offs:
            y = tuple((x[i]-v[i]) % 7 for i in range(n))
            if y in C: c[sum(1 for a in v if a)] += 1
        off += 1
        if not any(c): heights.append(0.0); continue
        Y = [sum(ck*t**k for k, ck in enumerate(c)) for t in ts]
        maxY1 = max(maxY1, Y[0]); N = norm_int(c)
        assert N != 0 and abs(N - np.prod([y-1 for y in Y])) < 1e-6 * max(1, abs(N))
        tight += (abs(N) == 1); heights.append(math.log(abs(N)))
    return maxY1, tight, off, float(np.mean(heights)), float(np.min(heights))
# n = 2: one maximum 10-code (all 980 are equivalent up to 3 orbits; take the canonical lattice one plus a scan of all)
def all_10codes():
    V = list(itertools.product(range(7), repeat=2)); idx = {v: i for i, v in enumerate(V)}
    adj = lambda a, b: a != b and all(min((a[i]-b[i]) % 7, (b[i]-a[i]) % 7) <= 1 for i in range(2))
    out = []
    def rec(start, chosen):
        if len(chosen) == 10: out.append(tuple(chosen)); return
        if len(chosen) + (len(V) - start) < 10: return
        for k in range(start, len(V)):
            if all(not adj(V[k], c) for c in chosen): rec(k+1, chosen + [V[k]])
    rec(0, []); return out
codes2 = all_10codes(); res = [analyse(c, 2) for c in codes2]
print(f"n=2: {len(codes2)} codes; max P_x(t1) off code = {max(r[0] for r in res):.4f}; |N|=1 points per code: {min(r[1] for r in res)}-{max(r[1] for r in res)} of 39; mean height {np.mean([r[3] for r in res]):.4f}; min height {min(r[4] for r in res):.4f}")
reps = []
for line in open("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt").read().splitlines():
    if line.startswith('#') or not line.strip(): continue
    f = line.split(); masks = [int(h, 16) for h in f[3:10]]
    reps.append([(s, b // 7, b % 7) for s, mk in enumerate(masks) for b in range(49) if mk >> b & 1])
res3 = [analyse(c, 3) for c in reps]
print(f"n=3: {len(reps)} orbit reps; max P_x(t1) off code = {max(r[0] for r in res3):.4f}; |N|=1 points per code: {min(r[1] for r in res3)}-{max(r[1] for r in res3)} of 310; mean height {np.mean([r[3] for r in res3]):.4f}; min height {min(r[4] for r in res3):.4f}")
print(f"t = {t1:.6f}, {t2:.6f}, {t3:.6f};  M/theta^n: n=2 {10/11.0069157:.4f}, n=3 {33/36.517:.4f}")
