"""Seat alpha verification 3 (answer to seat gamma).
Exact identity for the quenched parity statistic of a code S in Z_7^n:
   |S| * E_mu[tauhat_B] = sum_{a,b in S, a-b supported in B} prod_{i in B} tau(a_i - b_i),
   tau(x) = delta_0(x) - (4/7) cos(6 pi x / 7),   mu(xi) = |S^(xi)|^2 / (7^n |S|).
For |B| = 1:  mu(xi_i in +-3) = 2/7 + (0.3563 a_i(2) - 0.1272 a_i(3)) / |S|  <= 0.4811,
against 1 - theta/7 = 0.5260 for the one-letter Lovasz ghost.
Checked on: the linear 7-code of C_7^2, a 10-code of C_7^2, and every orbit representative
of the 33-codes of C_7^3 (file search/upper/c7_cube_33_orbits.txt, slices are 49-bit masks).
"""
import itertools, math, cmath, sys

def tau(x):
    return (1.0 if x % 7 == 0 else 0.0) - (4.0 / 7.0) * math.cos(6 * math.pi * x / 7)

def is_code(S):
    for a, b in itertools.combinations(S, 2):
        if all(((x - y) % 7) in (0, 1, 6) for x, y in zip(a, b)): return False
    return True

def spectral_marginal(S, n, i):
    """mu(xi_i in {3,4}) by direct Fourier transform."""
    tot = 0.0
    for xi in itertools.product(range(7), repeat=n):
        if xi[i] in (3, 4):
            s = sum(cmath.exp(2j * math.pi * sum(x * y for x, y in zip(a, xi)) / 7) for a in S)
            tot += abs(s) ** 2
    return tot / (7 ** n * len(S))

def axis_counts(S, n, i):
    Sset = set(S); out = {}
    for d in (2, 3):
        c = 0
        for a in S:
            b = list(a); b[i] = (b[i] + d) % 7
            if tuple(b) in Sset: c += 1
        out[d] = c
    return out

def quenched(S, n, B):
    """both sides of the identity for a subset B of coordinates."""
    lhs = 0.0
    for xi in itertools.product(range(7), repeat=n):
        sgn = (-1) ** sum(1 for i in B if xi[i] in (3, 4))
        s = sum(cmath.exp(2j * math.pi * sum(x * y for x, y in zip(a, xi)) / 7) for a in S)
        lhs += sgn * abs(s) ** 2
    lhs /= 7 ** n
    rhs = 0.0
    for a in S:
        for b in S:
            if all(a[i] == b[i] for i in range(n) if i not in B):
                pr = 1.0
                for i in B: pr *= tau(a[i] - b[i])
                rhs += pr
    return lhs, rhs

t2, t3 = tau(2), tau(3)
# per-point maximum of (-tau(2)) a(2) + (-tau(3)) a(3) over subsets of an independent set on one line:
line_sets = [(), (0,), (0, 2), (0, 3), (0, 2, 4)]
best = 0.0
for L in line_sets:
    if not L: continue
    a2 = sum(1 for x in L if (x + 2) % 7 in L); a3 = sum(1 for x in L if (x + 3) % 7 in L)
    best = max(best, 2 * (-t2 * a2 - t3 * a3) / len(L))
cap = 2 / 7 + best / 2 * 1.0
theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
print(f"tau(0..3) = {[round(tau(x), 6) for x in range(4)]};  cap = {cap:.6f};  ghost = {1 - theta / 7:.6f}")

codes = []
codes.append(("lin7", 2, [(t, 2 * t % 7) for t in range(7)]))
# a 10-code of C_7^2 by exhaustive greedy search
verts = list(itertools.product(range(7), repeat=2))
def adj(a, b): return a != b and all(((x - y) % 7) in (0, 1, 6) for x, y in zip(a, b))
bestS = []
def grow(S, cand):
    global bestS
    if len(S) > len(bestS): bestS = S[:]
    if len(S) + len(cand) <= len(bestS) or len(bestS) >= 10: return
    for idx, v in enumerate(cand):
        grow(S + [v], [w for w in cand[idx + 1:] if not adj(v, w)])
grow([], verts)
codes.append(("c7sq_10", 2, bestS))
path = "/home/callard/shannon/search/upper/c7_cube_33_orbits.txt"
reps = []
with open(path) as fh:
    for line in fh:
        if line.startswith("#") or not line.strip(): continue
        parts = line.split()
        masks = [int(h, 16) for h in parts[3:10]]
        S = []
        for z, mk in enumerate(masks):
            for bit in range(49):
                if mk >> bit & 1: S.append((bit // 7, bit % 7, z))
        reps.append(S)
ok = True
for name, n, S in codes:
    assert is_code(S)
    for i in range(n):
        m = spectral_marginal(S, n, i); ac = axis_counts(S, n, i)
        pred = 2 / 7 + (-t2 * ac[2] - t3 * ac[3]) / len(S)
        print(f"{name} |S|={len(S)} coord {i}: mu(xi_i=+-3) = {m:.6f}  formula = {pred:.6f}  a(2),a(3) = {ac[2]},{ac[3]}")
        ok &= abs(m - pred) < 1e-9 and m <= cap + 1e-9
    for B in ((0,), (0, 1)):
        l, r = quenched(S, n, B)
        ok &= abs(l - r) < 1e-8
mx = 0.0; mn = 1.0; nchecked = 0
for S in reps:
    if len(S) != 33 or not is_code(S): ok = False; print("bad rep"); break
    Sset = set(S)
    for i in range(3):
        ac = axis_counts(S, 3, i)
        v = 2 / 7 + (-t2 * ac[2] - t3 * ac[3]) / 33
        mx = max(mx, v); mn = min(mn, v)
    nchecked += 1
# full identity on three representatives (direct Fourier transform)
for S in reps[:3]:
    for i in range(3):
        m = spectral_marginal(S, 3, i); ac = axis_counts(S, 3, i)
        ok &= abs(m - (2 / 7 + (-t2 * ac[2] - t3 * ac[3]) / 33)) < 1e-9
    for B in ((0,), (1, 2), (0, 1, 2)):
        l, r = quenched(S, 3, B); ok &= abs(l - r) < 1e-7
print(f"33-codes of C_7^3: {nchecked} orbit representatives; mu(xi_i=+-3) ranges over [{mn:.6f}, {mx:.6f}] <= cap {cap:.6f}")
ok &= mx <= cap + 1e-9
print("ALL CHECKS PASS" if ok else "CHECK FAILED"); assert ok
