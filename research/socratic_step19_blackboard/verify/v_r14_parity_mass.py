"""r14: share of nonzero spectral mass on frequencies with an ODD number of +-3 coordinates (Gamma-3 parity),
for all maximum codes of C7^2 (980) and all 33-code orbits of C7^3, against the Gamma-2 ghost (C7^2) and the uniform baseline."""
import itertools, math, numpy as np
def cls(k): return min(k % 7, 7 - k % 7)
def odd3(t): return sum(1 for x in t if cls(x) == 3) % 2 == 1
def share(E, n):
    F = list(itertools.product(range(7), repeat=n)); tot = sum(E[t] for t in F if any(t))
    return sum(E[t] for t in F if any(t) and odd3(t)) / tot
# baseline
for n in (2, 3):
    F = [t for t in itertools.product(range(7), repeat=n) if any(t)]
    print(f"n={n} uniform baseline odd-parity share: {sum(odd3(t) for t in F)/len(F):.4f}")
# n=2 codes
V = list(itertools.product(range(7), repeat=2))
adj = lambda a, b: a != b and all(min((a[i]-b[i]) % 7, (b[i]-a[i]) % 7) <= 1 for i in range(2))
codes = []
def rec(start, ch):
    if len(ch) == 10: codes.append(ch); return
    if len(ch) + len(V) - start < 10: return
    for k in range(start, len(V)):
        if all(not adj(V[k], c) for c in ch): rec(k+1, ch + [V[k]])
rec(0, [])
s2 = []
for c in codes:
    g = np.zeros((7, 7)); [g.__setitem__(x, 1) for x in c]; s2.append(share(np.abs(np.fft.fftn(g))**2, 2))
print(f"n=2: {len(codes)} codes, odd-parity share {min(s2):.4f}-{max(s2):.4f}")
# Gamma-2 ghost (round7_galois.md), spectral side P on Z7^2
q = 1/(2*math.cos(math.pi/7)); P = np.zeros((7, 7)); P[0, 0] = 1
def setc(pts, v):
    for a, b in pts: P[a % 7, b % 7] = v
setc([(0, s) for s in (3, -3)] + [(s, 0) for s in (3, -3)], 2*q-1)
setc([(s1, s2_) for s1 in (1, -1) for s2_ in (3, -3)] + [(s2_, s1) for s1 in (1, -1) for s2_ in (3, -3)], q*q-q+0.5)
setc([(s1, s2_) for s1 in (2, -2) for s2_ in (3, -3)] + [(s2_, s1) for s1 in (2, -2) for s2_ in (3, -3)], q-0.5)
setc([(s1, s2_) for s1 in (3, -3) for s2_ in (3, -3)], q*q*(1-q))
print(f"Gamma-2 ghost (value theta^2, Delsarte-feasible): odd-parity share {share(P, 2):.4f}")
# n=3 codes
with open('/home/callard/shannon/search/upper/c7_cube_33_orbits.txt') as fh: L = fh.read().splitlines()
s3 = []; w = []
for line in L:
    if line.startswith('#') or not line.strip(): continue
    f = line.split(); masks = [int(h, 16) for h in f[3:10]]; g = np.zeros((7, 7, 7))
    for s, mk in enumerate(masks):
        for b in range(49):
            if mk >> b & 1: g[s, b//7, b % 7] = 1
    s3.append(share(np.abs(np.fft.fftn(g))**2, 3)); w.append(int(f[2]))
w = np.array(w, float)/sum(w)
print(f"n=3: {len(s3)} orbits, odd-parity share mean {float(w @ np.array(s3)):.4f}, range {min(s3):.4f}-{max(s3):.4f}")
