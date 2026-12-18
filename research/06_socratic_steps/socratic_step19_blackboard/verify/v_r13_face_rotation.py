"""r13: how real 33-codes of C7^3 distribute Fourier energy over the Lovász optimal face (Stage 26) and its rational part
(Lemma C1: one coordinate in each distance class), against the uniform-frequency baseline. Exact FFT per orbit rep."""
import itertools, numpy as np
path = '/home/callard/shannon/search/upper/c7_cube_33_orbits.txt'
def cls(k): return min(k % 7, 7 - k % 7)
F = list(itertools.product(range(7), repeat=3))
def kind(t):
    c = [cls(x) for x in t]; nz = sum(1 for x in c if x)
    if nz == 0: return 'zero'
    if 3 not in c: return 'R (off face: no ±3)'
    if nz == 1: return 'single ±3 (off face)'
    if {1, 2, 3} <= set(c): return 'face, rational (V^Gal)'
    return 'face, irrational'
K = {t: kind(t) for t in F}
names = ['R (off face: no ±3)', 'single ±3 (off face)', 'face, irrational', 'face, rational (V^Gal)']
base = {k: sum(1 for t in F if K[t] == k) / 342 for k in names}
shares = {k: [] for k in names}; weights = []
with open(path) as fh: LINES = fh.read().splitlines()
for line in LINES:
    if line.startswith('#') or not line.strip(): continue
    f = line.split(); w = int(f[2]); masks = [int(h, 16) for h in f[3:10]]
    g = np.zeros((7, 7, 7))
    for s, mk in enumerate(masks):
        for b in range(49):
            if mk >> b & 1: g[s, b // 7, b % 7] = 1
    E = np.abs(np.fft.fftn(g)) ** 2; tot = E.sum() - E[0, 0, 0]
    for k in names: shares[k].append(sum(E[t] for t in F if K[t] == k) / tot)
    weights.append(w)
wt = np.array(weights, float); wt /= wt.sum()
print(f"{'frequency class':28s} {'#freqs':>6s} {'random baseline':>16s} {'codes (weighted mean)':>22s} {'min':>7s} {'max':>7s} {'ratio':>6s}")
for k in names:
    a = np.array(shares[k]); n = sum(1 for t in F if K[t] == k)
    print(f"{k:28s} {n:6d} {base[k]:16.4f} {float(wt @ a):22.4f} {a.min():7.4f} {a.max():7.4f} {float(wt @ a)/base[k]:6.2f}")
