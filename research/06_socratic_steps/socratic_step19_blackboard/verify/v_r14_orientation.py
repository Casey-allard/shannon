"""r14 §6: orientation-resolved idempotence at odd-+-3-parity frequencies.
Idempotence: 7^n * |g^(xi)|^2 = sum_eta Re[ g^(eta) g^(xi-eta) conj g^(xi) ] for g = 1_C (any 0/1 set).
For each +-3 coordinate i of xi, the pair (eta_i, xi_i - eta_i) either CREATES it (both inputs non-+-3; necessarily
co-oriented by the r14 orientation table) or CARRIES it (one input is +-3). Report share of odd-parity mass from
pairs with at least one created +-3 coordinate, for real codes vs random same-size subsets (null)."""
import itertools, numpy as np
rng = np.random.default_rng(0)
def cls(k): return min(k % 7, 7 - k % 7)
def setup(n):
    F = np.array(list(itertools.product(range(7), repeat=n))); N = len(F)
    idx = lambda T: np.ravel_multi_index(tuple((T % 7).T), (7,) * n)
    odd = np.array([sum(cls(x) == 3 for x in t) % 2 == 1 for t in F])
    xi_list = np.where(odd)[0]
    created = np.zeros((len(xi_list), N), bool); diff = np.zeros((len(xi_list), N), int)
    for a, xi in enumerate(xi_list):
        D = (F[xi][None, :] - F) % 7; diff[a] = idx(D)
        c3 = np.array([cls(x) == 3 for x in F[xi]])
        ce = np.vectorize(cls)(F) == 3; cd = np.vectorize(cls)(D) == 3
        created[a] = ((~ce) & (~cd) & c3[None, :]).any(1)
    return F, xi_list, created, diff
def share(g, xi_list, created, diff, n):
    G = np.fft.fftn(g).ravel()
    T = (G[None, :] * G[diff] * np.conj(G[xi_list])[:, None]).real
    tot = (7 ** n) * (np.abs(G[xi_list]) ** 2).sum()
    assert abs(T.sum() - tot) < 1e-6 * tot, "idempotence identity failed"
    return T[created].sum() / tot
def run(n, codes, label):
    F, xi_list, created, diff = setup(n)
    sc = [share(c, xi_list, created, diff, n) for c in codes]
    M = int(codes[0].sum()); null = []
    for _ in range(300):
        g = np.zeros(7 ** n); g[rng.choice(7 ** n, M, replace=False)] = 1; null.append(share(g.reshape((7,) * n), xi_list, created, diff, n))
    print(f"{label}: codes created-share {np.mean(sc):.4f} (range {min(sc):.4f}..{max(sc):.4f});  random {M}-sets {np.mean(null):.4f} (sd {np.std(null):.4f})")
# n = 2: all 980 maximum codes
V = list(itertools.product(range(7), repeat=2))
adj = lambda a, b: a != b and all(min((a[i]-b[i]) % 7, (b[i]-a[i]) % 7) <= 1 for i in range(2))
c2 = []
def rec(start, ch):
    if len(ch) == 10:
        g = np.zeros((7, 7)); [g.__setitem__(x, 1) for x in ch]; c2.append(g); return
    if len(ch) + len(V) - start < 10: return
    for k in range(start, len(V)):
        if all(not adj(V[k], c) for c in ch): rec(k+1, ch + [V[k]])
rec(0, [])
run(2, c2, "n=2 (980 codes)")
with open('/home/callard/shannon/search/upper/c7_cube_33_orbits.txt') as fh: L = fh.read().splitlines()
c3 = []
for line in L:
    if line.startswith('#') or not line.strip(): continue
    f = line.split(); masks = [int(h, 16) for h in f[3:10]]; g = np.zeros((7, 7, 7))
    for s, mk in enumerate(masks):
        for b in range(49):
            if mk >> b & 1: g[s, b//7, b % 7] = 1
    c3.append(g)
run(3, c3, "n=3 (1016 orbit reps)")
