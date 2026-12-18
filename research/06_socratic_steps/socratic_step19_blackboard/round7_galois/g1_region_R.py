"""Gamma-seat, round 7. Build inner and outer descriptions of the 'Galois-orbit region'

    R_n = conv{ (|phi^(1)|^2, ..., |phi^(h)|^2) : phi a probability vector on Z_n },  h = (n-1)/2,

i.e. the set of normalized power spectra (one entry per Galois/harmonic class t = 1..h) of
nonnegative functions on Z_n.  For a code S in Z_n^k and a frequency xi, the triple
(p(t xi)/p(0))_{t=1..h} lies in R_n (Theorem Gamma-1 in blackboard/round7_galois.md).

Outputs (npz): inner polytope facets (A_in P <= b_in) from many exact generators, and
outer cuts (A_out P <= b_out) with b_out = exact support function h(w) computed by
exhaustive KKT enumeration over supports (standard quadratic program on the simplex).
"""
import itertools
import sys
import numpy as np
from scipy.spatial import ConvexHull

n = int(sys.argv[1]) if len(sys.argv) > 1 else 7
h = (n - 1) // 2
rng = np.random.default_rng(12345)
xs = np.arange(n)


def spectrum(phi):
    phi = np.asarray(phi, float)
    phi = phi / phi.sum()
    F = np.fft.fft(phi)
    return np.abs(F[1:h + 1]) ** 2


# ---------- generators (exact points of the image) ----------
gens = [np.zeros(h), np.ones(h)]
for r in range(1, n + 1):
    for sup in itertools.combinations(range(n), r):
        v = np.zeros(n)
        v[list(sup)] = 1
        gens.append(spectrum(v))
# single / double harmonics at the nonnegativity boundary
for t in range(1, h + 1):
    for ph in np.linspace(0, 2 * np.pi, 64, endpoint=False):
        c = np.cos(2 * np.pi * t * xs / n + ph)
        a = 1.0 / (-c.min())
        gens.append(spectrum(1 + a * c))
for _ in range(60000):
    k = rng.integers(1, n + 1)
    v = np.zeros(n)
    idx = rng.choice(n, k, replace=False)
    v[idx] = rng.dirichlet(np.full(k, rng.choice([0.2, 0.5, 1.0, 3.0])))
    gens.append(spectrum(v))
G = np.unique(np.round(np.array(gens), 12), axis=0)
hull = ConvexHull(G)
A_in = hull.equations[:, :h]
b_in = -hull.equations[:, h]
# keep only non-redundant facets (merge near-duplicates)
key = np.round(np.c_[A_in, b_in], 9)
_, ui = np.unique(key, axis=0, return_index=True)
A_in, b_in = A_in[ui], b_in[ui]


# ---------- exact support function h(w) = max_{phi in simplex} phi^T M_w phi ----------
def support(w):
    d = (xs[:, None] - xs[None, :]) % n
    M = np.zeros((n, n))
    for t in range(1, h + 1):
        M += w[t - 1] * np.cos(2 * np.pi * t * d / n)
    best = -np.inf
    # global max of a quadratic on the simplex is attained at a KKT point of some face:
    # for each support set T, solve M_TT x = lam 1, 1^T x = 1, x > 0.
    for r in range(1, n + 1):
        for T in itertools.combinations(range(n), r):
            T = list(T)
            MT = M[np.ix_(T, T)]
            K = np.zeros((r + 1, r + 1))
            K[:r, :r] = MT
            K[:r, r] = -1
            K[r, :r] = 1
            rhs = np.zeros(r + 1)
            rhs[r] = 1
            try:
                sol = np.linalg.lstsq(K, rhs, rcond=None)[0]
            except np.linalg.LinAlgError:
                continue
            x = sol[:r]
            if np.all(x >= -1e-12) and abs(x.sum() - 1) < 1e-9 and np.allclose(K @ sol, rhs, atol=1e-8):
                val = x @ MT @ x
                best = max(best, val)
            # degenerate faces: also try vertices of the face's segment directions via eigen
    # vertices of simplex always KKT
    best = max(best, M.diagonal().max())
    return best


b_out = np.array([support(a) for a in A_in]) if (len(sys.argv) < 3 or sys.argv[2] != "inner") else b_in.copy()
gap = b_out - b_in
print(f"n={n}: generators={len(G)}, facets={len(A_in)}, max(outer-inner) gap={gap.max():.3e}")
q = 1 / (2 * np.cos(np.pi / n))
print(f"single-harmonic max ratio q = 1/(2cos(pi/n)) = {q:.12f}, q^2 = {q*q:.12f}")
for t in range(h):
    e = np.zeros(h)
    e[t] = 1
    print(f"  max P_{t+1} with others free (support fn along e_{t+1}) = {support(e):.12f}")
np.savez(f"/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/round7_galois/R{n}_region.npz",
         A_in=A_in, b_in=b_in, b_out=b_out)
