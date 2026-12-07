#!/usr/bin/env python3
"""PARITY / product-of-cosines construction.
f(z) = prod_{i=1}^r cos(2 pi l_i.z / 7) has nonneg Fourier coefficients on {sum +-l_i} (<= 2^{r-1} pairs, dim <= 2^r).
cos(2 pi t/7) < 0  <=>  t mod 7 in N={2,3,4,5}.  So f < 0 on E_d  <=>  for every z in E_d the number of i with
l_i.z in N is ODD, i.e. XOR_i b(l_i) = all-ones, where b(l) in F_2^{|E|/2}, b(l)_z = [l.z mod 7 in N].
r = d gives k_d <= 2^d.  Meet-in-the-middle search over r-subsets.  usage: parity.py d r [maxsol]"""
import sys, itertools, time
import numpy as np

def bits(d):
    E, seen = [], set()
    for z in itertools.product((0, 1, -1), repeat=d):
        if not any(z) or tuple(-a for a in z) in seen: continue
        seen.add(z); E.append(z)
    Z = np.array(E)
    L = np.array(list(itertools.product(range(7), repeat=d)))
    T = (L @ Z.T) % 7
    B = ((T >= 2) & (T <= 5))
    keys = [int(''.join('1' if x else '0' for x in row), 2) if len(row) else 0 for row in B]
    return L, Z, keys, (1 << len(E)) - 1

def search(d, r, maxsol=5):
    L, Z, keys, ones = bits(d)
    n = len(L)
    # dedupe l by key (also l ~ -l)
    rep = {}
    for i, k in enumerate(keys):
        rep.setdefault(k, i)
    K = list(rep.keys()); print(f"d={d} r={r}: {len(K)} distinct sign-patterns, |E|/2={len(Z)}"); sys.stdout.flush()
    sols = []
    h1 = r // 2; h2 = r - h1
    def combos(h):
        tab = {}
        for c in itertools.combinations_with_replacement(range(len(K)), h):
            x = 0
            for j in c: x ^= K[j]
            tab.setdefault(x, c)
        return tab
    t0 = time.time()
    A = combos(h1); Bt = A if h2 == h1 else combos(h2)
    for x, c in A.items():
        y = x ^ ones
        if y in Bt:
            ls = [tuple(int(a) for a in L[rep[K[j]]]) for j in c + Bt[y]]
            sols.append(ls)
            if len(sols) >= maxsol: break
    print(f"  found {len(sols)} solutions ({time.time()-t0:.1f}s)")
    return sols, Z

def verify(ls, Z):
    ls = np.array(ls)
    f = np.prod(np.cos(2*np.pi*(Z @ ls.T % 7)/7), axis=1)
    # support
    S = set()
    for sg in itertools.product((1, -1), repeat=len(ls)):
        s = tuple(int(a) % 7 for a in (np.array(sg) @ ls))
        t = tuple((-a) % 7 for a in s)
        if any(s): S.add(min(s, t))
    zero = any(not any(int(a) % 7 for a in (np.array(sg) @ ls)) for sg in itertools.product((1, -1), repeat=len(ls)))
    return f.max(), len(S), zero

if __name__ == "__main__":
    d, r = int(sys.argv[1]), int(sys.argv[2])
    maxsol = int(sys.argv[3]) if len(sys.argv) > 3 else 5
    sols, Z = search(d, r, maxsol)
    for ls in sols:
        mx, npairs, zero = verify(ls, Z)
        print(f"  l={ls}  max_E f={mx:.4f}  pairs={npairs} zero_freq={zero}  dim={2*npairs + int(zero)}")
