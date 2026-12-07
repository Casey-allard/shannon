#!/usr/bin/env python3
"""Fast parity search (see parity.py) for r = 1 + 2 + 2 (+2...) using numpy 64-bit LINEAR hashes of sign patterns
(h(x xor y) = h(x) xor h(y)); candidates verified exactly.  Also random-restart mode for larger r.
usage: parity_fast.py d r [seconds]"""
import sys, itertools, time
import numpy as np

def patterns(d):
    E, seen = [], set()
    for z in itertools.product((0, 1, -1), repeat=d):
        if not any(z) or tuple(-a for a in z) in seen: continue
        seen.add(z); E.append(z)
    Z = np.array(E)
    L = np.array(list(itertools.product(range(7), repeat=d)))
    T = (L @ Z.T) % 7
    B = ((T >= 2) & (T <= 5)).astype(np.uint8)
    # dedupe patterns
    _, first = np.unique(B, axis=0, return_index=True)
    first = np.sort(first)
    return L[first], B[first], Z

def verify(ls, Z):
    ls = np.array(ls)
    f = np.prod(np.cos(2*np.pi*(Z @ ls.T % 7)/7), axis=1)
    S = set(); zero = False
    for sg in itertools.product((1, -1), repeat=len(ls)):
        s = tuple(int(a) % 7 for a in (np.array(sg) @ ls)); t = tuple((-a) % 7 for a in s)
        if any(s): S.add(min(s, t))
        else: zero = True
    return f.max(), 2*len(S) + int(zero)

if __name__ == "__main__":
    d, r = int(sys.argv[1]), int(sys.argv[2]); TL = float(sys.argv[3]) if len(sys.argv) > 3 else 50
    t0 = time.time()
    L, B, Z = patterns(d); n, e = B.shape
    rng = np.random.default_rng(1)
    code = rng.integers(0, 2**63, size=e, dtype=np.uint64) | (rng.integers(0, 2, size=e, dtype=np.uint64) << np.uint64(63))
    h = np.zeros(n, dtype=np.uint64)
    for j in range(e):
        h ^= np.where(B[:, j] == 1, code[j], np.uint64(0))
    hones = np.bitwise_xor.reduce(code)
    print(f"d={d} r={r} patterns={n} |E|/2={e}"); sys.stdout.flush()
    iu, ju = np.triu_indices(n, 1)
    P = h[iu] ^ h[ju]
    order = np.argsort(P); Ps = P[order]
    print(f"  pair table {len(P)} built {time.time()-t0:.1f}s"); sys.stdout.flush()
    found = 0
    rest = r - 4   # number of singles to enumerate (r = rest + 2 + 2)
    assert rest >= 0
    iters = itertools.combinations(range(n), rest) if rest > 0 else [()]
    for comb in iters:
        if time.time() - t0 > TL: print("  time limit"); break
        x = hones
        for c in comb: x ^= h[c]
        Q = Ps ^ x                       # need pair1 ^ pair2 ^ singles = ones  ->  pair2 = pair1 ^ x
        pos = np.searchsorted(Ps, Q); pos[pos >= len(Ps)] = 0
        hit = np.nonzero(Ps[pos] == Q)[0]
        for k in hit[:50]:
            a = order[k]; b = order[pos[k]]
            idxs = list(comb) + [iu[a], ju[a], iu[b], ju[b]]
            tot = np.zeros(e, dtype=np.uint8)
            for q in idxs: tot ^= B[q]
            if tot.all():
                ls = [tuple(int(v) for v in L[q]) for q in idxs]
                mx, dim = verify(ls, Z)
                print(f"  SOLUTION r={r}: l={ls}  max_E f={mx:.3e}  dim={dim}  ({time.time()-t0:.1f}s)"); sys.stdout.flush()
                found += 1; break
        if found >= 2: break
    print(f"  done found={found} t={time.time()-t0:.1f}s")
