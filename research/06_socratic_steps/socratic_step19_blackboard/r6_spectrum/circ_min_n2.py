"""n = 2 circulant ansatz: smallest k such that some Fourier support S (|S| = k, 0 in S by translation)
admits g with g = 0 on {0,±1}^2 minus 0 and g(0) != 0. Exhaustive for k = 4, 5, 6, 7 (numerical
null-space test, tolerance 1e-9; hits re-verified exactly with circ_verify.py)."""
import itertools, json
import numpy as np
B = list(itertools.product((-1, 0, 1), repeat=2)); D = [d for d in B if any(d)]
A = list(itertools.product(range(7), repeat=2)); z = np.exp(2j * np.pi / 7)
ED = np.array([[z ** ((a[0] * d[0] + a[1] * d[1]) % 7) for a in A] for d in D])
for k in (4, 5, 6, 7):
    hits = []
    combos = np.array([(0,) + c for c in itertools.combinations(range(1, 49), k - 1)])
    for i in range(0, len(combos), 100000):
        blk = combos[i:i + 100000]
        Mt = ED[:, blk].transpose(1, 0, 2)                       # (m, 8, k)
        # g = E c ; need nonzero c in null(E_D S) with sum(c) != 0
        u, s, vh = np.linalg.svd(Mt)
        nullv = vh[:, -1, :].conj()                              # last right-singular vector
        smin = s[:, -1] if k <= 8 else np.zeros(len(blk))
        ok = (smin < 1e-9 * s[:, 0]) & (np.abs(nullv.sum(axis=1)) > 1e-6)
        for j in np.nonzero(ok)[0]:
            hits.append([list(A[t]) for t in blk[j]])
    print(json.dumps({"k": k, "supports_checked": len(combos), "hits": len(hits), "examples": hits[:3]}), flush=True)
    if hits:
        break
