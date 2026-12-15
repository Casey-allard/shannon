"""Seat B: exact translation-invariant (Z_7^n-circulant) minrank of C7bar^{*n} over C, n = 1, 2.

A circulant fitting matrix of C7bar^{*n} is M = sum_x m(x) P^x with m(0) != 0 and m(x) = 0 for x in
D = {0,+-1}^n minus 0. Its rank is |supp m_hat|. For a frequency set S, such m exists iff the all-ones row
is NOT in the row space of F_{D,S} = (omega^{xi.x})_{x in D, xi in S}  (then m_hat in ker F_{D,S}, 1.m_hat != 0).
Translating S multiplies m by a character, so WLOG 0 in S. Exhaustive over |S| <= kmax.
Threshold for Avenue 1 over C (circulant class only): rank < thetabar^n (2.11, 4.45).
"""
import itertools
import json
import numpy as np

w = np.exp(2j * np.pi / 7)
out = {}
for n, kmax in ((1, 3), (2, 5)):
    freqs = list(itertools.product(range(7), repeat=n))
    D = [d for d in itertools.product((-1, 0, 1), repeat=n) if any(d)]
    F = np.array([[w ** (sum(a * b for a, b in zip(x, xi)) % 7) for xi in freqs] for x in D])
    best = None
    count = {}
    for k in range(1, kmax + 1):
        hits = 0
        for rest in itertools.combinations(range(1, len(freqs)), k - 1):
            S = (0,) + rest
            A = F[:, S]
            r1 = np.linalg.matrix_rank(A, tol=1e-9)
            r2 = np.linalg.matrix_rank(np.vstack([A, np.ones((1, k))]), tol=1e-9)
            if r2 > r1:
                hits += 1
                if best is None:
                    best = (k, [freqs[i] for i in S])
        count[k] = hits
        if best is not None:
            break
    out[f"n={n}"] = {"min_circulant_rank": best[0] if best else f">{kmax}", "example_S": best[1] if best else None,
                     "feasible_sets_at_min (with 0 in S)": count, "thetabar^n": (7 / (7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7)))) ** n}
    print(n, out[f"n={n}"], flush=True)
with open(__file__.replace(".py", ".json"), "w") as fh:
    json.dump(out, fh, indent=1, default=str)
