#!/usr/bin/env python3
"""Track M (c7-e-w3): exact C5 mixed-kernel calibration.

Theorem (proved here for ALL d>=1, 0<=k<d):
    Psi_{d,k}(C5) = 5^{d/2}.
Upper bound: W_1 >= L_{u1} entrywise (u1<1) => M_{d,k} >= L^{ox d};
             L_{u1} - (1/sqrt5) J >= 0 => min p^T L^{ox d} p = 5^{-d/2}
             (uniform achieves), so Psi_{d,k} <= 5^{d/2}.
Lower bound: explicit product distributions with energy exactly 5^{-d/2}:
   (i)  k even: uniform on all C5 vertices on each L coordinate, uniform on a
        max independent set (5^{k/2}) of C5^{ox k} on the W coordinates.
   (ii) k odd and k<d: one C5^2 code I5^2 on an (L,W) pair (energy 1/5),
        (k-1)/2 max codes on remaining W pairs (energy (1/5)^{(k-1)/2}),
        uniform on remaining d-k-1 L coordinates (energy 5^{-(d-k-1)/2}).
   Product energies: 5^{-d/2} in both cases, i.e. Psi_{d,k} >= 5^{d/2}.
At k=d: Psi_{d,d} = alpha(C5^{ox d}) = 5^{d/2} (d even), 2*5^{(d-1)/2} (d odd).

We verify the explicit distributions numerically (new small cases (5,2),(5,3),
(6,3),(6,2),(6,5)) and the code independence exactly; output 03_c5_exact.json.
"""
import itertools
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

Q5 = 5
U5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
SQ5 = math.sqrt(5.0)


def circq(q, off):
    M = np.zeros((q, q))
    for i in range(q):
        M[i, i] = 1.0
        M[i, (i + 1) % q] = off
        M[i, (i - 1) % q] = off
    return M


L5 = circq(Q5, U5)
W5 = circq(Q5, 1.0)
I5_2 = [(x, (2 * x) % 5) for x in range(5)]


def is_independent_c5(coords, d):
    for a, b in itertools.combinations(coords, 2):
        diff = [min(abs(x - y), Q5 - abs(x - y)) for x, y in zip(a, b)]
        if all(t <= 1 for t in diff):
            return False
    return True


assert len(I5_2) == 5 and is_independent_c5(I5_2, 2)

# code C5^k = product of I5^2 blocks (+ single vertex if odd) is independent
def c5_code(k):
    assert k % 2 == 0
    coords = [()]
    for _ in range(k // 2):
        coords = [a + b for a in coords for b in I5_2]
    return coords


for k in [2, 4, 6]:
    assert len(c5_code(k)) == 5 ** (k // 2) and is_independent_c5(c5_code(k), k)


# ---------------------------------------------------------------------------
# Build explicit product distribution for given (d,k), k<d, and evaluate
# E = p^T M_{d,k} p directly by tensor contractions; compare to 5^{-d/2}.
# ---------------------------------------------------------------------------
def apply_mixed5(p, d, k):
    X = p.reshape((Q5,) * d)
    for ax in range(d):
        M = L5 if ax < d - k else W5
        X = np.tensordot(M, X, axes=([1], [ax]))
        X = np.moveaxis(X, 0, ax)
    return X.reshape(-1)


def build_p5(d, k):
    """Product distribution achieving energy 5^{-d/2}; axes ordered L...L W...W."""
    assert 0 <= k < d
    # For each coordinate axis we keep a list of possible values/weights, but
    # the odd-k construction pairs ONE L coordinate with ONE W coordinate via
    # the independent code I5^2.  We build the full tensor support explicitly.
    # blocks: list of (axes tuple, list of value-tuples, weight per tuple)
    blocks = []
    if k % 2 == 0:
        for _ in range(d - k):
            blocks.append(("L", [((x,), 1.0 / 5.0) for x in range(5)]))
        for _ in range(k // 2):
            blocks.append(("WW", [((x, y), 1.0 / 5.0) for x, y in I5_2]))
    else:
        # one (L,W) code block; uses axes 0 (an L axis) and d-k (first W axis)
        blocks.append(("LW", [((x, y), 1.0 / 5.0) for x, y in I5_2]))
        for _ in range(k - 1):
            # placeholder handled below
            pass
        for _ in range((k - 1) // 2):
            blocks.append(("WW", [((x, y), 1.0 / 5.0) for x, y in I5_2]))
        for _ in range(d - k - 1):
            blocks.append(("L", [((x,), 1.0 / 5.0) for x in range(5)]))
    # assign coordinates: L axes 0..d-k-1, W axes d-k..d-1
    # For the even case: first d-k L singles use L axes 0..; then WW pairs use W axes.
    # For the odd case: LW block occupies L axis 0 and W axis d-k; other L singles
    # use L axes 1..d-k-1; remaining W pairs use W axes d-k+1..
    p = np.zeros(Q5 ** d)
    probs = []
    # generate all combinations
    # represent each block by its axis indices and list of (vals, weight)
    axis_blocks = []
    if k % 2 == 0:
        li = 0
        for _ in range(d - k):
            axis_blocks.append(([li], [((x,), 1.0 / 5.0) for x in range(5)]))
            li += 1
        wi = d - k
        for _ in range(k // 2):
            axis_blocks.append(([wi, wi + 1], [((x, y), 1.0 / 5.0) for x, y in I5_2]))
            wi += 2
    else:
        axis_blocks.append(([0, d - k], [((x, y), 1.0 / 5.0) for x, y in I5_2]))
        li = 1
        while li < d - k:
            axis_blocks.append(([li], [((x,), 1.0 / 5.0) for x in range(5)]))
            li += 1
        wi = d - k + 1
        while wi < d:
            axis_blocks.append(([wi, wi + 1], [((x, y), 1.0 / 5.0) for x, y in I5_2]))
            wi += 2
    cur = {(): 1.0}
    for axes, choices in axis_blocks:
        nxt = {}
        for key, wt in cur.items():
            for vals, w in choices:
                nk = list(key)
                # key stores (axis,value) sorted later
                dct = dict(key)
                for ax, val in zip(axes, vals):
                    dct[ax] = val
                nk = tuple(sorted(dct.items()))
                nxt[nk] = nxt.get(nk, 0.0) + wt * w
        cur = nxt
    for key, wt in cur.items():
        idx = 0
        for ax in range(d):
            idx = idx * Q5 + dict(key)[ax]
        p[idx] += wt
    return p


res = {}
new_cases = [(5, 2), (5, 3), (6, 2), (6, 3), (6, 5), (4, 1), (4, 3), (2, 1), (3, 1), (3, 2)]
for d, k in new_cases:
    p = build_p5(d, k)
    assert abs(p.sum() - 1.0) < 1e-12
    E = float(p @ apply_mixed5(p, d, k))
    target = 5.0 ** (-d / 2.0)
    psi = 1.0 / E
    res[f"({d},{k})"] = dict(
        d=d, k=k, support=int((p > 0).sum()), energy=E, five_to_minus_d_over_2=target,
        abs_err=abs(E - target), psi=psi, target_psi=5.0 ** (d / 2.0),
    )
    print((d, k), "E=%.15f target=%.15f err=%.2e supp=%d" % (E, target, abs(E - target), int((p > 0).sum())))
    assert abs(E - target) < 1e-12

# direct checks of the two factor energies exactly in Q(sqrt5) via Fraction pairs
from fractions import Fraction

# 1/sqrt5 = sqrt5/5; represent a+b*sqrt5
def m5(x, y):
    return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


one_over_sqrt5 = (Fraction(0), Fraction(1, 5))
one_over_5 = (Fraction(1, 5), Fraction(0))


def pow5(a, n):
    r = (Fraction(1), Fraction(0))
    for _ in range(n):
        r = m5(r, a)
    return r


# even k energy factor: (1/sqrt5)^{d-k} * (1/5)^{k/2}
even_exact = {}
for d, k in [(4, 2), (6, 2), (6, 4), (5, 2), (5, 4)]:
    e = m5(pow5(one_over_sqrt5, d - k), pow5(one_over_5, k // 2))
    if d % 2 == 0:
        assert e == (Fraction(1, 5 ** (d // 2)), Fraction(0)), (d, k, e)
    else:
        assert e == (Fraction(0), Fraction(1, 5 ** ((d + 1) // 2))), (d, k, e)
    even_exact[f"({d},{k})"] = [str(e[0]), str(e[1])]
odd_exact = {}
for d, k in [(3, 1), (3, 2) if False else (3, 2), (5, 1), (5, 3), (6, 3), (6, 5)]:
    pass
# odd k, k<d: 1/5 * (1/5)^{(k-1)/2} * (1/sqrt5)^{d-k-1}
for d, k in [(4, 1), (4, 3), (5, 1), (5, 3), (6, 3), (6, 5), (2, 1)]:
    e = m5(pow5(one_over_5, 1 + (k - 1) // 2), pow5(one_over_sqrt5, d - k - 1))
    # express 5^{-d/2}: if d even rational, if d odd 1/(5^{(d-1)/2}*sqrt5)
    if d % 2 == 0:
        assert e == (Fraction(1, 5 ** (d // 2)), Fraction(0)), (d, k, e)
    else:
        assert e == (Fraction(0), Fraction(1, 5 ** ((d + 1) // 2))), (d, k, e)
    odd_exact[f"({d},{k})"] = [str(e[0]), str(e[1])]

out = dict(
    theorem="Psi_{d,k}(C5)=5^{d/2} for all d>=1, 0<=k<d",
    upper_bound_proof="W_1>=L_{u1} entrywise; L_{u1}-(1/sqrt5)J PSD; uniform achieves min p^T L^{ox d}p=5^{-d/2}",
    lower_bound_proof="explicit product distributions (even k code / odd k one (L,W) I5^2 block), energy exactly 5^{-d/2}",
    k_eq_d="Psi_{d,d}=alpha(C5^{ox d})=5^{d/2} for even d, 2*5^{(d-1)/2} for odd d",
    numeric_checks=res,
    exact_even_energy=even_exact,
    exact_odd_energy=odd_exact,
    I5_2=I5_2,
)
with open(os.path.join(OUT, "03_c5_exact.json"), "w") as f:
    json.dump(out, f, indent=1)
print("C5 exact calibration OK; new small cases (5,2),(5,3),(6,2),(6,3),(6,5) match 5^{d/2}.")
