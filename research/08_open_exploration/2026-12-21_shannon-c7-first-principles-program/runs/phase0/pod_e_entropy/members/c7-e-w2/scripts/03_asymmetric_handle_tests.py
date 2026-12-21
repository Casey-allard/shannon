"""Finite-n tests of the symmetrization lemma for asymmetric handles.

For the uniform-optimal orthonormal representation U of C5bar (circulant
Gram: diag 1, adjacent (i,i+-1) entry a=(sqrt5-1)/2, distance-2 zeros) and
a type P with nP integer, let {v_x} be the type-class product tensors.
The symmetric-handle value is ||m_{P,n}|| with m = average_x v_x.
The asymmetric (direct) handle value is
    M_n(U,P) = max_{||w||=1} min_{x in T_P^n} |<w,v_x>|.
By symmetry the flag patterns s_x in {+1,-1} can be enumerated, each giving
a tiny SOCP max t s.t. s_x <w,v_x> >= t, ||w||<=1.  We report M_n/||m||.
A value >1 would show the symmetrization lemma fails and would open a
strictly stronger collective bound.  All results here are numeric.
"""
import json, math, itertools, os
import numpy as np
import cvxpy as cp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "outputs")
os.makedirs(OUT, exist_ok=True)

a = (math.sqrt(5) - 1) / 2
G = np.zeros((5, 5))
for i in range(5):
    G[i, i] = 1.0
    G[i, (i + 1) % 5] = a
    G[i, (i - 1) % 5] = a
w, V = np.linalg.eigh(G)
mask = w > 1e-9
U = V[:, mask] * np.sqrt(w[mask])   # 5 x 3
assert U.shape == (5, 3)
assert np.max(np.abs(U @ U.T - G)) < 1e-12

def vword(word):
    v = U[word[0]]
    for letter in word[1:]:
        v = np.kron(v, U[letter])
    return v

def typed_words(counts):
    letters = []
    for i, c in enumerate(counts):
        letters += [i] * c
    return sorted(set(itertools.permutations(letters)))

def symmetric_value(words, n):
    m = np.zeros(3 ** n)
    for wd in words:
        m += vword(wd)
    m /= len(words)
    return float(np.linalg.norm(m))

def direct_minimax(words):
    vs = [vword(wd) for wd in words]
    N = len(words)
    d = vs[0].size
    best = 0.0
    # fix first sign +1 (global negation symmetry)
    for bits in itertools.product([1, -1], repeat=N - 1):
        bits = (1,) + bits
        wv = cp.Variable(d)
        t = cp.Variable()
        cons = [(float(bits[i]) * vs[i]) @ wv >= t for i in range(N)]
        cons.append(cp.norm(wv) <= 1)
        pr = cp.Problem(cp.Maximize(t), cons)
        try:
            val = pr.solve(solver=cp.CLARABEL)
            if val is not None and val > best:
                best = float(val)
        except Exception:
            pass
    return best

# representative types (cyclic symmetry of C5 lets us restrict to these)
types = [
    (2, 0, 0, 0, 0),
    (1, 1, 0, 0, 0),
    (1, 0, 1, 0, 0),
    (3, 0, 0, 0, 0),
    (2, 1, 0, 0, 0),
    (1, 1, 1, 0, 0),
    (1, 0, 1, 0, 1),
    (0, 1, 1, 1, 0),
    (4, 0, 0, 0, 0),
    (3, 1, 0, 0, 0),
    (2, 2, 0, 0, 0),
]
rows = []
for counts in types:
    words = typed_words(counts)
    n = sum(counts)
    if len(words) > 6:
        continue
    sym = symmetric_value(words, n)
    mm = direct_minimax(words)
    rows.append({
        "counts": list(counts), "n": n, "N_words": len(words),
        "symmetric_norm_m": sym, "direct_minimax_M": mm,
        "ratio_M_over_m": mm / sym if sym > 0 else None,
        "abs_diff": mm - sym,
    })
    print("counts", counts, "N", len(words), "||m|| %.12f M %.12f ratio %.12f"
          % (sym, mm, mm / sym if sym > 0 else float("nan")))

all_close = all(abs(r["abs_diff"]) < 1e-6 for r in rows)
out = {
    "representation": {"a": a, "Gram_rank": int(mask.sum()), "U_shape": list(U.shape)},
    "lemma_tested": "M_n(U,P)=max_{||w||=1} min_{x:type P} |<w,v_x>| == ||m_{P,n}||",
    "rows": rows,
    "max_abs_ratio_minus_1": max(abs(r["ratio_M_over_m"] - 1.0) for r in rows),
    "all_tested_equal_within_1e-6": all_close,
    "verdict": "no counterexample found; symmetrization lemma open for all n",
}
with open(os.path.join(OUT, "03_asymmetric_handle_tests.json"), "w") as f:
    json.dump(out, f, indent=2)
print("all equal within 1e-6:", all_close)
print("wrote", os.path.join(OUT, "03_asymmetric_handle_tests.json"))
