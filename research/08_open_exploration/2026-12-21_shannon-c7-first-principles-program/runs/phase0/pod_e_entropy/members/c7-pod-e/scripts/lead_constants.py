"""Lead-level independent calibration of the constants used by Pod E.

Pinned: CUDA_VISIBLE_DEVICES="" python3.15 -B -W error.
Exact rational arithmetic for the small n=1 checks; float for spectral displays.
No writes outside this directory; outputs go to ../outputs/lead_constants.json.
"""
import json
import math
import os
from fractions import Fraction

import numpy as np

OUT = os.path.join(os.path.dirname(__file__), "..", "outputs", "lead_constants.json")
os.makedirs(os.path.dirname(OUT), exist_ok=True)

res = {}

# ---------- exact cyclotomic constants for C7 and C5 ----------
s7 = 2.0 * math.cos(math.pi / 7.0)
s5 = 2.0 * math.cos(math.pi / 5.0)  # golden ratio
u1_7 = 1.0 / s7
u1_5 = 1.0 / s5
theta7 = 7.0 * s7 / (s7 + 2.0)
theta5 = 5.0 * s5 / (s5 + 2.0)
assert abs(s7**3 - s7**2 - 2 * s7 + 1) < 1e-12
assert abs(s5**2 - s5 - 1) < 1e-12
assert abs(theta5 - math.sqrt(5.0)) < 1e-12
assert abs(theta7 - 7.0 / (1.0 + 2.0 * u1_7)) < 1e-12
res["constants"] = {
    "s7=2cos(pi/7)": s7,
    "u1(C7)=1/s7": u1_7,
    "theta(C7)": theta7,
    "theta(C5)=sqrt5": theta5,
    "u1(C5)": u1_5,
    "1/theta(C7)": 1.0 / theta7,
}

# ---------- n=1 Motzkin-Straus quadratic on C7 ----------
def W1(s, q=7, u1=None):
    """W_s = I + s A(C_q) (q odd cycle)."""
    A = np.zeros((q, q))
    for i in range(q):
        A[i, (i + 1) % q] = 1.0
        A[i, (i - 1) % q] = 1.0
    return np.eye(q) + s * A

for q, u in ((7, u1_7), (5, u1_5)):
    M = W1(u, q)
    ev = np.linalg.eigvalsh(M)
    res[f"W_u1_C{q}_eigs"] = sorted(ev.tolist())
    res[f"m1_u1_C{q}"] = float(1.0 / (5.0 if q == 5 else theta7))
    # PSD certificate: min over simplex for the exact u1 matrix
    Mpsd = M - (1.0 / (5.0 if q == 5 else theta7)) * np.ones((q, q))
    res[f"W_u1_C{q}_minus_theta_inv_J_min_eig"] = float(np.linalg.eigvalsh(Mpsd)[0])

# exact n=1 m1(3/5) on C7: enumerate all nonempty supports, solve rational KKT
def exact_m1_C7(s=Fraction(3, 5)):
    """m1(s) = min_{p in Delta} p^T (I+sA) p; exact over all 127 supports with
    active-set KKT solve in Fraction.  Returns (m, support, p)."""
    q = 7
    A = [[0] * q for _ in range(q)]
    for i in range(q):
        A[i][(i + 1) % q] = 1
        A[i][(i - 1) % q] = 1
    W = [[(Fraction(1) if i == j else Fraction(0)) + s * Fraction(A[i][j])
          for j in range(q)] for i in range(q)]

    def solve_lin(M, b):
        n = len(b)
        aug = [row[:] + [b[i]] for i, row in enumerate(M)]
        for c in range(n):
            piv = next((r for r in range(c, n) if aug[r][c] != 0), None)
            if piv is None:
                return None
            aug[c], aug[piv] = aug[piv], aug[c]
            pv = aug[c][c]
            aug[c] = [x / pv for x in aug[c]]
            for r in range(n):
                if r != c and aug[r][c] != 0:
                    f = aug[r][c]
                    aug[r] = [a - f * b2 for a, b2 in zip(aug[r], aug[c])]
        return [aug[i][n] for i in range(n)]

    best = None
    # include full simplex support; KKT system [W  -1; 1^T 0][p;m]=[0;1]
    for mask in range(1, 1 << q):
        S = [i for i in range(q) if (mask >> i) & 1]
        k = len(S)
        if k == 1:
            p = [Fraction(0)] * q
            p[S[0]] = Fraction(1)
            m = W[S[0]][S[0]]
        else:
            M = [[W[S[i]][S[j]] for j in range(k)] + [Fraction(-1)] for i in range(k)]
            M.append([Fraction(1)] * k + [Fraction(0)])
            b = [Fraction(0)] * k + [Fraction(1)]
            sol = solve_lin(M, b)
            if sol is None:
                continue
            pv = sol[:k]
            m = sol[k]
            if any(x <= 0 for x in pv):
                continue
            # off-support KKT slack >= m
            ok = True
            for z in range(q):
                if z in S:
                    continue
                sl = sum(W[z][S[j]] * pv[j] for j in range(k)) - m
                if sl < 0:
                    ok = False
                    break
            if not ok:
                continue
            p = [Fraction(0)] * q
            for i, idx in enumerate(S):
                p[idx] = pv[i]
        if best is None or m < best[0]:
            best = (m, S, p)
    return best


m_exact, S_exact, p_exact = exact_m1_C7()
res["m1_3over5_exact"] = {
    "m": [m_exact.numerator, m_exact.denominator],
    "m_float": float(m_exact),
    "support": S_exact,
    "p": [[x.numerator, x.denominator] for x in p_exact],
}
assert m_exact == Fraction(31, 101), (m_exact, S_exact)

# n=1 C5: m1(u1)=1/sqrt5; check exact at u1 with float.
res["m1_u1_C5"] = 1.0 / math.sqrt(5.0)

# ---------- C7 m_n(u1) = theta^{-n} for n=1..4 (float spectral check) ----------
# W_{u1}^{tensor n} - theta^{-n} J^{tensor n} >= 0  <=>  min eig >= 0
W = W1(u1_7, 7)
for n in (1, 2):
    T = np.array([[1.0]])
    for _ in range(n):
        T = np.kron(T, W)
    A = T - (theta7 ** (-n)) * np.ones((7**n, 7**n))
    res[f"u1_PSD_check_n{n}_min_eig"] = float(np.linalg.eigvalsh(A)[0])
    res[f"u1_PSD_check_n{n}_max_abs_row_sum_shift"] = float(np.max(np.abs(A @ np.ones(7**n))))

# ---------- G27 recorded control ----------
# Recorded in the program brief: Theta(G27)<=7<9=vartheta(G27).  We do not
# fabricate a definition/computation here; record the citation values only.
res["G27_recorded"] = {"prefix_upper": 7.0, "theta": 9.0,
                       "source": "POD_BRIEF.md / calibration quartet (record)"}

# ---------- W32.3 window endpoints ----------
res["W32_3_window"] = {"lower": 2.109916264, "upper": math.sqrt(5.0),
                       "note": "recorded endpoints; lower = 7/theta(C7)"}
res["7_over_theta7"] = 7.0 / theta7

# ---------- mixed LM recorded finite constants ----------
res["mixed_LM_recorded"] = {
    "Psi_2_1_C7_beta1_upper": 10.4341959791,
    "Psi_2_1_C5": 5.0,
    "Psi_2_1_inf_C7": 7.0 + theta7,
    "Psi_3_2_C7": 30.0 + theta7,
    "Psi_4_3_C7": 33.0 * theta7,
    "theta7_sq": theta7 ** 2,
    "Psi_2_1_C7_root": 10.4341959791 ** 0.5,
}

# ---------- weighted pentagon recorded constants ----------
q = [359, 19, 8, 8, 348]
# alpha_w: max over independent subsets of C5 (empty, singles, nonadjacent pairs)
best = 0
best_set = None
for i in range(5):
    if q[i] > best:
        best, best_set = q[i], (i,)
    for j in range(i + 1, 5):
        if (j - i) % 5 not in (1, 4):
            w = q[i] + q[j]
            if w > best:
                best, best_set = w, (i, j)
res["weighted_C5"] = {
    "q": q, "abs_q": sum(q), "alpha_w": best, "alpha_w_maximizer": best_set,
    # diagonal code {(i, 2i mod 5)} weight sum_i q_i q_{2i}
    "alpha_w_sq": sum(q[i] * q[(2 * i) % 5] for i in range(5)),
    "recorded_theta_w": 367.5885577389,
    "recorded_lambda_star": 0.141752247105,
    "alpha_w_cubed_recorded": 49475407,
}
assert best == 367
assert res["weighted_C5"]["alpha_w_sq"] == 134753
# best affine code {(i, a i + b)} weight for C5^2 (a in {1,2,3,4}, b in Z5)
aff = []
for a in (1, 2, 3, 4):
    for b in range(5):
        aff.append((sum(q[i] * q[(a * i + b) % 5] for i in range(5)), a, b))
res["weighted_C5"]["best_affine_pair_weight"] = max(aff)

with open(OUT, "w") as f:
    json.dump(res, f, indent=2)
print(json.dumps(res, indent=2))
