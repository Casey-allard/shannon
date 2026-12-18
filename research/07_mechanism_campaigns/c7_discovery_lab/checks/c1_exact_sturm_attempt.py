#!/usr/bin/env python3
# c1-certifier exact n=2 C1 attempt (not completed in the pass).
# Needs sympy. During the pass sympy 1.14 was installed under checks/_pydeps (81 MB,
# removed after the lead's stop order). Install it there to rerun:
#   python3 -m pip install --target=checks/_pydeps sympy
# Then: python3 checks/c1_exact_sturm_attempt.py S20
import sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / '_pydeps'))
try:
    import sympy as sp
except Exception as e:
    print('need sympy in checks/_pydeps:', e)
    raise

S21 = [0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S20 = [x for x in S21 if x != 48]


def build():
    s = sp.symbols('s')
    A = sp.zeros(7, 7)
    for i in range(7):
        A[i, (i + 1) % 7] = 1
        A[i, (i - 1) % 7] = 1
    W = sp.eye(7) + s * A
    W2 = sp.Matrix(49, 49, lambda i, j: W[i // 7, j // 7] * W[i % 7, j % 7])
    amat = sp.Matrix(49, 49, lambda i, j: int(A[i // 7, j // 7]) + int(A[i % 7, j % 7]))
    return s, W2, amat


def c1_exact(S, s, W2, amat, invert_method='solve'):
    # W2 is 49x49 over QQ[s]; S is the support.
    n = len(S)
    WS = W2.extract(S, S)
    ones = sp.ones(n, 1)
    t0 = time.time()
    if invert_method == 'inv':
        inv = WS.inv()
        u = inv * ones
    else:
        u = WS.LUsolve(ones)          # direct exact linear solve; avoids a dense inverse
    print('linear solve', n, round(time.time() - t0, 2), 's', flush=True)
    D = sp.cancel(sum(u))
    m = 1 / D
    p = [sp.cancel(m * u[i]) for i in range(n)]
    # h_x = (1/m) sum_y p_y W_xy a_xy  (x,y in S)
    h = []
    for i, xi in enumerate(S):
        val = 0
        for j, yj in enumerate(S):
            val += p[j] * W2[xi, yj] * amat[xi, yj]
        h.append(sp.cancel(val / m))
    E = sp.cancel(sum(p[i] * h[i] for i in range(n)))
    A2 = sp.cancel(sum(p[i] * h[i] ** 2 for i in range(n)))
    B2 = sp.cancel(sum(p[i] * p[j] * W2[S[i], S[j]] * amat[S[i], S[j]] ** 2 for i in range(n) for j in range(n)) / m)
    Hxy = sp.cancel(sum(p[i] * p[j] * W2[S[i], S[j]] * h[i] * h[j] for i in range(n) for j in range(n)) / m)
    C1 = sp.cancel(4 * A2 - E ** 2 + E - B2 - 2 * Hxy)
    return dict(D=D, m=m, p=p, h=h, E=E, A2=A2, B2=B2, Hxy=Hxy, C1=C1)


if __name__ == '__main__':
    name = sys.argv[1] if len(sys.argv) > 1 else 'S20'
    S = S20 if name == 'S20' else S21
    s, W2, amat = build()
    r = c1_exact(S, s, W2, amat)
    num, den = sp.fraction(r['C1'])
    print(name, 'C1 numerator degree', sp.degree(num, s), 'denominator degree', sp.degree(den, s), flush=True)
    print('num =', num, flush=True)
    print('den =', den, flush=True)
    # Then: exact Sturm count on [0.5549, .5636] (S21) / [0.5635, .60] (S20);
    # check sign of denominator and a positive sample. NOT RUN in this pass.
