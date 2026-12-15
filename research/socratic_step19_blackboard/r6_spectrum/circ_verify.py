"""Exact verification (SymPy, Q(zeta7)) of a circulant fitting matrix for the OR-power C7bar^{*n}:
given Fourier support S, solve for c with g(d) = sum_{a in S} c_a zeta^{a.d} = 0 on D = {0,±1}^n minus 0 and
g(0) = 1; then build M[x,y] = g(x-y) on Z7^n numerically and check rank and the zero pattern."""
import itertools, json, sys
import sympy as sp
import numpy as np
S = json.loads(sys.argv[1]); n = len(S[0])
zeta = sp.exp(2 * sp.pi * sp.I / 7)
B = list(itertools.product((-1, 0, 1), repeat=n))
D = [d for d in B if any(d)]
c = sp.symbols(f"c0:{len(S)}")
eqs = [sum(ci * sp.expand_complex(zeta ** (sum(a[j] * d[j] for j in range(n)) % 7)) for ci, a in zip(c, S)) for d in D]
eqs.append(sum(c) - 1)  # g(0) = 1
sol = sp.solve(eqs, c, dict=True)
print("exact solutions found:", len(sol))
if sol:
    s0 = sol[0]
    cv = [complex(sp.N(sp.nsimplify(s0.get(ci, ci)).subs({k: 0 for k in c}), 30)) for ci in c]
    z = np.exp(2j * np.pi / 7)
    pts = list(itertools.product(range(7), repeat=n))
    g = {x: sum(cc * z ** (sum(a[j] * x[j] for j in range(n)) % 7) for cc, a in zip(cv, S)) for x in pts}
    M = np.array([[g[tuple((x[j] - y[j]) % 7 for j in range(n))] for y in pts] for x in pts])
    Dm = {tuple(d % 7 for d in dd) for dd in D}
    zero_ok = max(abs(g[d]) for d in Dm)
    print(json.dumps({"n": n, "|S|": len(S), "rank(M)": int(np.linalg.matrix_rank(M, tol=1e-8)),
                      "max|g| on D": zero_ok, "g(0)": abs(g[(0,) * n]),
                      "free_params": [str(k) for k in c if k not in s0]}))
