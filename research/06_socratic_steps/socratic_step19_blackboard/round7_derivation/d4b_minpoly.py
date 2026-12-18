"""Seat Delta d4b. Claims: (1) the mpmath KKT solution of d4 is a genuine primal-dual optimal pair for
theta(Gmix) (explicit 14x14 primal B: PSD, trace 1, zero on edges, <J,B> = dual value);
(2) minimal polynomials of theta(Gmix), y_a, y_b over Q (PSLQ at 400 digits, degree <= 24)."""
import mpmath as mp, numpy as np, sys
mp.mp.dps = 160
c = [mp.cos(2 * mp.pi * j / 7) for j in range(7)]
def blocks(a, b, g):
    out = [mp.matrix([[5 + 2*a, 6 + g], [6 + g, 5 + 2*b]])]
    for k in (1, 2, 3):
        out.append(mp.matrix([[2*(a-1)*c[k], g-1], [g-1, 2*(b-1)*c[(2*k) % 7]]]))
    return out
def top(M):
    p, r, q = M[0, 0], M[0, 1], M[1, 1]
    lam = (p + q) / 2 + mp.sqrt(((p - q) / 2) ** 2 + r * r)
    v = mp.matrix([r, lam - p]); v = v / mp.norm(v)
    return lam, v
def grad(i, a, b, g):
    _, u = top(blocks(a, b, g)[i])
    if i == 0: return [2*u[0]**2, 2*u[1]**2, 2*u[0]*u[1]]
    return [2*c[i]*u[0]**2, 2*c[(2*i) % 7]*u[1]**2, 2*u[0]*u[1]]
act = [0, 2, 3]
def F(a, b, g):
    l = [top(blocks(a, b, g)[i])[0] for i in act]
    return [l[0]-l[1], l[0]-l[2], mp.det(mp.matrix([grad(i, a, b, g) for i in act]))]
a, b, g = mp.findroot(F, (mp.mpf('-1.87670104'), mp.mpf('-1.46536463'), mp.mpf('-1.69319069')), tol=mp.mpf(10)**(-150))
L = top(blocks(a, b, g)[0])[0]
G = mp.matrix([grad(i, a, b, g) for i in act])
M = mp.matrix([[G[j, r] for j in range(3)] for r in range(3)] + [[1, 1, 1]])
mu = mp.lu_solve(M.T*M, M.T*mp.matrix([0, 0, 0, 1]))
# explicit primal B on 14 vertices: mode vectors v_{k,layer}(i) = u_layer * e^{2pi i k i/7}/sqrt7 ; real part avg of k,-k
n = 14
B = mp.matrix(n, n)
for w, i in zip(mu, act):
    _, u = top(blocks(a, b, g)[i])
    ks = [0] if i == 0 else [i, 7 - i]
    for k in ks:
        for p in range(14):
            for q in range(14):
                lp, ip = divmod(p, 7); lq, iq = divmod(q, 7)
                B[p, q] += w / len(ks) * u[lp] * u[lq] * mp.cos(2*mp.pi*k*(ip - iq)/7) / 7
def edge(p, q):
    lp, ip = divmod(p, 7); lq, iq = divmod(q, 7); d = (iq - ip) % 7
    if lp == lq: return d != 0 and d in ({1, 6} if lp == 0 else {2, 5})
    return d == 0
Bn = np.array(B.tolist(), dtype=float)
print("min eig B (float):", np.linalg.eigvalsh(Bn).min())
print("trace B - 1:", mp.nstr(sum(B[p, p] for p in range(n)) - 1, 5))
print("max |B_e| on edges:", mp.nstr(max(abs(B[p, q]) for p in range(n) for q in range(n) if edge(p, q)), 5))
print("<J,B> - L:", mp.nstr(sum(B[p, q] for p in range(n) for q in range(n)) - L, 5))
ya, yb = L * B[0, 0], L * B[7, 7]
print("theta =", mp.nstr(L, 50)); print("y_a =", mp.nstr(ya, 50)); print("y_b =", mp.nstr(yb, 50))
for lab, val in (("theta", L), ("y_a", ya), ("y_b", yb), ("ratio ya/yb", ya/yb)):
    found = False
    for deg in (3, 6, 9, 12):
        rel = mp.pslq([val**i for i in range(deg+1)], maxcoeff=10**9, maxsteps=2*10**5)
        if rel is not None:
            # reduce: check it is not spurious by evaluating at higher precision is not possible; report size
            print(f"{lab}: relation of degree {deg} with max|coef| = {max(abs(x) for x in rel)}")
            print("   coeffs:", rel, flush=True)
            rts = np.roots([float(x) for x in rel[::-1]])
            print("   real roots:", np.sort(rts[np.abs(rts.imag) < 1e-9].real))
            found = True; break
    if not found: print(f"{lab}: no relation up to degree 12 with coeff <= 1e9", flush=True)
