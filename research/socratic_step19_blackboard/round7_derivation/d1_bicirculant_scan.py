"""Seat Delta, round 7 -- script d1.

Claim checked: which Z7-bicirculant gadgets (14 vertices, two orbits under the Z7 shift) have
  (a) theta(G) in Q(theta7) (small-height PSLQ relation in basis 1, t, t^2, t = theta(C7)),
  (b) an orbit-constant optimal point y = (y_a, y_b) whose coordinates are in Q(theta7),
  (c) y_a / theta(G) irrational, i.e. the orbit point is NOT Galois-proportional.
Only numerics + PSLQ (identification is a hypothesis; exact confirmation is a later script).

Vertex (i, L), i in Z7, L in {0 (layer a), 1 (layer b)}.
  (i,0) ~ (j,0) iff j - i in Sa ;  (i,1) ~ (j,1) iff j - i in Sb ;  (i,0) ~ (j,1) iff j - i in T.
"""
import itertools, math, sys, time
import numpy as np
import cvxpy as cp
import mpmath as mp

T7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def bicirculant(Sa, Sb, T):
    n = 14
    A = np.zeros((n, n), dtype=int)
    for i in range(7):
        for j in range(7):
            if (j - i) % 7 in Sa and i != j:
                A[i, j] = A[j, i] = 1
            if (j - i) % 7 in Sb and i != j:
                A[7 + i, 7 + j] = A[7 + j, 7 + i] = 1
            if (j - i) % 7 in T:
                A[i, 7 + j] = A[7 + j, i] = 1
    return A


def theta_TH(A, extra=None):
    """max sum x over TH(G): Y psd (n+1), Y00=1, Yii=Y0i, Yij=0 on edges."""
    n = A.shape[0]
    Y = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [Y >> 0, Y[0, 0] == 1]
    cons += [Y[i + 1, i + 1] == Y[0, i + 1] for i in range(n)]
    cons += [Y[i + 1, j + 1] == 0 for i in range(n) for j in range(i + 1, n) if A[i, j]]
    x = cp.diag(Y)[1:]
    obj = cp.sum(x)
    if extra is not None:
        cons += extra(x)
    prob = cp.Problem(cp.Maximize(obj), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return prob.value, np.array(x.value).ravel()


def face_span(A, th, f, delta):
    """range of linear functional f.x over {x in TH : sum x >= th - delta}."""
    n = A.shape[0]
    vals = []
    for sgn in (1, -1):
        Y = cp.Variable((n + 1, n + 1), symmetric=True)
        cons = [Y >> 0, Y[0, 0] == 1]
        cons += [Y[i + 1, i + 1] == Y[0, i + 1] for i in range(n)]
        cons += [Y[i + 1, j + 1] == 0 for i in range(n) for j in range(i + 1, n) if A[i, j]]
        x = cp.diag(Y)[1:]
        cons += [cp.sum(x) >= th - delta]
        prob = cp.Problem(cp.Maximize(sgn * (f @ x)), cons)
        prob.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        vals.append(sgn * prob.value)
    return vals[0] - vals[1]


def in_Qtheta7(v, tol=1e-7, maxc=2000):
    mp.mp.dps = 30
    rel = mp.pslq([mp.mpf(v), 1, mp.mpf(T7), mp.mpf(T7) ** 2], tol=tol, maxcoeff=maxc, maxsteps=10**5)
    return rel


def sym_sets():
    base = [frozenset(), frozenset({1, 6}), frozenset({2, 5}), frozenset({3, 4})]
    out = set()
    for r in range(4):
        for c in itertools.combinations(base[1:], r):
            s = frozenset().union(*c) if c else frozenset()
            out.add(s)
    return sorted(out, key=lambda s: (len(s), sorted(s)))


def main():
    t0 = time.time()
    Sa = frozenset({1, 6})
    seen = set()
    rows = []
    for Sb in sym_sets():
        if Sb == Sa:
            continue  # identical layers -> vertex-transitive (swap + negation)
        for r in range(1, 4):
            for T in itertools.combinations(range(7), r):
                # canonical up to translation of T (relabel layer b) and negation
                cands = []
                for s in range(7):
                    for m in (1, -1):
                        cands.append(tuple(sorted(((m * t + s) % 7) for t in T)))
                key = (tuple(sorted(Sb)), min(cands))
                if key in seen:
                    continue
                seen.add(key)
                A = bicirculant(Sa, Sb, set(T))
                th, x = theta_TH(A)
                ya, yb = x[:7].mean(), x[7:].mean()
                rth = in_Qtheta7(th)
                rya = in_Qtheta7(ya)
                rows.append((sorted(Sb), list(T), th, ya, yb, rth, rya))
                print(f"Sb={sorted(Sb)} T={list(T)} theta={th:.9f} ya={ya:.9f} yb={yb:.9f} "
                      f"rel_theta={rth} rel_ya={rya}", flush=True)
                if time.time() - t0 > 100:
                    print("time budget reached", flush=True)
                    return
    print(f"done in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
