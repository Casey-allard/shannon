"""Seat Delta d5. Claim checked: which diagonal unions D_I = {(i, i+d) : i in Z7, d in I} of C7 x C7
(I subset Z7, up to translation and negation) have theta in Q(theta7), a unique optimal face, and
orbit values in Q(theta7) -- candidates for exactly computable NON-split gadgets."""
import itertools, math, sys, time, warnings
import numpy as np, cvxpy as cp, mpmath as mp
sys.path.insert(0, ".")
from d2_gadgets import th_problem, T7

KW = dict(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)


def diag_union(I):
    I = sorted(I)
    verts = [(i, d) for d in I for i in range(7)]
    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for p, (i, d) in enumerate(verts):
        for q, (j, e) in enumerate(verts):
            if p == q:
                continue
            dl = (j - i) % 7
            dl = dl if dl <= 3 else dl - 7
            if dl in (-1, 0, 1):
                s = (dl + e - d) % 7
                if s in (0, 1, 6):
                    A[p, q] = 1
    return A, verts


def solve(p):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        p.solve(**KW)
    return p.status


def rel(v):
    mp.mp.dps = 30
    return mp.pslq([mp.mpf(v), 1, mp.mpf(T7), mp.mpf(T7) ** 2], tol=1e-7, maxcoeff=500, maxsteps=10**5)


def main():
    seen = set()
    t0 = time.time()
    for r in range(2, 7):
        for I in itertools.combinations(range(7), r):
            cands = [tuple(sorted(((m * d + s) % 7) for d in I)) for s in range(7) for m in (1, -1)]
            key = min(cands)
            if key in seen:
                continue
            seen.add(key)
            A, verts = diag_union(key)
            p, x = th_problem(A)
            st = solve(p)
            th = p.value
            xv = np.array(x.value).ravel()
            orb = [xv[k * 7:(k + 1) * 7].mean() for k in range(len(key))]
            spread = max(np.ptp(xv[k * 7:(k + 1) * 7]) for k in range(len(key)))
            print(f"I={key} n={len(verts)} theta={th:.9f} rel={rel(th)} orbit x={['%.7f' % o for o in orb]} "
                  f"in-orbit spread={spread:.1e} {st}", flush=True)
            print(f"     orbit rels: {[rel(o) for o in orb]}", flush=True)
    print(f"{time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
