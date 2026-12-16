"""Seat Delta, round 7 -- script d3 (symmetry-reduced; replaces a dense 197x197 attempt that hit
the 2-minute cap).

Claim checked (sigma-free part of the first-order gadget-pair criterion, Theorem D-B):
For Z7-bicirculant gadgets G, H (layers a, b), the rational "layer-coupling" functional
  <E, x> = sum_{orbits O=(p,q)} s(O) * x_O,   s = +1 on (a,a),(b,b), -1 on (a,b),(b,a),
(x_O = common value on the 49-vertex orbit O of Z7 x Z7) has a NONDEGENERATE range over the optimal
face F_{G x H}, versus a range ~ sqrt(delta) (degenerate).

Symmetry reduction: Z7 x Z7 acts freely on V(G x H) with 4 orbits; an invariant moment matrix
block-diagonalises by characters chi_{k,l} into 49 Hermitian 4x4 blocks; the trivial block is
bordered by the x-row.  An invariant linear objective over an invariant convex set is optimised at
an invariant point, so this is exact (not a restriction).
"""
import sys, time, math, itertools
import numpy as np
import cvxpy as cp

LAYERS = {
    "G1": ({1, 6}, {1, 3, 4, 6}, {0}),     # split control: C7 u C7bar + matching
    "Gmix": ({1, 6}, {2, 5}, {0}),         # Cay(+-1), Cay(+-2) + matching
    "Gmix3": ({1, 6}, {3, 4}, {0}),        # Cay(+-1), Cay(+-3) + matching
}
KW = dict(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)


def adj1(spec):
    """adjacency predicate of a bicirculant: ((i,p),(j,q)) -> bool, p,q in {0,1}."""
    Sa, Sb, T = spec
    def f(i, p, j, q):
        d = (j - i) % 7
        if p == q:
            return d != 0 and d in (Sa if p == 0 else Sb)
        return (d in T) if p == 0 else (((-d) % 7) in T)
    return f


def build(specs, complement=False):
    """specs: list of bicirculant specs (1 or 2 factors).  Returns problem pieces.
    complement=True builds TH of the complement of the strong product."""
    r = len(specs)
    adjs = [adj1(s) for s in specs]
    orbits = list(itertools.product((0, 1), repeat=r))          # layer tuples
    shifts = list(itertools.product(range(7), repeat=r))         # group elements
    no, ns = len(orbits), len(shifts)
    # adjacency in the strong product between rep(O)=(0..0,layers O) and (d, layers O')
    def adjacent(O, O2, d):
        if all(di == 0 for di in d) and O == O2:
            return False
        for k in range(r):
            same = (d[k] == 0 and O[k] == O2[k])
            if not (same or adjs[k](0, O[k], d[k], O2[k])):
                return False
        return True
    # variables y[O,O2,d], with symmetry y[O,O2,d] = y[O2,O,-d]
    idx = {}
    nv = 0
    for a, O in enumerate(orbits):
        for b, O2 in enumerate(orbits):
            for d in shifts:
                key = (a, b, d)
                mkey = (b, a, tuple((-di) % 7 for di in d))
                if mkey in idx:
                    idx[key] = idx[mkey]
                else:
                    idx[key] = nv
                    nv += 1
    y = cp.Variable(nv)
    x = cp.Variable(no)
    cons = []
    def edge(O, O2, d):
        if not complement:
            return adjacent(O, O2, d)
        same = all(di == 0 for di in d) and O == O2
        return (not same) and (not adjacent(O, O2, d))
    zero = sorted({idx[(a, b, d)] for a, O in enumerate(orbits) for b, O2 in enumerate(orbits)
                   for d in shifts if edge(O, O2, d)})
    if zero:
        cons.append(y[zero] == 0)
    d0 = tuple([0] * r)
    cons.append(cp.hstack([y[idx[(a, a, d0)]] for a in range(no)]) == x)
    # Fourier blocks
    w = 2 * math.pi / 7
    for chi in shifts:
        C = np.zeros((no, no, nv))
        S = np.zeros((no, no, nv))
        for a in range(no):
            for b in range(no):
                for d in shifts:
                    ang = w * sum(c * di for c, di in zip(chi, d))
                    C[a, b, idx[(a, b, d)]] += math.cos(ang)
                    S[a, b, idx[(a, b, d)]] += math.sin(ang)
        Re = [[C[a, b] @ y for b in range(no)] for a in range(no)]
        Im = [[S[a, b] @ y for b in range(no)] for a in range(no)]
        if all(c == 0 for c in chi):
            top = cp.hstack([cp.Constant(np.ones(1))] + [cp.reshape(math.sqrt(ns) * x[a], (1,), order="C")
                                                       for a in range(no)])
            rows = [top]
            for a in range(no):
                rows.append(cp.hstack([cp.reshape(math.sqrt(ns) * x[a], (1,), order="C")] +
                                      [cp.reshape(Re[a][b], (1,), order="C") for b in range(no)]))
            M = cp.vstack(rows)
            cons.append((M + M.T) / 2 >> 0)
        else:
            if tuple((-c) % 7 for c in chi) < chi:
                continue  # conjugate block is redundant
            R = cp.bmat([[Re[a][b] for b in range(no)] for a in range(no)])
            I = cp.bmat([[Im[a][b] for b in range(no)] for a in range(no)])
            M = cp.bmat([[R, -I], [I, R]])
            cons.append((M + M.T) / 2 >> 0)
    total = ns * cp.sum(x)
    return x, total, cons, orbits


def theta_sym(specs):
    x, total, cons, orbits = build(specs)
    p = cp.Problem(cp.Maximize(total), cons)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        p.solve(**KW)
    if p.status != "optimal":
        print(f"    [theta_sym status: {p.status}]", flush=True)
    return p.value, np.array(x.value), orbits


def range_sym(specs, f, lb):
    x, total, cons, orbits = build(specs)
    out, st = [], []
    for s in (1, -1):
        p = cp.Problem(cp.Maximize(s * (f @ x)), cons + [total >= lb])
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            p.solve(**KW)
        out.append(s * p.value)
        st.append(p.status)
    return out, st


def main():
    names = sys.argv[1:] or ["G1"]
    for name in names:
        spec = LAYERS[name]
        t0 = time.time()
        th, y, _ = theta_sym([spec])
        print(f"{name}: theta={th:.10f}  y=(a {y[0]:.10f}, b {y[1]:.10f})  ({time.time()-t0:.1f}s)", flush=True)
        t0 = time.time()
        th2, y2, orbits = theta_sym([spec, spec])
        print(f"  {name}^2: theta={th2:.9f}, theta^2={th*th:.9f}  ({time.time()-t0:.1f}s)", flush=True)
        f = np.array([1.0 if O[0] == O[1] else -1.0 for O in orbits])
        prod = float(f @ np.kron(y, y))
        print(f"  coupling at product point: {prod:.9f}", flush=True)
        for delta in (1e-4, 1e-6):
            t0 = time.time()
            (mx, mn), st = range_sym([spec, spec], f, th * th - delta)
            print(f"  delta={delta:.0e}: coupling range [{mn:.7f}, {mx:.7f}] span={mx-mn:.3e} "
                  f"status={st} ({time.time()-t0:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
