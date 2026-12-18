"""Seat beta b2.  Claim checked: the layer-coupling direction E = (1,-1) x (1,-1) is NOT in the optimal face
of Gmix x Gmix (Lemma beta-1 / Consequence 2), contrary to Seat Delta's [NUMERICAL] span 7e-3.

Method (rigorous one-sided bound).  For layer-constant weights c = 1 + eta*E > 0,
    f(eta) := theta(Gmix^2, c) = min_A max_k lambda_max(B_k(A)),
where A runs over Z7^2-invariant edge-supported symmetric matrices and B_k are the 4x4 Hermitian Fourier
blocks of sqrt(c)sqrt(c)^T + A.  ANY A gives an upper bound on f(eta) (evaluated here by numpy eigvalsh on
the solver's A).  For every face point x:  eta*<E,x> <= f(eta) - theta^2  and  -eta*<E,x> <= f(-eta) - theta^2.
Hence   span_F(E) <= [ub f(eta) + ub f(-eta) - 2 theta^2] / eta.
theta^2 is taken from Seat Delta's 160-digit value of theta(Gmix).
A face with a genuine coupling span s would force the right side >= s for every eta; a single point gives O(eta).
"""
import itertools, math, sys, time, warnings
import numpy as np
import cvxpy as cp

TH_GMIX = 5.98434209596333596772160830055469977731859
YA, YB = 0.407086672994725792678418, 0.447819340714322202710383
W = np.exp(2j * np.pi / 7)


def layer_disp(Sa, Sb, T):
    """displacement sets for a bicirculant: adj[(l,m)] = set of d with (i,l)~(i+d,m); 'eq' marks same vertex."""
    adj = {(0, 0): set(Sa), (1, 1): set(Sb), (0, 1): set(T), (1, 0): {(-t) % 7 for t in T}}
    return adj


def product_structure(adjG, adjH):
    """strong product of two bicirculants. layers (l1,l2) -> index 2*l1+l2. returns dict (p,q) -> list of d in Z7^2."""
    def rel(adj, l, m):
        # list of (d, kind) with kind 'eq' or 'adj'
        out = [(d, "adj") for d in adj[(l, m)]]
        if l == m:
            out.append((0, "eq"))
        return out
    edges = {}
    for l1, l2, m1, m2 in itertools.product(range(2), repeat=4):
        p, q = 2 * l1 + l2, 2 * m1 + m2
        lst = []
        for (d1, k1) in rel(adjG, l1, m1):
            for (d2, k2) in rel(adjH, l2, m2):
                if k1 == "eq" and k2 == "eq":
                    continue
                lst.append((d1 % 7, d2 % 7))
        edges[(p, q)] = sorted(set(lst))
    return edges


def build(edges, nl):
    """variables a[p,q,d] with a[q,p,-d] = a[p,q,d]; returns (vars, function k -> (Re, Im) cvxpy/numpy blocks)."""
    var_index = {}
    for (p, q), lst in edges.items():
        for d in lst:
            key = (p, q, d)
            mkey = (q, p, ((-d[0]) % 7, (-d[1]) % 7))
            if key in var_index or mkey in var_index:
                continue
            var_index[key] = len(var_index)
    def idx(p, q, d):
        key = (p, q, d)
        if key in var_index:
            return var_index[key]
        return var_index[(q, p, ((-d[0]) % 7, (-d[1]) % 7))]
    nv = len(var_index)
    # coefficient tensors: block_k[p,q] = sum_v a_v * coef[k][p,q,v]
    coefs = {}
    for k in itertools.product(range(7), repeat=2):
        C = np.zeros((nl, nl, nv), dtype=complex)
        for (p, q), lst in edges.items():
            for d in lst:
                C[p, q, idx(p, q, d)] += W ** (k[0] * d[0] + k[1] * d[1])
        coefs[k] = C
    return nv, coefs


def half_ks():
    seen, out = set(), []
    for k in itertools.product(range(7), repeat=2):
        mk = ((-k[0]) % 7, (-k[1]) % 7)
        if mk in seen:
            continue
        seen.add(k); out.append(k)
    return out


def solve(nv, coefs, c, nl, N):
    a = cp.Variable(nv)
    t = cp.Variable()
    sq = np.sqrt(c)
    cons = []
    for k in half_ks():
        C = coefs[k]
        Re = sum(a[v] * C[:, :, v].real for v in range(nv))
        Im = sum(a[v] * C[:, :, v].imag for v in range(nv))
        if k == (0, 0):
            Re = Re + N * np.outer(sq, sq)
        M = cp.bmat([[t * np.eye(nl) - Re, Im], [-Im, t * np.eye(nl) - Re]])
        cons.append(M >> 0)
    pr = cp.Problem(cp.Minimize(t), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pr.solve(solver="CLARABEL", tol_gap_abs=1e-13, tol_gap_rel=1e-13, tol_feas=1e-13, max_iter=500)
    av = np.array(a.value).ravel()
    # rigorous upper bound from the returned A
    ub = -np.inf
    for k in half_ks():
        B = np.tensordot(coefs[k], av, axes=([2], [0]))
        if k == (0, 0):
            B = B + N * np.outer(sq, sq)
        B = (B + B.conj().T) / 2
        ub = max(ub, np.linalg.eigvalsh(B)[-1])
    return pr.value, ub, pr.status


def run(name, G, H, thG, thH, yG, yH):
    edges = product_structure(G, H)
    nl, N = 4, 49
    nv, coefs = build(edges, nl)
    E = np.array([1.0, -1.0, -1.0, 1.0])
    th2 = thG * thH
    v0, ub0, st = solve(nv, coefs, np.ones(4), nl, N)
    prod_pt = N * np.array([yG[0] * yH[0], yG[0] * yH[1], yG[1] * yH[0], yG[1] * yH[1]])
    e0 = float(E @ prod_pt)
    print(f"{name}: #multipliers={nv}  theta(prod) solver={v0:.12f} ub={ub0:.12f}  thG*thH={th2:.12f}  [{st}]", flush=True)
    print(f"   <E, product point> = {e0:.9f}")
    for eta in (1e-1, 1e-2, 1e-3, 3e-4, 1e-4):
        vp, ubp, sp = solve(nv, coefs, 1 + eta * E, nl, N)
        vm, ubm, sm = solve(nv, coefs, 1 - eta * E, nl, N)
        span_ub = (ubp + ubm - 2 * th2) / eta
        hi = (ubp - th2) / eta
        lo = (th2 - ubm) / eta
        print(f"   eta={eta:.0e}: ub f(+)={ubp:.12f} ub f(-)={ubm:.12f}  face <E,x> in [{lo:.7f}, {hi:.7f}]  span <= {span_ub:.3e}  [{sp},{sm}]", flush=True)


def main():
    t0 = time.time()
    gmix = layer_disp({1, 6}, {2, 5}, {0})
    run("Gmix x Gmix", gmix, gmix, TH_GMIX, TH_GMIX, (YA, YB), (YA, YB))
    # positive control: K2[C7] (two C7 layers completely joined): face is a segment in the layer masses,
    # so K2[C7]^2 = K4[C7^2] has coupling span 2*theta7^2 = 22.01; the bound must plateau there.
    t7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    ctrl = layer_disp({1, 6}, {1, 6}, set(range(7)))
    run("CONTROL K2[C7] x K2[C7]", ctrl, ctrl, t7, t7, (t7 / 14, t7 / 14), (t7 / 14, t7 / 14))
    print(f"elapsed {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
