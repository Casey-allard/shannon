"""Wedge A (S20-UB1) common utilities: Cayley graphs on Z_n^d, Lovasz spectral weights,
Fourier sector decomposition, Boolean-bootstrap leakage, distance to the min-face P_+.

Graphs supported (all Cayley on Z_n, strong powers):
  'C7'  : n=7, connection {+-1}
  'C7c' : n=7, connection {+-2,+-3}
  'C5'  : n=5, connection {+-1}
For each, lam[k] = 1-D Lovasz-optimal spectral weight at frequency class k=min(xi,n-xi).
Lambda_xi = prod_i lam[class(xi_i)], Lambda_0 = (n/theta)^d.  Energy identity for an
independent set I (g=1_I, ghat=fftn(g)):  sum_{xi!=0} Lambda_xi |ghat|^2 = n^d|I| - (n/theta)^d |I|^2.
"""
import itertools
import numpy as np
from scipy.optimize import linprog


def graph_data(name):
    if name == 'C7':
        n, conn = 7, (1,)
    elif name == 'C7c':
        n, conn = 7, (2, 3)
    elif name == 'C5':
        n, conn = 5, (1,)
    else:
        raise ValueError(name)
    m = n // 2
    # LP: f(0)=1, f(c)=f(-c)=a_c on connection set, fhat(k)>=0, maximize sum f
    A = [[-2 * np.cos(2 * np.pi * k * c / n) for c in conn] for k in range(1, m + 1)]
    r = linprog([-2] * len(conn), A_ub=A, b_ub=[1] * m, bounds=[(None, None)] * len(conn),
                method='highs')
    a = r.x
    lam = np.array([1 + sum(2 * a[j] * np.cos(2 * np.pi * k * conn[j] / n)
                            for j in range(len(conn))) for k in range(m + 1)])
    lam[np.abs(lam) < 1e-12] = 0.0
    theta = n / lam[0]
    adj1 = set()
    for c in conn:
        adj1.add(c % n)
        adj1.add((-c) % n)
    return dict(n=n, conn=conn, lam=lam, theta=theta, adj1=adj1, a=a)


def fclass(n, d):
    """array of shape (n,)*d x d? -> returns list of per-axis class arrays broadcastable"""
    k = np.minimum(np.arange(n), n - np.arange(n))
    return k


def sector_arrays(G, d):
    n, lam = G['n'], G['lam']
    k = fclass(n, d)
    zero_classes = [c for c in range(len(lam)) if lam[c] == 0]
    Lam = np.ones((n,) * d)
    has_zero = np.zeros((n,) * d, dtype=bool)
    cls_counts = {c: np.zeros((n,) * d, dtype=np.int64) for c in range(len(lam))}
    for ax in range(d):
        shape = [1] * d
        shape[ax] = n
        kk = k.reshape(shape)
        Lam = Lam * lam[kk]
        hz = np.isin(kk, zero_classes)
        has_zero = has_zero | np.broadcast_to(hz, (n,) * d)
        for c in cls_counts:
            cls_counts[c] = cls_counts[c] + np.broadcast_to((kk == c).astype(np.int64), (n,) * d)
    zero = np.zeros((n,) * d, dtype=bool)
    zero[(0,) * d] = True
    Om = has_zero & ~zero
    R = (~has_zero) & ~zero
    return Lam, Om, R, zero, cls_counts


def indicator(pts, n, d):
    g = np.zeros((n,) * d)
    for p in pts:
        g[tuple(int(v) % n for v in p)] = 1.0
    return g


def is_independent(pts, G, d):
    n = G['n']
    S = set(tuple(int(v) % n for v in p) for p in pts)
    near = [0] + sorted(G['adj1'])
    for p in S:
        for delta in itertools.product(near, repeat=d):
            if all(x == 0 for x in delta):
                continue
            q = tuple((p[i] + delta[i]) % n for i in range(d))
            if q in S:
                return False
    return True


def spectral_diagnostics(g, G, d):
    n = G['n']
    Lam, Om, R, zero, cc = sector_arrays(G, d)
    N = n ** d
    sz = g.sum()
    gh = np.fft.fftn(g)
    P = np.abs(gh) ** 2
    tot = P[~zero].sum()
    E = (Lam * P)[R].sum()
    E_pred = N * sz - (n / G['theta']) ** d * sz ** 2
    a = np.real(np.fft.ifftn(np.where(Om, gh, 0)))
    b = np.real(np.fft.ifftn(np.where(R, gh, 0)))
    mu = sz / N
    heavy = R & (Lam > 1.0)
    soft = R & (Lam <= 1.0)

    def lamnorm2(h, mask):
        hh = np.fft.fftn(h)
        return float((Lam * np.abs(hh) ** 2)[mask].sum() / N)

    nb = lamnorm2(b, R)
    out = dict(size=float(sz), rate=float(sz ** (1.0 / d)), theta_d=G['theta'] ** d,
               energy=float(E), energy_pred=float(E_pred),
               frac_Omega=float(P[Om].sum() / tot), frac_R=float(P[R].sum() / tot),
               frac_soft=float(P[soft].sum() / tot), frac_heavy=float(P[heavy].sum() / tot),
               meanLam_R=float(E / max(P[R].sum(), 1e-300)),
               b_Lam=nb)
    if nb > 1e-12:
        for nm, h in (('aa', a * a), ('ab', 2 * a * b), ('bb', b * b)):
            out['L_' + nm] = float(np.sqrt(lamnorm2(h, R) / nb))
            out['Lheavy_' + nm] = float(np.sqrt(lamnorm2(h, heavy) / nb))
        lhs = (1 - 2 * mu) * np.fft.fftn(b)
        rhs = np.fft.fftn(a * a + 2 * a * b + b * b)
        out['bootstrap_resid'] = float(np.abs((lhs - rhs)[R]).max())
    else:
        hh = np.fft.fftn(a * a)
        out['aa_leak_R_l2'] = float(np.sqrt((np.abs(hh) ** 2)[R].sum() / N))
    return out
