"""Probe (a): exact minimum l2 / TV / KL(q||p) distance from q=1_I/|I| (I a max IS of G^d) to the
Lovasz min-face P_+(G^d) = {p>=0, sum p = 1, phat(xi)=0 for all xi in R}  (R = nonzero xi with
Lambda_xi>0, a product set S^d minus 0).  Constraint encoded via sparse mode products with a real
orthonormal basis U of the 1-D frequency set S.  Also reports the affine (positivity-free) l2 distance
||P_R q||_2 (FFT, exact), and relative distances (divided by ||q||_2 = |I|^{-1/2}).
Usage: dist_probe.py GRAPH d SETSPEC [norms]   SETSPEC = json orbit file index or seed file"""
import sys, os, json, time, itertools
import numpy as np
import scipy.sparse as sp
import cvxpy as cp
sys.path.insert(0, os.path.dirname(__file__))
from wa_common import graph_data, indicator, sector_arrays, is_independent


def basis(G):
    n, lam = G['n'], G['lam']
    x = np.arange(n)
    cols = [np.ones(n) / np.sqrt(n)]
    for k in range(1, len(lam)):
        if lam[k] != 0:
            cols.append(np.sqrt(2.0 / n) * np.cos(2 * np.pi * k * x / n))
            cols.append(np.sqrt(2.0 / n) * np.sin(2 * np.pi * k * x / n))
    return np.array(cols).T  # n x s


def face_constraints(G, d, p):
    n = G['n']
    U = basis(G)
    s = U.shape[1]
    cons, y = [], p
    for k in range(d):
        M = sp.kron(sp.identity(s ** k), sp.kron(sp.csr_matrix(U.T), sp.identity(n ** (d - k - 1)))).tocsr()
        if k < d - 1:
            z = cp.Variable(M.shape[0])
            cons.append(z == M @ y)
            y = z
        else:
            target = np.zeros(s ** d)
            target[0] = n ** (-d / 2)
            cons.append(M @ y == target)
    return cons


def distances(G, d, pts, norms=('l2', 'tv', 'kl', 'pi'), solver='CLARABEL'):
    n = G['n']
    N = n ** d
    g = indicator(pts, n, d)
    m = g.sum()
    q = (g / m).ravel()
    Lam, Om, R, zero, _ = sector_arrays(G, d)
    qh = np.fft.fftn(g / m)
    aff = float(np.sqrt((np.abs(qh) ** 2)[R].sum() / N))
    out = dict(size=int(m), aff_l2=aff, aff_l2_rel=aff * np.sqrt(m))
    supp = np.flatnonzero(q > 0)
    for nm in norms:
        p = cp.Variable(N, nonneg=True)
        cons = face_constraints(G, d, p)
        if nm == 'l2':
            obj = cp.Minimize(cp.sum_squares(p - q))
        elif nm == 'tv':
            obj = cp.Minimize(0.5 * cp.norm1(p - q))
        elif nm == 'pi':
            obj = cp.Maximize(cp.sum(p[supp]))
        else:
            obj = cp.Maximize(cp.sum(cp.log(p[supp])) / m)
        prob = cp.Problem(obj, cons)
        t0 = time.time()
        try:
            prob.solve(solver=solver)
        except Exception as e:
            out[nm] = None
            out[nm + '_err'] = str(e)[:200]
            continue
        v = prob.value
        if nm == 'l2':
            out['l2'] = float(np.sqrt(max(v, 0)))
            out['l2_rel'] = out['l2'] * np.sqrt(m)
        elif nm == 'tv':
            out['tv'] = float(v)
        elif nm == 'pi':
            out['pi'] = float(v)
            out['neglog_pi'] = float(-np.log(v))
            out['log_deficit'] = float(d * np.log(G['theta']) - np.log(m))
        else:
            out['kl'] = float(-np.log(m) - v)
        out[nm + '_status'] = prob.status
        out[nm + '_sec'] = round(time.time() - t0, 2)
        # verify feasibility of the returned p
        pv = np.maximum(p.value, 0).reshape((n,) * d)
        ph = np.fft.fftn(pv)
        out[nm + '_face_resid'] = float(np.abs(ph[R]).max())
    return out


if __name__ == '__main__':
    gname, d, spec = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    norms = sys.argv[4].split(',') if len(sys.argv) > 4 else ['l2', 'tv', 'kl', 'pi']
    G = graph_data(gname)
    HERE = os.path.dirname(os.path.abspath(__file__))
    sets = []
    if spec.endswith('.json'):
        J = json.load(open(spec))
        for j, o in enumerate(J['orbits']):
            sets.append((f'orb{j}(x{o["count"]})', o['points']))
    elif spec == 'I5':
        sets.append(('I5', [(t, 2 * t) for t in range(5)]))
    elif spec == 'P3':
        sets.append(('P3', [x for x in itertools.product(range(7), repeat=3)
                            if (x[0] + 2 * x[1] + 3 * x[2]) % 7 == 0]))
    else:
        sets.append((os.path.basename(spec),
                     [list(map(int, l.split())) for l in open(spec) if l.strip()]))
    res = []
    for lab, pts in sets:
        o = distances(G, d, pts, norms)
        o.update(label=lab, graph=gname, d=d)
        res.append(o)
        print(json.dumps({k: (round(v, 6) if isinstance(v, float) else v) for k, v in o.items()}), flush=True)
    od = os.path.join(HERE, 'out')
    tag = os.path.basename(spec).replace('.json', '').replace('.txt', '')
    json.dump(res, open(os.path.join(od, f'dist_{gname}_d{d}_{tag}_' + '-'.join(norms) + '.json'), 'w'), indent=1)
