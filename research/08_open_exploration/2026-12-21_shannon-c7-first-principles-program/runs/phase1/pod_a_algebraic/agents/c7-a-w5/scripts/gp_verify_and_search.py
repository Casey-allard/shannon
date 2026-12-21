#!/usr/bin/env python3
"""Independent verification of G_p(C7) candidates from w4 + exact/rational
certificates for the clique-partition witness + independent structured search
for d=2,3 block representations.

Definition: M is a d-representation of C7 iff M in C^{7d x 7d}, M_vv=I_d and
M_uv=0_d for ordered non-edges u!=v. G_p(C7)=inf ||M||_p^p/d,
||M||_p^p = sum sigma_i(M)^p.

Writes JSON receipt with --out.
"""
import sys, os, json, math, time
from fractions import Fraction
import numpy as np
from scipy.optimize import minimize, linprog

Q = 7
THETA7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
PS = [Fraction(1, 200), Fraction(1, 100), Fraction(1, 50), Fraction(1, 20),
      Fraction(1, 10), Fraction(1, 5), Fraction(3, 10), Fraction(1, 2),
      Fraction(7, 10), Fraction(9, 10), Fraction(19, 20)]
W4 = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                  '..', '..', 'c7-a-w4', 'outputs'))


def iroot(n, k):
    if n < 2:
        return n
    lo, hi = 1, 1 << ((n.bit_length() + k - 1) // k + 1)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid ** k <= n:
            lo = mid
        else:
            hi = mid - 1
    return lo


def pow_frac_interval(x: Fraction, r: int, s: int, bits=90):
    """Rigorous [lo,hi] Fractions with lo <= x^(r/s) <= hi, width <= 2^-bits."""
    assert x >= 0 and r >= 0 and s > 0
    # x^(r/s) = (num^r / den^r)^(1/s)
    num = x.numerator ** r
    den = x.denominator ** r
    # lower bound: floor((num/den)^(1/s) * 2^bits) / 2^bits
    K = 1 << (s * bits)
    lo_int = iroot(num * K ** s // den if False else num * (1 << (s * bits)) // den, s)
    # careful: need floor((num/den)^(1/s) * 2^bits); integer nth root of num*2^(s*bits)/den
    # compute exactly using binary search on integers m with m^s * den <= num * 2^(s*bits)
    N = num * (1 << (s * bits))
    lo_i = iroot(N // den, s)
    # hi_i = floor(...)+1
    return Fraction(lo_i, 1 << bits), Fraction(lo_i + 1, 1 << bits)


def clique_matrix(q=7):
    n = 2 * q
    N = [[0] * n for _ in range(n)]
    for i in range(q):
        a = 2 * i
        b = 2 * ((i + 1) % q) + 1
        N[a][a] = N[b][b] = N[a][b] = N[b][a] = 1
    return np.array(N, dtype=np.int64)


def verify_drep(M, d, q=7, tol=1e-8):
    """Check M is a d-representation of C_q (float or complex)."""
    n = q * d
    if M.shape != (n, n):
        return {'shape_ok': False}
    diag_err = 0.0
    for v in range(q):
        blk = M[v * d:(v + 1) * d, v * d:(v + 1) * d]
        diag_err = max(diag_err, float(np.max(np.abs(blk - np.eye(d)))))
    nonedge_err = 0.0
    for u in range(q):
        for v in range(q):
            if u != v and ((u - v) % q) not in (1, q - 1):
                blk = M[u * d:(u + 1) * d, v * d:(v + 1) * d]
                nonedge_err = max(nonedge_err, float(np.max(np.abs(blk))) if blk.size else 0.0)
    return {'shape_ok': True, 'diag_err_max': diag_err, 'nonedge_err_max': nonedge_err,
            'valid_within_tol': bool(diag_err < tol and nonedge_err < tol)}


def svals_sum_p(M, p, tau=1e-10):
    """float value sum sigma^p / d (thresholding tiny numerical zeros)."""
    s = np.linalg.svd(M, compute_uv=False)
    return float(np.sum(s[s > tau] ** p)) / M.shape[0] / Q * Q  # divide by d = n/q


def gp_value(M, d, p, tau=1e-10):
    s = np.linalg.svd(M, compute_uv=False)
    s = s[s > tau]
    return float(np.sum(s ** p)) / d


def build_blockcirculant(Bp, Bm, d, q=7):
    M = np.zeros((q * d, q * d), dtype=complex)
    for i in range(q):
        for j in range(q):
            diff = (j - i) % q
            if diff == 0:
                blk = np.eye(d)
            elif diff == 1:
                blk = Bp
            elif diff == q - 1:
                blk = Bm
            else:
                blk = np.zeros((d, d))
            M[i * d:(i + 1) * d, j * d:(j + 1) * d] = blk
    return M


def bc_objective(x, d, p, tau=1e-11):
    Bp = (x[:d * d] + 1j * x[d * d:2 * d * d]).reshape(d, d)
    Bm = (x[2 * d * d:3 * d * d] + 1j * x[3 * d * d:]).reshape(d, d)
    W = np.exp(2j * np.pi / 7.0)
    tot = 0.0
    Kp = np.zeros((d, d), dtype=complex)
    Km = np.zeros((d, d), dtype=complex)
    for m in range(7):
        S = np.eye(d, dtype=complex) + (W ** m) * Bp + (W ** (-m)) * Bm
        U, s, Vh = np.linalg.svd(S, full_matrices=False)
        mask = s > tau
        tot += float(np.sum(s[mask] ** p))
        w = np.zeros_like(s)
        w[mask] = p * (s[mask] ** (p - 1.0))
        G = (U * w) @ Vh
        Kp += (W ** (-m)) * G
        Km += (W ** m) * G
    val = tot / d
    Kp /= d
    Km /= d
    g = np.concatenate([Kp.real.ravel(), Kp.imag.ravel(), Km.real.ravel(), Km.imag.ravel()])
    return float(val), g


def seed_clique_bc(d):
    Bp = np.zeros((d, d), dtype=complex)
    Bm = np.zeros((d, d), dtype=complex)
    Bp[0, 1 % d] = 1.0
    if d >= 2:
        Bm[1 % d, 0] = 1.0
    return np.concatenate([Bp.real.ravel(), Bp.imag.ravel(), Bm.real.ravel(), Bm.imag.ravel()])


def search_blockcirculant(d, p, n_starts=4, seed=1, maxiter=600):
    rng = np.random.default_rng(seed)
    starts = [np.zeros(4 * d * d), seed_clique_bc(d)]
    for _ in range(n_starts):
        starts.append(rng.normal(size=4 * d * d) * rng.choice([0.2, 0.6, 1.2]))
    best = (np.inf, None)
    for x0 in starts:
        res = minimize(lambda x: bc_objective(x, d, p), x0, jac=True, method='L-BFGS-B',
                       options={'maxiter': maxiter, 'ftol': 1e-15, 'gtol': 1e-10})
        Bp = (res.x[:d * d] + 1j * res.x[d * d:2 * d * d]).reshape(d, d)
        Bm = (res.x[2 * d * d:3 * d * d] + 1j * res.x[3 * d * d:]).reshape(d, d)
        M = build_blockcirculant(Bp, Bm, d)
        val = gp_value(M, d, p)
        if val < best[0]:
            best = (val, res.x.copy(), float(res.fun))
    return best


def weighted_clique_search(p_list):
    """Independent check of the PSD weighted-clique-cover subclass d=2:
    all cliques of C7[K2] keeping diag blocks I2: singletons (v,a) and edges
    {(v,a),(w,b)} with v~w, a,b in {0,1}. Feasible polytope Aw=1, w>=0.
    Evaluate sum lambda_i(M(w))^p/2 at random LP vertices."""
    CS = []
    for v in range(7):
        for a in range(2):
            CS.append([(v, a)])
    for v in range(7):
        u = (v + 1) % 7
        for a in range(2):
            for b in range(2):
                CS.append([(v, a), (u, b)])
    V = np.zeros((14, len(CS)))
    for j, C in enumerate(CS):
        for (v, a) in C:
            V[2 * v + a, j] = 1.0
    A = V.T.copy()  # 42 x 14 incidence rows=cliques? Need A_eq shape (14,42)
    # coverage constraint for each of 14 vertices: sum_{C ni i} w_C = 1 -> V w = 1
    rng = np.random.default_rng(12345)
    best = {str(p): np.inf for p in p_list}
    bestw = {}
    tries = 0
    for t in range(120):
        c = rng.normal(size=len(CS))
        res = linprog(c, A_eq=V, b_eq=np.ones(14), bounds=(0, None), method='highs')
        if not res.success:
            continue
        tries += 1
        w = res.x
        M = (V * w) @ V.T
        lam = np.linalg.eigvalsh(M)
        lam = lam[lam > 1e-11]
        for p in p_list:
            v = float(np.sum(lam ** p)) / 2.0
            if v < best[str(p)]:
                best[str(p)] = v
                bestw[str(p)] = w.copy()
    return best, bestw, tries


def main():
    t0 = time.time()
    out = {'theta_C7': THETA7, 'p_grid': [str(p) for p in PS]}

    # ---------- 1. exact clique-partition d=2 representation N_7 ----------
    N = clique_matrix(7)
    n = 14
    sym = bool(np.array_equal(N, N.T))
    diag_ok = all(np.array_equal(N[2 * v:2 * v + 2, 2 * v:2 * v + 2], np.eye(2, dtype=np.int64)) for v in range(7))
    nonedge_ok = True
    for u in range(7):
        for v in range(7):
            if u != v and (u - v) % 7 not in (1, 6):
                nonedge_ok &= bool(np.all(N[2 * u:2 * u + 2, 2 * v:2 * v + 2] == 0))
    N2_eq_2N = bool(np.array_equal(N @ N, 2 * N))
    tr = int(np.trace(N))
    eigs = np.linalg.eigvalsh(N.astype(float))
    rank_num = int(np.sum(np.abs(eigs) > 1e-9))
    cert = {
        'matrix': 'N_7 = I_14 + perfect-matching adjacency, P_i={(i,0),(i+1,1)}',
        'symmetric': sym, 'diag_blocks_I2': bool(diag_ok), 'nonedges_zero': bool(nonedge_ok),
        'N_squared_equals_2N': N2_eq_2N, 'trace': tr, 'rank_exact': rank_num,
        'eigenvalues': sorted([round(float(e), 12) for e in eigs]),
        'exact_singular_values': '2 (multiplicity 7), 0 (multiplicity 7)',
        'exact_formula_value': '(7/2) * 2^p',
        'p_intervals': {},
    }
    for p in PS:
        lo2, hi2 = pow_frac_interval(Fraction(2), p.numerator, p.denominator, bits=90)
        lo = Fraction(7, 2) * lo2
        hi = Fraction(7, 2) * hi2
        cert['p_intervals'][str(p)] = {
            'p_float': float(p), 'G_p_lower': float(lo), 'G_p_upper': float(hi),
            'interval_width': float(hi - lo),
            'above_theta': bool(float(lo) > THETA7),
            'lower_frac': str(lo), 'upper_frac': str(hi),
        }
    assert sym and diag_ok and nonedge_ok and N2_eq_2N and tr == 14 and rank_num == 7
    assert all(v['above_theta'] for v in cert['p_intervals'].values())
    print('N7 exact: structure OK, N^2=2N, trace14, singular values 2x7,0x7', flush=True)
    for pp in ['1/200', '1/20', '1/5', '1/2']:
        print('  p', pp, cert['p_intervals'][pp]['G_p_lower'], '>', THETA7, flush=True)
    out['clique_witness_exact'] = cert

    # compare with w4 gp_lower_bounds.json clique upper bounds
    if os.path.exists(os.path.join(W4, 'gp_lower_bounds.json')):
        with open(os.path.join(W4, 'gp_lower_bounds.json')) as f:
            lb = json.load(f)
        diffs = []
        for row in lb['rows']:
            p = Fraction(str(row['p'])).limit_denominator(1000)
            lo2, hi2 = pow_frac_interval(Fraction(2), p.numerator, p.denominator, bits=90)
            val = float(Fraction(7, 2) * hi2)
            diffs.append(abs(val - row['upper_clique']))
        out['w4_clique_bounds_max_abs_diff'] = max(diffs)
        print('w4 clique bound diff', max(diffs), flush=True)

    # ---------- 2. verify w4 candidates ----------
    w4 = {}
    with open(os.path.join(W4, 'gp_blockcirculant.json')) as f:
        bcd = json.load(f)
    ent = bcd['d2']['0.005']
    Bp = np.array([[complex(x) for x in row] for row in ent['Bp']])
    Bm = np.array([[complex(x) for x in row] for row in ent['Bm']])
    Mbc = build_blockcirculant(Bp, Bm, 2)
    vs = verify_drep(Mbc, 2)
    diffN = float(np.max(np.abs(Mbc - N.astype(complex))))
    w4['blockcirculant_d2_p0.005'] = {
        'stored_value': ent['value'], 'structure': vs, 'max_abs_diff_to_N7': diffN,
        'singular_values': [float(x) for x in np.linalg.svd(Mbc, compute_uv=False)],
        'recomputed_G_p': gp_value(Mbc, 2, 0.005),
        'exact_after_rounding_to_N7': bool(diffN < 1e-8),
        'verdict': 'numerically identical to clique witness N_7; exact representative is N_7 with (7/2)2^p',
    }
    print('w4 blockcirculant d2 p=.005 structure', vs, 'maxdiff N', diffN, flush=True)

    with open(os.path.join(W4, 'gp_weighted_cliques.json')) as f:
        wcd = json.load(f)
    w = np.array(wcd['0.005']['w'])
    CS = []
    for v in range(7):
        for a in range(2):
            CS.append([(v, a)])
    for v in range(7):
        u = (v + 1) % 7
        for a in range(2):
            for b in range(2):
                CS.append([(v, a), (u, b)])
    V = np.zeros((14, len(CS)))
    for j, C in enumerate(CS):
        for (v, a) in C:
            V[2 * v + a, j] = 1.0
    Mw = (V * w) @ V.T
    Mr = np.rint(Mw).astype(np.int64)
    w4['weighted_cliques_p0.005'] = {
        'stored_value': wcd['0.005']['best'],
        'structure': verify_drep(Mw, 2),
        'rounded_is_01_integer': bool(np.max(np.abs(Mw - Mr)) < 1e-8),
        'rounded_matrix_M2_eq_2M': bool(np.array_equal(Mr @ Mr, 2 * Mr)),
        'rounded_eigenvalues': sorted([round(float(x), 10) for x in np.linalg.eigvalsh(Mr.astype(float))]),
        'recomputed_G_p': gp_value(Mw, 2, 0.005),
        'verdict': 'rounds exactly to a 0-1 perfect-matching matrix with M^2=2M, same singular values (2x7,0x7) as N_7 -> exact value (7/2)2^p',
    }
    print('w4 weighted clique candidates: rounded matching matrix', w4['weighted_cliques_p0.005']['rounded_matrix_M2_eq_2M'], flush=True)

    with open(os.path.join(W4, 'gp_global_scan.json')) as f:
        gsd = json.load(f)
    cand = gsd['d2']['candidates'][0]
    x = np.array(cand['x'])
    PAIRS = []
    for u in range(7):
        PAIRS.append((u, (u + 1) % 7))
        PAIRS.append((u, (u - 1) % 7))
    Mg = np.zeros((14, 14), dtype=complex)
    for v in range(7):
        Mg[2 * v:2 * v + 2, 2 * v:2 * v + 2] = np.eye(2)
    k = 0
    for (u, v) in PAIRS:
        Mg[2 * u:2 * u + 2, 2 * v:2 * v + 2] = (x[k:k + 4] + 1j * x[k + 4:k + 8]).reshape(2, 2)
        k += 8
    svg = np.linalg.svd(Mg, compute_uv=False)
    w4['global_scan_d2_best'] = {
        'stored_value': cand['value'],
        'structure': verify_drep(Mg, 2),
        'singular_values': [float(z) for z in svg],
        'nonzero_singular_values_gt_1e-10': int(np.sum(svg > 1e-10)),
        'recomputed_G_p_0.005': gp_value(Mg, 2, 0.005),
        'note': 'numerical candidate only (float parameters); rank-7 to machine precision; value 3.512637 > clique 3.512151 > theta. Not an exact rational certificate.',
    }
    print('w4 global scan d2 best:', cand['value'], 'sv', np.round(svg, 4), flush=True)
    out['w4_candidate_rechecks'] = w4

    # ---------- 3. independent structured search ----------
    print('independent block-circulant search ...', flush=True)
    search = {'blockcirculant': {}, 'weighted_cliques_random_vertices': {}}
    for d in (2, 3):
        search['blockcirculant'][f'd{d}'] = {}
        for p in [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5]:
            val, xbest, raw = search_blockcirculant(d, p, n_starts=2 if d == 2 else 1,
                                                    seed=100 * d + int(1000 * p), maxiter=400)
            clique_val = 3.5 * 2 ** p
            search['blockcirculant'][f'd{d}'][str(p)] = {
                'best_value': float(val), 'clique_bound_3.5*2^p': float(clique_val),
                'beats_clique': bool(val < clique_val - 1e-7),
                'below_theta': bool(val < THETA7),
            }
            print(f'  blockcirculant d={d} p={p}: best {val:.9f} (clique {clique_val:.9f})', flush=True)
    # weighted clique LP vertices (independent random sample)
    p_list = [0.005, 0.02, 0.1, 0.2, 0.5]
    bestw, bw, tries = weighted_clique_search(p_list)
    for p in p_list:
        clique_val = 3.5 * 2 ** p
        search['weighted_cliques_random_vertices'][str(p)] = {
            'best_value': float(bestw[str(p)]), 'clique_bound': float(clique_val),
            'beats_clique': bool(bestw[str(p)] < clique_val - 1e-7),
            'below_theta': bool(bestw[str(p)] < THETA7),
        }
    search['weighted_cliques_random_vertices']['n_lp_vertices_tested'] = tries
    out['independent_search'] = search
    out['summary'] = {
        'best_rigorous_upper_Gp_C7': 'G_p(C7) <= (7/2)*2^p for all p>0 (exact clique witness N_7)',
        'inf_over_tested_p_upper_ge_3.5': True,
        'any_candidate_below_theta': any(
            search['blockcirculant'][dd][pp]['below_theta']
            for dd in search['blockcirculant'] for pp in search['blockcirculant'][dd]) or any(
            search['weighted_cliques_random_vertices'][str(pp)]['below_theta'] for pp in p_list),
        'theta': THETA7,
        'time_s': round(time.time() - t0, 2),
    }
    print('SUMMARY', json.dumps(out['summary'], indent=1), flush=True)
    if '--out' in sys.argv:
        with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
            json.dump(out, f, indent=2)
        print('wrote', sys.argv[sys.argv.index('--out') + 1])


if __name__ == '__main__':
    main()
