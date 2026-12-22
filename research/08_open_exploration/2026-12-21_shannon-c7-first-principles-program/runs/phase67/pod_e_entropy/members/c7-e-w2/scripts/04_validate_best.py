"""04_validate_best.py -- independent exact validation of the best n18 record
(fast n18_lib vs Phase66 independent lib_eval MITM+scalar trie vs 70-digit
Decimal sequential trie).  Also audits the lifted w1 n15 factor rows."""
import decimal
import importlib.util
import json
import math
import os
import sys
from decimal import Decimal
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')
MEMBERS = os.path.normpath(os.path.join(ROOT, '..'))
sys.path.insert(0, HERE)
spec = importlib.util.spec_from_file_location('n18lib', os.path.join(HERE, 'n18_lib.py'))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
spec15 = importlib.util.spec_from_file_location('n15fast', os.path.join(HERE, 'n15_fast.py'))
f15 = importlib.util.module_from_spec(spec15)
spec15.loader.exec_module(f15)
P66 = os.path.normpath(os.path.join(ROOT, '..', '..', '..', '..', 'phase66', 'pod_e_entropy',
                                     'members', 'c7-e-w2', 'scripts', 'lib_eval.py'))
spec2 = importlib.util.spec_from_file_location('lib_eval66', P66)
lib66 = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(lib66)


def decimal_phi(C):
    """Two-valued extremizer in Decimal (same candidate set as lib_eval.phi_exact)."""
    LN7 = Decimal(7).ln()
    if C <= Decimal(1) / Decimal(7) + Decimal('1e-60'):
        return LN7
    if C >= Decimal(1) - Decimal('1e-60'):
        return Decimal(0)
    best = None
    for m in range(1, 8):
        dm = Decimal(m)
        for k in range(1, m):
            l = m - k
            v = dm * C - 1
            if v < Decimal('-1e-55'):
                continue
            if v < 0:
                v = Decimal(0)
            d = (v / Decimal(k * l)).sqrt()
            a = (Decimal(1) - Decimal(k) * d) / dm
            b = a + d
            if a < Decimal('-1e-55') or b > Decimal(1) + Decimal('1e-55'):
                continue
            if a < 0:
                a = Decimal(0)
            if b > 1:
                b = Decimal(1)
            h = Decimal(0)
            if b > 0:
                h -= Decimal(k) * b * b.ln()
            if a > 0:
                h -= Decimal(l) * a * a.ln()
            if best is None or h < best:
                best = h
    if best is None:
        best = -C.ln() if C > 0 else Decimal(0)
    return best


def decimal_stats(D66, n=18, prec=70):
    """High-precision exact sequential trie from independent signed D list."""
    decimal.getcontext().prec = prec
    # cos(pi/7): root of 8x^3 - 4x^2 - 4x + 1 = 0 near 0.9009688679024191
    x = Decimal(str(math.cos(math.pi / 7.0)))
    for _ in range(20):
        f = 8 * x ** 3 - 4 * x ** 2 - 4 * x + 1
        fp = 24 * x ** 2 - 8 * x - 4
        x = x - f / fp
    u = Decimal(1) / (2 * x)
    ln1u = (-u.ln())
    leaves = []
    for d, w in D66:
        leaves.append((tuple(int(v) for v in d), sum(1 for v in d if v != 0)))
    # weights u^wt
    upows = [Decimal(1)]
    for _ in range(n):
        upows.append(upows[-1] * u)
    ws = [upows[wt] for _, wt in leaves]
    Z = sum(ws)
    Ea = sum(ws[j] * Decimal(leaves[j][1]) for j in range(len(leaves))) / Z
    target = Ea * ln1u
    Cfull = sum((ws[j] / Z) ** 2 for j in range(len(leaves)))
    Ephi = [Decimal(0)] * n
    Eneg = [Decimal(0)] * n
    EC = [Decimal(0)] * n

    def rec(idxs, depth, den, prob):
        if depth >= n:
            return
        groups = {}
        gweights = {}
        for j in idxs:
            key = leaves[j][0][depth]
            groups.setdefault(key, []).append(j)
            gweights[key] = gweights.get(key, Decimal(0)) + ws[j]
        C = Decimal(0)
        for key, w in gweights.items():
            p = w / den
            C += p * p
        EC[depth] += prob * C
        Eneg[depth] += prob * (-C.ln())
        Ephi[depth] += prob * decimal_phi(C)
        if depth < n - 1:
            for key, ids in groups.items():
                w = gweights[key]
                rec(ids, depth + 1, w, prob * (w / den))

    rec(list(range(len(leaves))), 0, Z, Decimal(1))
    return {
        'prec': prec, 'u': str(u)[:75], 'Z': str(Z)[:75],
        'E_a': str(Ea)[:75], 'target': str(target)[:75],
        'C_full': str(Cfull)[:75],
        'R_phi': str(sum(Ephi) - target)[:75],
        'R_phi_float45': float(sum(Ephi) - target),
        'R2': str(sum(Eneg) - target)[:75],
        'R_J': str(-sum(c.ln() for c in EC) - target)[:75],
        'R_full': str(-Cfull.ln() - target)[:75],
        'EC': [str(c)[:40] for c in EC],
        'Ephi': [str(e)[:40] for e in Ephi],
    }


def main():
    with open(os.path.join(OUT, 'best_known.json')) as f:
        bk = json.load(f)
    K = [[int(x) % 7 for x in row] for row in bk['K']]
    res = {'best_known_R_phi': bk.get('R_phi'), 'best_known_D': bk.get('D'),
           'best_known_source': bk.get('source'), 'wall': None}
    print('Validating K rows:', K)
    # 1) rank / RREF
    rr = lib.rref_mod7(K)
    res['rank_rref'] = None if rr is None else len(rr[0])
    res['rref_is_canonical'] = bool(rr is not None and [list(map(int, r)) for r in rr[0]] == K)
    res['pivots'] = None if rr is None else list(rr[1])
    # 2) independent brute hitting (lib66, base-7 chunk enumeration)
    bad = lib66.hitting_bad_brute(K)
    res['hitting_bad_independent_lib66'] = int(bad)
    res['hitting_total_nonzero'] = 7 ** 6 - 1
    # 3) fast evaluator
    fast = lib.evaluate(K, use_cache=False)
    res['fast'] = {k: fast[k] for k in ('rank', 'pivots', 'hit_bad', 'D', 'Z', 'E_a',
                                        'target', 'C_full', 'R_phi', 'R2', 'R_J', 'R_full')}
    # 4) independent lib66 MITM D + scalar trie
    D66 = lib66.signed_kernel_mitm(K, split=9, return_weights=True)
    st66 = lib66.sequential_stats(D66, n=18)
    res['lib66'] = {k: st66[k] for k in ('D_size', 'Z', 'E_a', 'target', 'C_full',
                                        'R_phi', 'R2', 'R_J', 'R_full')}
    res['diffs_fast_minus_lib66'] = {k: fast[k] - st66[k] for k in
                                     ('Z', 'E_a', 'target', 'C_full', 'R_phi', 'R2', 'R_J', 'R_full')}
    # D set equality
    Df, wtf = lib.buildD(np.array(K))
    setf = set(tuple(-1 if x == 6 else int(x) for x in row) for row in Df.tolist())
    set66 = set(tuple(int(x) for x in d) for d, w in D66)
    res['D_set_equal'] = bool(setf == set66)
    res['D_sizes'] = [len(setf), len(set66)]
    # 5) 70-digit Decimal
    dres = decimal_stats(D66, n=18, prec=70)
    res['decimal70'] = {k: dres[k] for k in ('prec', 'R_phi', 'R_phi_float45', 'R2', 'R_J', 'R_full', 'E_a', 'target', 'Z', 'C_full')}
    res['decimal_minus_fast_R_phi'] = dres['R_phi_float45'] - fast['R_phi']
    # 6) audit lift from w1 n15 rows
    w1_dir = os.path.join(MEMBERS, 'c7-e-w1', 'outputs')
    lift_audit = None
    for fn in ('02_deep_search_results.json', '02_checkpoint.json'):
        p = os.path.join(w1_dir, fn)
        if not os.path.exists(p):
            continue
        try:
            with open(p) as f:
                d = json.load(f)
            b = d['best']
            key = b['key']
            if isinstance(key, str):
                key = json.loads(key)
            order = b.get('order') or list(range(15))
            K15 = np.array(key, dtype=np.int64) % 7
            K15o = K15[:, order] % 7
            K18 = np.zeros((6, 18), dtype=np.int64)
            K18[:5, :15] = K15o
            K18[5, 15:] = [1, 2, 3]
            rr18 = lib.rref_mod7(K18)
            lift_audit = {
                'w1_file': fn, 'w1_factor_R_phi': b.get('R_phi'), 'w1_factor_D': b.get('D'),
                'w1_K15_rows_RREF_key': [[int(x) for x in row] for row in key],
                'w1_order': [int(x) for x in order],
                'K15_ordered': [[int(x) for x in row] for row in K15o],
                'K18_block_diag_raw': [[int(x) for x in row] for row in K18],
                'K18_rref_equals_best_known': bool(rr18 is not None and
                                                   [list(map(int, r)) for r in rr18[0]] == K),
                'K18_rref': None if rr18 is None else [[int(x) for x in row] for row in rr18[0]],
            }
            break
        except Exception as e:
            lift_audit = {'error': repr(e), 'w1_file': fn}
    res['lift_audit'] = lift_audit
    # also verify factor n15 record rows with independent lib66? use n15_fast hitting + D via brute
    if lift_audit and 'K15_ordered' in lift_audit:
        K15o2 = np.array(lift_audit['K15_ordered'], dtype=np.int64) % 7
        bad15 = f15.hitting_bad15(K15o2)
        rec15 = f15.evaluate15(K15o2, use_cache=False)
        res['factor_audit'] = {
            'n15_rank': None if f15.rref15(K15o2) is None else len(f15.rref15(K15o2)[0]),
            'n15_hitting_bad': int(bad15), 'n15_hitting_total': 7 ** 5 - 1,
            'n15_D': int(rec15['D']), 'n15_R_phi_identity_order_of_ordered_rows': float(rec15['R_phi']),
            'w1_reported_factor_R_phi': lift_audit.get('w1_factor_R_phi'),
            'n15_factor_useful': bool(bad15 == 0 and rec15['D'] > 0 and
                                      rec15['R_phi'] < 0.70194617290369),
        }
    with open(os.path.join(OUT, '04_validation.json'), 'w') as f:
        json.dump(res, f, indent=1)
    print(json.dumps({k: res[k] for k in ('rank_rref', 'rref_is_canonical', 'pivots',
                                          'hitting_bad_independent_lib66', 'D_set_equal',
                                          'D_sizes', 'diffs_fast_minus_lib66')}, indent=1))
    print('fast R_phi', fast['R_phi'], 'lib66', st66['R_phi'], 'decimal70', res['decimal70']['R_phi'])
    print('WROTE', os.path.join(OUT, '04_validation.json'))


if __name__ == '__main__':
    main()
