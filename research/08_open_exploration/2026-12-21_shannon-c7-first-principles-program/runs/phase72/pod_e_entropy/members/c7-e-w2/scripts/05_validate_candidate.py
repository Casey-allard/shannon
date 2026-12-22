#!/usr/bin/env python3
"""05_validate_candidate.py -- exact independent validation of outputs/best_known.json.

Checks:
  * canonical RREF, rank 8, pivots;
  * brute hitting 0 / 5764800 via independent lib66 full enumeration (7^8-1),
    a second full vectorized enumeration in n24_lib, and a third pure-Python
    scalar enumeration over pivot-reduced candidates (no shared vectorized code);
  * independent signed MITM D (lib66, split 12) vs fast D: exact set/weight equality;
  * fast vs independent scalar sequential trie for R_phi, R2, R_J, R_full,
    E_a, target, Z, C_full;
  * 70-digit Decimal sequential trie over the 12 active coordinates (the other
    12 natural-order coordinates have conditional collision probability 1 and
    contribute exactly 0 to R_phi/R2/R_J/R_full) for the final R_phi/R2.
"""
import argparse
import decimal
import importlib.util
import json
import math
import os
import sys
import time
from decimal import Decimal

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')
if HERE not in sys.path:
    sys.path.insert(0, HERE)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


lib = load('n24_lib', os.path.join(HERE, 'n24_lib.py'))
P66 = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'phase66', 'pod_e_entropy',
                                     'members', 'c7-e-w2', 'scripts', 'lib_eval.py'))
lib66 = load('lib_eval66', P66)


def hitting_bad_scalar_python(K):
    """Third implementation (pure Python, no numpy): enumerate pivot-reduced
    candidate coefficient vectors in {0,1,2,5,6}^8 minus 0 and test the
    non-pivot columns.  Requires canonical RREF (checked by caller)."""
    K = [[int(x) % 7 for x in row] for row in K]
    d, n = len(K), len(K[0])
    piv = []
    r = 0
    for c in range(n):
        pr = None
        for i in range(r, d):
            if K[i][c] != 0:
                pr = i
                break
        if pr is None:
            continue
        K[r], K[pr] = K[pr], K[r]
        inv = pow(K[r][c], 5, 7)
        K[r] = [(v * inv) % 7 for v in K[r]]
        for i in range(d):
            if i != r and K[i][c] != 0:
                f = K[i][c]
                K[i] = [(K[i][j] - f * K[r][j]) % 7 for j in range(n)]
        piv.append(c)
        r += 1
    assert r == d
    npr = [c for c in range(n) if c not in piv]
    cols = [[K[i][c] for i in range(d)] for c in npr]
    # per-position contribution tables for values in S
    S = (0, 1, 2, 5, 6)
    bad = 0
    counts_hit = 0
    # enumerate all S^8 via itertools
    import itertools
    for a in itertools.product(S, repeat=d):
        if not any(a):
            continue
        hit = False
        for col in cols:
            v = 0
            for i in range(d):
                v += a[i] * col[i]
            v %= 7
            if v == 3 or v == 4:
                hit = True
                break
        if hit:
            counts_hit += 1
        else:
            bad += 1
    return bad


def decimal_phi(C):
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


def decimal_stats(D66, n=24, prec=70, active_cols=None):
    """Exact high-precision sequential prefix trie from independent signed D list.
    If active_cols is given, restrict the trie order to those coordinates (the
    omitted ones have C=1 exactly in the natural order and contribute 0)."""
    decimal.getcontext().prec = prec
    x = Decimal(str(math.cos(math.pi / 7.0)))
    for _ in range(20):
        f = 8 * x ** 3 - 4 * x ** 2 - 4 * x + 1
        fp = 24 * x ** 2 - 8 * x - 4
        x = x - f / fp
    u = Decimal(1) / (2 * x)
    ln1u = (-u.ln())
    cols = list(range(n)) if active_cols is None else active_cols
    nn = len(cols)
    leaves = []
    for d, w in D66:
        dd = tuple(int(d[c]) for c in cols)
        wt = sum(1 for v in d if v != 0)
        leaves.append((dd, wt))
    upows = [Decimal(1)]
    for _ in range(n):
        upows.append(upows[-1] * u)
    ws = [upows[wt] for _, wt in leaves]
    Z = sum(ws)
    Ea = sum(ws[j] * Decimal(leaves[j][1]) for j in range(len(leaves))) / Z
    target = Ea * ln1u
    Cfull = sum((ws[j] / Z) ** 2 for j in range(len(leaves)))
    Ephi = [Decimal(0)] * nn
    Eneg = [Decimal(0)] * nn
    EC = [Decimal(0)] * nn

    def rec(idxs, depth, den, prob):
        if depth >= nn:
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
        if depth < nn - 1:
            for key, ids in groups.items():
                w = gweights[key]
                rec(ids, depth + 1, w, prob * (w / den))

    rec(list(range(len(leaves))), 0, Z, Decimal(1))
    return {
        'prec': prec, 'n_used': nn, 'u': str(u)[:80], 'Z': str(Z)[:80],
        'E_a': str(Ea)[:80], 'target': str(target)[:80],
        'C_full': str(Cfull)[:80],
        'R_phi': str(sum(Ephi) - target)[:85],
        'R_phi_float45': float(sum(Ephi) - target),
        'R2': str(sum(Eneg) - target)[:85],
        'R_J': str(-sum(c.ln() for c in EC) - target)[:85],
        'R_full': str(-Cfull.ln() - target)[:85],
        'EC': [str(c)[:45] for c in EC],
        'Ephi': [str(e)[:45] for e in Ephi],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', type=str, default=os.path.join(OUT, 'best_known.json'))
    ap.add_argument('--output', type=str, default=os.path.join(OUT, '05_validation.json'))
    ap.add_argument('--skip-scalar', action='store_true')
    ap.add_argument('--skip-decimal', action='store_true')
    args = ap.parse_args()
    with open(args.input) as f:
        bk = json.load(f)
    K = [[int(x) % 7 for x in row] for row in bk['K']]
    res = {'input': args.input, 'input_best_known_R_phi': bk.get('R_phi'),
           'input_D': bk.get('D'), 'K': K}
    print('Validating candidate rows:', K, flush=True)
    t0 = time.perf_counter()
    rr = lib.rref_mod7(K)
    res['rank_fast'] = None if rr is None else int(len(rr[0]))
    res['rref_canonical'] = bool(rr is not None and [list(map(int, r)) for r in rr[0]] == K)
    res['pivots'] = None if rr is None else [int(x) for x in rr[1]]
    res['rank_lib66'] = int(lib66.rank_mod7(K))
    rr66 = lib66.rref_mod7(K)
    res['rref_equal_lib66'] = bool(rr66 is not None and
                                   [list(map(int, r)) for r in rr66[0]] == K)

    # Independent brute hitting: lib66 full 7^8-1 enumeration.
    bad66 = int(lib66.hitting_bad_brute(K))
    res['hitting_bad_lib66_vectorized'] = bad66
    res['hitting_total_nonzero'] = 7 ** 8 - 1
    # Second full vectorized enumeration in n24_lib.
    bad_full = int(lib.hitting_bad_full(K))
    res['hitting_bad_full_enum_fast'] = bad_full
    # Third pure-Python scalar enumeration over pivot-reduced candidates.
    if not args.skip_scalar:
        t1 = time.perf_counter()
        badpy = int(hitting_bad_scalar_python(K))
        res['hitting_bad_python_scalar_pivot'] = badpy
        res['seconds_scalar_hitting'] = time.perf_counter() - t1
        print('scalar hitting done %.2fs bad=%d' % (res['seconds_scalar_hitting'], badpy),
              flush=True)
    else:
        badpy = None

    # Fast exact evaluator.
    fast = lib.evaluate(K, use_cache=False)
    assert fast is not None
    res['fast'] = {k: float(fast[k]) if isinstance(fast[k], (float, np.floating)) else fast[k]
                   for k in ('D', 'Z', 'E_a', 'target', 'C_full', 'R_phi', 'R2', 'R_J',
                             'R_full', 'HminusL')}
    res['fast']['rank'] = int(fast['rank'])
    res['fast']['hit_bad'] = int(fast['hit_bad'])
    res['fast']['pivots'] = [int(x) for x in fast['pivots']]
    res['fast']['EC'] = [float(x) for x in fast['EC']]

    # Independent lib66 signed MITM D + scalar trie.
    t1 = time.perf_counter()
    D66 = lib66.signed_kernel_mitm(K, split=12, return_weights=True)
    tD = time.perf_counter() - t1
    t1 = time.perf_counter()
    st66 = lib66.sequential_stats(D66, n=24)
    tS = time.perf_counter() - t1
    res['lib66'] = {k: float(st66[k]) for k in ('Z', 'E_a', 'target', 'C_full',
                                                'R_phi', 'R2', 'R_J', 'R_full', 'HminusL')}
    res['lib66']['D'] = len(D66)
    res['fast_minus_lib66'] = {
        k: float(res['fast'][k] - res['lib66'][k])
        for k in ('Z', 'E_a', 'target', 'C_full', 'R_phi', 'R2', 'R_J', 'R_full', 'HminusL')
    }

    # D set and weight equality.
    Df, wtf = lib.buildD(np.array(K, dtype=np.int64))
    setf = set(tuple(-1 if x == 6 else int(x) for x in row) for row in Df.tolist())
    set66 = set(tuple(int(x) for x in d) for d, w in D66)
    res['D_set_equal'] = bool(setf == set66)
    res['D_sizes'] = [len(setf), len(set66)]
    wt66 = {tuple(int(x) for x in d): int(sum(1 for x in d if x != 0)) for d, w in D66}
    res['weights_equal'] = bool(all(wt66[tuple(-1 if x == 6 else int(x) for x in row)] == int(w)
                                   for row, w in zip(Df.tolist(), wtf.tolist())))
    t_ind = time.perf_counter() - t0
    print('independent pass done %.2fs D=%d' % (t_ind, len(D66)), flush=True)

    # 70-digit Decimal independent trie.
    if not args.skip_decimal:
        active = [i for i, c in enumerate(fast['EC']) if c < 1.0 - 1e-15]
        res['decimal_active_cols'] = [int(x) for x in active]
        t1 = time.perf_counter()
        dres = decimal_stats(D66, n=24, prec=70, active_cols=active)
        res['decimal70'] = {k: dres[k] for k in ('prec', 'n_used', 'R_phi', 'R_phi_float45',
                                                 'R2', 'R_J', 'R_full', 'E_a', 'target',
                                                 'Z', 'C_full')}
        res['decimal_minus_fast_R_phi'] = float(dres['R_phi_float45'] - res['fast']['R_phi'])
        res['seconds_decimal70'] = time.perf_counter() - t1
        print('decimal70 done %.2fs Rphi=%s' % (res['seconds_decimal70'],
                                                str(dres['R_phi'])[:40]), flush=True)

    checks = {
        'rank8': res['rank_fast'] == 8 and res['rank_lib66'] == 8,
        'rref_canonical': res['rref_canonical'],
        'rref_equal_lib66': res['rref_equal_lib66'],
        'hitting_bad0_lib66': bad66 == 0,
        'hitting_bad0_full_enum_fast': bad_full == 0,
        'D_set_equal': res['D_set_equal'],
        'weights_equal': res['weights_equal'],
        'fast_matches_lib66_Rphi_1e-11': abs(res['fast_minus_lib66']['R_phi']) < 1e-11,
        'fast_matches_lib66_R2_1e-11': abs(res['fast_minus_lib66']['R2']) < 1e-11,
        'fast_matches_lib66_RJ_1e-11': abs(res['fast_minus_lib66']['R_J']) < 1e-11,
        'fast_matches_lib66_Rfull_1e-11': abs(res['fast_minus_lib66']['R_full']) < 1e-11,
    }
    if badpy is not None:
        checks['hitting_bad0_python_scalar_pivot'] = badpy == 0
    if not args.skip_decimal:
        checks['decimal_matches_fast_Rphi_1e-12'] = abs(res['decimal_minus_fast_R_phi']) < 1e-12
    res['checks'] = checks
    res['timings_sec'] = {'independent': round(t_ind, 3), 'lib66_D': round(tD, 3),
                          'lib66_stats': round(tS, 3)}
    if not args.skip_decimal:
        res['timings_sec']['decimal70'] = round(res['seconds_decimal70'], 3)
    with open(args.output, 'w') as f:
        json.dump(res, f, indent=1)
    print('rank', res['rank_fast'], 'bad lib66', bad66, 'bad full', bad_full,
          'bad scalar', badpy, 'D', res['fast']['D'],
          'D_equal', res['D_set_equal'], flush=True)
    print('Rphi fast', repr(res['fast']['R_phi']), 'lib66', repr(res['lib66']['R_phi']),
          'diff', res['fast_minus_lib66']['R_phi'], flush=True)
    print('R2 fast', repr(res['fast']['R2']), 'lib66', repr(res['lib66']['R2']), flush=True)
    print('checks', res['checks'], 'timings', res['timings_sec'], flush=True)
    assert all(res['checks'].values()), res['checks']
    print('VALIDATION OK', flush=True)


if __name__ == '__main__':
    main()
