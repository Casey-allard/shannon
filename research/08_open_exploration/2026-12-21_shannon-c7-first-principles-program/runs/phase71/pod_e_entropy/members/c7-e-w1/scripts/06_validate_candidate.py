#!/usr/bin/env python3
"""06_validate_candidate.py -- exact independent validation of outputs/best_known.json.

Checks:
  * canonical RREF, rank 6, pivots;
  * brute hitting 0 / 117648 in independent lib66 (vectorized base-7 enumeration)
    and a third scalar pure-Python enumeration (no shared code with n18_lib);
  * independent signed MITM D (lib66) vs fast D: exact set/weight equality;
  * fast vs independent scalar sequential trie for R_phi, R2, R_J, R_full;
  * 70-digit Decimal sequential trie for the final R_phi (and other metrics).
"""
import decimal
import importlib.util
import json
import math
import os
import time
from decimal import Decimal

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


lib = load('n18_lib', os.path.join(HERE, 'n18_lib.py'))
P66 = os.path.normpath(os.path.join(ROOT, '..', '..', '..', '..', 'phase66', 'pod_e_entropy',
                                     'members', 'c7-e-w2', 'scripts', 'lib_eval.py'))
lib66 = load('lib_eval66', P66)


def hitting_bad_scalar_python(K):
    """Third implementation: pure Python enumeration of all 7^6-1 nonzero rows."""
    K = [[int(x) % 7 for x in row] for row in K]
    d, n = len(K), len(K[0])
    bad = 0
    total = 7 ** d
    for idx in range(1, total):
        tmp = idx
        coeff = []
        for _ in range(d):
            coeff.append(tmp % 7)
            tmp //= 7
        hit = False
        for j in range(n):
            v = 0
            for i in range(d):
                v += coeff[i] * K[i][j]
            v %= 7
            if v == 3 or v == 4:
                hit = True
                break
        if not hit:
            bad += 1
    return bad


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
    """High-precision sequential prefix trie from an independent signed D list."""
    decimal.getcontext().prec = prec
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
        'prec': prec, 'u': str(u)[:80], 'Z': str(Z)[:80],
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
    with open(os.path.join(OUT, 'best_known.json')) as f:
        bk = json.load(f)
    K = [[int(x) % 7 for x in row] for row in bk['K']]
    res = {'input_best_known': bk.get('R_phi'), 'input_D': bk.get('D'), 'K': K}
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

    # Independent brute hitting in two separate implementations.
    bad66 = int(lib66.hitting_bad_brute(K))
    res['hitting_bad_lib66_vectorized'] = bad66
    badpy = int(hitting_bad_scalar_python(K))
    res['hitting_bad_python_scalar'] = badpy
    res['hitting_total_nonzero'] = 7 ** 6 - 1

    # Fast exact evaluator.
    fast = lib.evaluate(K, use_cache=False)
    assert fast is not None
    res['fast'] = {k: float(fast[k]) if isinstance(fast[k], (float, np.floating)) else fast[k]
                   for k in ('D', 'Z', 'E_a', 'target', 'C_full', 'R_phi', 'R2', 'R_J', 'R_full')}
    res['fast']['rank'] = int(fast['rank'])
    res['fast']['hit_bad'] = int(fast['hit_bad'])
    res['fast']['pivots'] = [int(x) for x in fast['pivots']]

    # Independent lib66 signed MITM D + scalar trie.
    D66 = lib66.signed_kernel_mitm(K, split=9, return_weights=True)
    st66 = lib66.sequential_stats(D66, n=18)
    res['lib66'] = {k: float(st66[k]) for k in ('Z', 'E_a', 'target', 'C_full',
                                                'R_phi', 'R2', 'R_J', 'R_full')}
    res['lib66']['D'] = len(D66)
    res['fast_minus_lib66'] = {
        k: float(res['fast'][k] - res['lib66'][k])
        for k in ('Z', 'E_a', 'target', 'C_full', 'R_phi', 'R2', 'R_J', 'R_full')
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

    # 70-digit Decimal independent trie.
    t0 = time.perf_counter()
    dres = decimal_stats(D66, n=18, prec=70)
    res['decimal70'] = {k: dres[k] for k in ('prec', 'R_phi', 'R_phi_float45', 'R2',
                                             'R_J', 'R_full', 'E_a', 'target', 'Z', 'C_full')}
    res['decimal_minus_fast_R_phi'] = float(dres['R_phi_float45'] - res['fast']['R_phi'])
    t_dec = time.perf_counter() - t0

    res['checks'] = {
        'rank6': res['rank_fast'] == 6 and res['rank_lib66'] == 6,
        'rref_canonical': res['rref_canonical'],
        'rref_equal_lib66': res['rref_equal_lib66'],
        'hitting_bad0_lib66': bad66 == 0,
        'hitting_bad0_python_scalar': badpy == 0,
        'D_set_equal': res['D_set_equal'],
        'weights_equal': res['weights_equal'],
        'fast_matches_lib66_Rphi_1e-11': abs(res['fast_minus_lib66']['R_phi']) < 1e-11,
        'fast_matches_lib66_R2_1e-11': abs(res['fast_minus_lib66']['R2']) < 1e-11,
        'decimal_matches_fast_Rphi_1e-12': abs(res['decimal_minus_fast_R_phi']) < 1e-12,
    }
    res['timings_sec'] = {'independent': round(t_ind, 3), 'decimal70': round(t_dec, 3)}
    with open(os.path.join(OUT, '06_validation.json'), 'w') as f:
        json.dump(res, f, indent=1)
    print('rank', res['rank_fast'], 'bad lib66', bad66, 'bad scalar', badpy,
          'D', res['fast']['D'], 'D_equal', res['D_set_equal'], flush=True)
    print('Rphi fast', repr(res['fast']['R_phi']), 'lib66', repr(res['lib66']['R_phi']),
          'decimal70', res['decimal70']['R_phi'], flush=True)
    print('R2 fast', repr(res['fast']['R2']), 'lib66', repr(res['lib66']['R2']), flush=True)
    print('checks', res['checks'], 'timings', res['timings_sec'], flush=True)
    assert all(res['checks'].values()), res['checks']
    print('VALIDATION OK', flush=True)


if __name__ == '__main__':
    main()
