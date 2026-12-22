#!/usr/bin/env python3
"""Verify pinned n18 D2069 baseline with fast n18_lib + independent lib66 + Decimal."""
import importlib.util, json, math, os, time
from decimal import Decimal
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs'); os.makedirs(OUT, exist_ok=True)
import sys; sys.path.insert(0, HERE)
import n18_lib as lib
from base_data import K18, EXACT_BASELINE_RPHI

def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod); return mod

P66 = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'phase66', 'pod_e_entropy', 'members', 'c7-e-w2', 'scripts', 'lib_eval.py'))
lib66 = load('lib_eval66', P66)

def hitting_bad_scalar_python(K):
    K = [[int(x) % 7 for x in row] for row in K]
    d, n = len(K), len(K[0]); bad = 0
    for idx in range(1, 7 ** d):
        tmp = idx; coeff = []
        for _ in range(d):
            coeff.append(tmp % 7); tmp //= 7
        hit = False
        for j in range(n):
            v = sum(coeff[i] * K[i][j] for i in range(d)) % 7
            if v == 3 or v == 4:
                hit = True; break
        if not hit: bad += 1
    return bad

def decimal_stats(D66, n=18, prec=70):
    from decimal import getcontext
    getcontext().prec = prec
    x = Decimal(str(math.cos(math.pi / 7.0)))
    for _ in range(30):
        f = 8 * x ** 3 - 4 * x ** 2 - 4 * x + 1
        fp = 24 * x ** 2 - 8 * x - 4
        x = x - f / fp
    u = Decimal(1) / (2 * x); ln1u = -u.ln()
    leaves = [(tuple(int(v) for v in d), sum(1 for v in d if v != 0)) for d, w in D66]
    upows = [Decimal(1)]
    for _ in range(n): upows.append(upows[-1] * u)
    ws = [upows[wt] for _, wt in leaves]
    Z = sum(ws); Ea = sum(ws[j] * Decimal(leaves[j][1]) for j in range(len(leaves))) / Z
    target = Ea * ln1u
    Cfull = sum((ws[j] / Z) ** 2 for j in range(len(leaves)))
    Ephi = [Decimal(0)] * n; Eneg = [Decimal(0)] * n; EC = [Decimal(0)] * n
    def phi(C):
        LN7 = Decimal(7).ln()
        if C <= Decimal(1) / Decimal(7) + Decimal('1e-60'): return LN7
        if C >= Decimal(1) - Decimal('1e-60'): return Decimal(0)
        best = None
        for m in range(1, 8):
            dm = Decimal(m)
            for k in range(1, m):
                l = m - k; v = dm * C - 1
                if v < Decimal('-1e-55'): continue
                if v < 0: v = Decimal(0)
                d = (v / Decimal(k * l)).sqrt()
                a = (Decimal(1) - Decimal(k) * d) / dm; b = a + d
                if a < Decimal('-1e-55') or b > Decimal(1) + Decimal('1e-55'): continue
                if a < 0: a = Decimal(0)
                if b > 1: b = Decimal(1)
                h = Decimal(0)
                if b > 0: h -= Decimal(k) * b * b.ln()
                if a > 0: h -= Decimal(l) * a * a.ln()
                if best is None or h < best: best = h
        if best is None: best = -C.ln() if C > 0 else Decimal(0)
        return best
    def rec(idxs, depth, den, prob):
        if depth >= n: return
        groups = {}; gweights = {}
        for j in idxs:
            key = leaves[j][0][depth]
            groups.setdefault(key, []).append(j)
            gweights[key] = gweights.get(key, Decimal(0)) + ws[j]
        C = Decimal(0)
        for key, w in gweights.items():
            p = w / den; C += p * p
        EC[depth] += prob * C; Eneg[depth] += prob * (-C.ln()); Ephi[depth] += prob * phi(C)
        if depth < n - 1:
            for key, ids in groups.items():
                w = gweights[key]; rec(ids, depth + 1, w, prob * (w / den))
    rec(list(range(len(leaves))), 0, Z, Decimal(1))
    return {'prec': prec, 'R_phi': str(sum(Ephi) - target), 'R2': str(sum(Eneg) - target),
            'R_J': str(-sum(c.ln() for c in EC) - target), 'R_full': str(-Cfull.ln() - target),
            'E_a': str(Ea), 'target': str(target), 'Z': str(Z), 'C_full': str(Cfull)}

def main():
    K = np.array(K18, dtype=np.int64)
    res = {'input': 'pinned K18 D2069', 'K': K18}
    t0 = time.perf_counter(); fast = lib.evaluate(K, use_cache=False); ft = time.perf_counter() - t0
    assert fast is not None
    res['fast'] = {k: (int(fast[k]) if k in ('D','rank','hit_bad') else list(fast[k]) if k=='pivots' else float(fast[k]))
                   for k in ('D','rank','hit_bad','pivots','Z','E_a','target','C_full','R_phi','R2','R_J','R_full')}
    res['fast']['seconds'] = ft
    rr66 = lib66.rref_mod7(K.tolist()); D66 = lib66.signed_kernel_mitm(K.tolist(), split=9, return_weights=True)
    st66 = lib66.sequential_stats(D66, n=18); bad66 = int(lib66.hitting_bad_brute(K.tolist()))
    res['lib66'] = {'rank': int(lib66.rank_mod7(K.tolist())), 'pivots': [int(x) for x in rr66[1]],
                    'hit_bad': bad66, 'D': len(D66),
                    **{k: float(st66[k]) for k in ('Z','E_a','target','C_full','R_phi','R2','R_J','R_full')}}
    Df, wtf = lib.buildD(fast['K'])
    setf = set(tuple(-1 if x == 6 else int(x) for x in row) for row in Df.tolist())
    set66 = set(tuple(int(x) for x in d) for d, w in D66)
    res['D_set_equal'] = (setf == set66); res['D_sizes'] = [len(setf), len(set66)]
    res['rref_equal_lib66'] = bool(np.array_equal(np.array(rr66[0], dtype=np.int64), fast['K']))
    t0 = time.perf_counter(); badpy = hitting_bad_scalar_python(K18); res['hit_bad_python_scalar'] = badpy
    res['scalar_seconds'] = time.perf_counter() - t0
    d70 = decimal_stats(D66, prec=70); res['decimal70'] = d70
    d80 = decimal_stats(D66, prec=80); res['decimal80'] = d80
    exact = Decimal(d80['R_phi']); pinned = Decimal(EXACT_BASELINE_RPHI)
    res['decimal_minus_pinned_w3_80'] = str(exact - pinned)
    res['brief_decimal70_typo_note'] = 'brief Decimal70 ends ...530270; brief w3 Decimal80 and our Decimal80 agree on ...530180340647'; res['brief_decimal70_value'] = d70['R_phi']
    res['checks'] = {
        'rank6': res['fast']['rank'] == 6 and res['lib66']['rank'] == 6,
        'pivots_0_1_2_3_5_9': res['fast']['pivots'] == [0,1,2,3,5,9],
        'hit_bad0_117648': res['fast']['hit_bad'] == 0 and bad66 == 0 and badpy == 0,
        'D2069': res['fast']['D'] == 2069 and res['lib66']['D'] == 2069,
        'D_set_equal': res['D_set_equal'],
        'rref_equal_lib66': res['rref_equal_lib66'],
        'float_Rphi_match': abs(res['fast']['R_phi'] - res['lib66']['R_phi']) < 1e-12,
        'R2_match': abs(res['fast']['R2'] - res['lib66']['R2']) < 1e-12,
        'exact_matches_w3_decimal80_1e-70': abs(exact - pinned) < Decimal('1e-70'),
    }
    with open(os.path.join(OUT, '01_baseline_validation.json'), 'w') as f: json.dump(res, f, indent=1)
    print('fast', res['fast'], flush=True)
    print('D', res['D_size'] if False else res['D_sizes'], 'D_set_equal', res['D_set_equal'], 'bad', bad66, badpy, flush=True)
    print('Decimal80 Rphi', d80['R_phi'], flush=True)
    print('pinned diff', res['decimal_minus_pinned_w3_80'], 'checks', res['checks'], flush=True)
    assert all(res['checks'].values()), res['checks']
    print('BASELINE VERIFICATION PASS', flush=True)

if __name__ == '__main__': main()
