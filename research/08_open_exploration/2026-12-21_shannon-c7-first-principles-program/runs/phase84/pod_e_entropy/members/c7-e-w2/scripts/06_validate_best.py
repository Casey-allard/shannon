#!/usr/bin/env python3
"""Independently validate the best exact candidate found by w2 (or baseline if none).

Uses n18_lib fast evaluator + independent phase66 lib66 (separate RREF, brute
hitting, signed MITM D, scalar sequential stats) + pure-Python scalar hitting +
Decimal70/80 sequential trie. Any candidate must be rank6, bad0/117648, and have
exact R_phi strictly below the pinned baseline to count as a new best.
"""
import importlib.util, json, math, os, sys, time
from decimal import Decimal
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, 'outputs')
sys.path.insert(0, HERE)
import n18_lib as lib
from base_data import K18, EXACT_BASELINE_RPHI

def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod); return mod

v01 = load('v01', os.path.join(HERE, '01_verify_baseline.py'))
lib66 = v01.lib66
baseline_d80 = Decimal('0.8201487036600281658577678895733808781464077347795470474464486095301803406474230')

def gather_candidates():
    cands = [('baseline', K18, None)]
    paths = [('sweep_best', os.path.join(OUT, '02_sweep_best.json')),
             ('sa_best', os.path.join(OUT, '04_best.json')),
             ('beam_best', os.path.join(OUT, '05_beam_best.json')),
             ('ils_best', os.path.join(OUT, '05_ils_best.json')),
             ('tools', os.path.join(OUT, '05_tools.json'))]
    for tag, p in paths:
        if not os.path.exists(p): continue
        try:
            with open(p) as f: d = json.load(f)
        except Exception:
            continue
        if tag == 'tools':
            bo = d.get('best_overall')
            if bo and 'K' in bo: cands.append((tag, bo['K'], bo))
            continue
        if 'K' in d: cands.append((tag, d['K'], d))
    q = os.path.join(OUT, '05_queue.jsonl')
    if os.path.exists(q):
        try:
            with open(q) as f:
                for i, line in enumerate(f):
                    if line.strip():
                        d = json.loads(line); cands.append((f'queue{i}', d['K'], d))
        except Exception: pass
    return cands

def main():
    t0 = time.perf_counter()
    cands = gather_candidates(); evaluated = []
    for tag, Klist, meta in cands:
        try:
            K = np.array(Klist, dtype=np.int64) % 7
            if K.shape != (6, 18): continue
            rec = lib.evaluate(K, use_cache=False)
            if rec is None: continue
            evaluated.append((float(rec['R_phi']), tag, Klist, rec))
        except Exception as e:
            print('skip', tag, repr(e), flush=True)
    evaluated.sort(key=lambda x: x[0])
    best_rp, best_tag, best_Klist, best_rec = evaluated[0]
    K = [[int(x) % 7 for x in row] for row in best_Klist]
    res = {'selected_tag': best_tag, 'input_best_known': best_rp, 'K': K,
           'n_candidates_scanned': len(cands), 'n_exact_valid_scanned': len(evaluated),
           'candidate_tags_top': [(t, rp) for rp, t, _, _ in evaluated[:10]]}
    print('selected', best_tag, 'float Rphi', best_rp, flush=True)
    # independent lib66 validation
    rr66 = lib66.rref_mod7(K); D66 = lib66.signed_kernel_mitm(K, split=9, return_weights=True)
    st66 = lib66.sequential_stats(D66, n=18); bad66 = int(lib66.hitting_bad_brute(K))
    badpy = int(v01.hitting_bad_scalar_python(K))
    fast = lib.evaluate(np.array(K, dtype=np.int64), use_cache=False)
    Df, wtf = lib.buildD(fast['K'])
    setf = set(tuple(-1 if x == 6 else int(x) for x in row) for row in Df.tolist())
    set66 = set(tuple(int(x) for x in d) for d, w in D66)
    res['fast'] = {k: (int(fast[k]) if k in ('D','rank','hit_bad') else list(fast[k]) if k=='pivots' else float(fast[k]))
                   for k in ('D','rank','hit_bad','pivots','Z','E_a','target','C_full','R_phi','R2','R_J','R_full')}
    res['lib66'] = {'rank': int(lib66.rank_mod7(K)), 'pivots': [int(x) for x in rr66[1]],
                    'hit_bad': bad66, 'D': len(D66),
                    **{k: float(st66[k]) for k in ('Z','E_a','target','C_full','R_phi','R2','R_J','R_full')}}
    res['hit_bad_python_scalar'] = badpy
    res['D_set_equal'] = bool(setf == set66); res['D_sizes'] = [len(setf), len(set66)]
    res['rref_equal_lib66'] = bool(np.array_equal(np.array(rr66[0], dtype=np.int64), fast['K']))
    res['fast_equals_KK'] = bool(np.array_equal(np.array(K, dtype=np.int64) % 7, fast['K']))
    d70 = v01.decimal_stats(D66, prec=70); d80 = v01.decimal_stats(D66, prec=80)
    res['decimal70'] = d70; res['decimal80'] = d80
    exact = Decimal(d80['R_phi']); delta_w3 = exact - baseline_d80
    # Compare against our own independent baseline Decimal80 (avoids w3 quoted-value
    # 80th-digit rounding at ~7e-78, which is not a mathematical improvement).
    own_base80 = baseline_d80
    bp = os.path.join(OUT, '01_baseline_validation.json')
    if os.path.exists(bp):
        try:
            with open(bp) as f: b01 = json.load(f)
            own_base80 = Decimal(b01['decimal80']['R_phi'])
        except Exception: pass
    delta = exact - own_base80
    res['exact_Rphi'] = d80['R_phi']; res['exact_delta_vs_baseline'] = str(delta)
    res['exact_delta_vs_w3_quoted_decimal80'] = str(delta_w3)
    res['baseline_own_decimal80'] = str(own_base80)
    res['strictly_below_baseline_exact'] = bool(delta < Decimal('-1e-40'))
    res['exact_tie_vs_own_baseline'] = bool(abs(delta) < Decimal('1e-50'))
    res['baseline_K_equal'] = bool(np.array_equal(np.array(K, dtype=np.int64) % 7, np.array(K18, dtype=np.int64) % 7))
    res['checks'] = {
        'rank6': res['fast']['rank'] == 6 and res['lib66']['rank'] == 6,
        'hitting_bad0_117648': res['fast']['hit_bad'] == 0 and bad66 == 0 and badpy == 0,
        'D_equal_fast_lib66': res['D_set_equal'],
        'rref_equal_lib66': res['rref_equal_lib66'],
        'float_Rphi_match_1e-12': abs(res['fast']['R_phi'] - res['lib66']['R_phi']) < 1e-12,
        'R2_match_1e-12': abs(res['fast']['R2'] - res['lib66']['R2']) < 1e-12,
        'decimal_matches_fast_1e-12': abs(float(exact) - res['fast']['R_phi']) < 1e-12,
    }
    res['elapsed_sec'] = time.perf_counter() - t0
    with open(os.path.join(OUT, '06_validation.json'), 'w') as f: json.dump(res, f, indent=1)
    print('checks', res['checks'], flush=True)
    print('D', res['fast']['D'], 'R_phi_float', repr(res['fast']['R_phi']), 'exact_delta', str(delta), flush=True)
    print('Decimal80', d80['R_phi'], flush=True)
    assert all(res['checks'].values()), res['checks']
    print('VALIDATION PASS', flush=True)

if __name__ == '__main__': main()
