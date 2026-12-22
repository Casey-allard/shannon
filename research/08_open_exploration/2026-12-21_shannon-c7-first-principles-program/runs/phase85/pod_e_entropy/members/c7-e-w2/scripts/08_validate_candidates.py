#!/usr/bin/env python3
"""Phase85 w2: validate best candidate found across own + peer outputs against
pinned n15 K15 D563 baseline. Exact rank/hitting/D/float/Decimal; if any strict
improvement: n30/n36 propagation audit. Writes 08_validation.json.
"""
import os, sys, json, time, hashlib, itertools
import numpy as np
from decimal import Decimal
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, 'outputs')
sys.path.insert(0, HERE)
import n15_lib as L
import dec_lib
from search_lib import Ev15, compact, BASE_RPHI_TRIE, _walk_K
from base_data import K15, EXACT_BASELINE_RPHI

N = 15


def scan_dirs():
    dirs = [OUT]
    members = os.path.normpath(os.path.join(HERE, '..', '..'))
    for m in ('c7-e-w1', 'c7-e-w3', 'c7-e-w5'):
        d = os.path.join(members, m, 'outputs')
        if os.path.isdir(d):
            dirs.append(d)
    podout = os.path.normpath(os.path.join(OUT, '..', '..', 'outputs'))
    if os.path.isdir(podout):
        dirs.append(podout)
    return dirs


def collect():
    cands = {}
    files_scanned = 0
    for base in scan_dirs():
        for dirpath, _, files in os.walk(base):
            for fn in sorted(files):
                if not (fn.endswith('.json') or fn.endswith('.jsonl')):
                    continue
                p = os.path.join(dirpath, fn)
                if os.path.getsize(p) > 30 * 1024 * 1024:
                    continue
                try:
                    if fn.endswith('.jsonl'):
                        with open(p) as f:
                            objs = []
                            for x in f.readlines()[-300:]:
                                x = x.strip()
                                if x:
                                    try: objs.append(json.loads(x))
                                    except Exception: pass
                    else:
                        with open(p) as f:
                            objs = [json.load(f)]
                except Exception:
                    continue
                files_scanned += 1
                for o in objs:
                    try:
                        for Krow, order in _walk_K(o):
                            Kc = np.array(Krow, dtype=np.int64) % 7
                            if order is not None:
                                Kc = Kc[:, list(order)]
                            rr = L.rref_mod7(Kc)
                            if rr is None:
                                continue
                            kb = rr[0].astype(np.uint8).tobytes()
                            if kb not in cands:
                                cands[kb] = (rr[0], os.path.relpath(p, os.path.dirname(ROOT)))
                    except Exception:
                        continue
    return cands, files_scanned


def dec_metrics(D, prec):
    dd = dec_lib.trie_decimal(D, prec=prec)
    return {k: dec_lib.dec_to_str(dd[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target', 'C_full', 'Z', 'H', 'HminusL')}


def main():
    t0 = time.time()
    os.makedirs(OUT, exist_ok=True)
    ev = Ev15()
    Kb = np.array(K15, dtype=np.int64)
    base_rec = ev.eval_full(Kb)
    Db, wtb = L.buildD15(Kb)
    base_dec80 = dec_metrics(Db, 80)
    base_dec160 = dec_metrics(Db, 160)
    cands, files_scanned = collect()
    print(f'collected {len(cands)} unique canonical 5x15 candidates from {files_scanned} files', flush=True)
    valid = 0; invalid_hit = 0; invalid_rank = 0
    best = None; best_src = None; top = []
    base_key = Kb.astype(np.uint8).tobytes()
    n_own = 0
    for kb, (R, src) in cands.items():
        if kb == base_key:
            rec = base_rec
        else:
            if L.hitting_bad(R) != 0:
                invalid_hit += 1; continue
            D, wt = L.buildD15(R)
            st = L.stats_from_D(D, wt)
            rec = compact({'K': R, 'pivots': L.rref_mod7(R)[1], 'rank': 5, 'hit_bad': 0, **st})
        valid += 1
        top.append((rec['R_phi'], rec['D'], src, rec))
        if best is None or rec['R_phi'] < best['R_phi'] - 1e-15:
            best = rec; best_src = src
    top.sort(key=lambda x: x[0])
    top = [(float(r), int(D), s, rec) for r, D, s, rec in top[:12]]
    delta = float(best['R_phi'] - base_rec['R_phi']) if best else None
    strictly_below_float = bool(best is not None and best['R_phi'] < base_rec['R_phi'] - 1e-10)
    out = {
        'phase': 85, 'member': 'c7-e-w2', 'role': 'validate_candidates',
        'files_scanned': files_scanned, 'unique_candidates': len(cands),
        'valid_rank5_hitting': valid, 'invalid_hit': invalid_hit,
        'baseline': {'K': [[int(x) for x in r] for r in Kb], 'D': int(len(Db)),
                     'float': {k: float(base_rec[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'E_a', 'target', 'C_full', 'Z')},
                     'decimal80': base_dec80, 'decimal160_R_phi': base_dec160['R_phi']},
        'best_candidate': best, 'best_source': best_src,
        'best_delta_vs_baseline_float': delta,
        'strictly_below_baseline_float': strictly_below_float,
        'top12': [{'R_phi': r, 'D': D, 'source': s} for r, D, s, rec in top],
        'elapsed': time.time() - t0,
    }
    new_best = False
    if strictly_below_float:
        # full independent exact audit of the best candidate
        Kc = np.array(best['K'], dtype=np.int64)
        rr = L.rref_mod7(Kc)
        checks = {'is_rref': bool(rr is not None and np.array_equal(rr[0], Kc)),
                  'pivots': list(rr[1])}
        bad = L.hitting_bad(Kc)
        checks['hitting_bad'] = int(bad); checks['hitting_ok'] = bad == 0
        sets = {}; Ds = {}
        for split in (7, 6, 8, 5, 9):
            Ds[split], wts = L.buildD15(Kc) if split == 7 else L.buildD(Kc, split=split)
            sets[split] = L.dset_keys(Ds[split])
        checks['D'] = int(len(Ds[7]))
        checks['splits_set_equal'] = {str(sp): bool(np.array_equal(sets[sp], sets[7])) for sp in sets}
        checks['kernel_property_ok'] = bool(np.all((Ds[7].astype(np.int64) @ Kc.T) % 7 == 0))
        checks['weight_hist'] = {str(int(w)): int((wts == w).sum()) for w in np.unique(wts)}
        dd80 = dec_metrics(Ds[7], 80); dd160 = dec_metrics(Ds[7], 160)
        exact_lower = Decimal(dd160['R_phi']) < Decimal(base_dec160['R_phi'])
        checks['decimal80'] = dd80
        checks['decimal160_R_phi'] = dd160['R_phi']
        checks['delta_decimal160'] = dec_lib.dec_to_str(Decimal(dd160['R_phi']) - Decimal(base_dec160['R_phi']))
        checks['exact_strict_improvement'] = bool(exact_lower)
        checks['R2_decimal160'] = dd160['R2']; checks['R_J_decimal160'] = dd160['R_J']; checks['R_full_decimal160'] = dd160['R_full']
        out['new_best_audit'] = checks
        new_best = bool(exact_lower)
        if exact_lower:
            # propagation predictions (n30=n15xn15 block diagonal; n36=n21 D7721 + n15)
            rp_new = Decimal(dd160['R_phi']); rp_base = Decimal(base_dec160['R_phi'])
            n30_dec = dd160['R_phi']  # printed full; compute 2*rp precisely from Decimal
            from decimal import getcontext
            getcontext().prec = 160
            d30 = Decimal(dd160['R_phi']) * 2
            d36 = Decimal('0.9468978101681209') + Decimal(dd160['R_phi'])
            out['propagation_predicted'] = {
                'n30_block_diag_new_rank10_D_new_sq': {'D': int(best['D']) ** 2,
                    'R_phi': dec_lib.dec_to_str(d30),
                    'hitting_note': 'block_diag of two hitting factors is hitting; exhaustive 7^10-1 check delegated to w3'},
                'n36_n21_D7721_plus_new': {'D': 7721 * int(best['D']),
                    'R_phi': dec_lib.dec_to_str(d36),
                    'baseline_n36_record': '1.6343827662191055', 'baseline_n30_record': '1.3749699121019736'},
            }
    out['new_best_found'] = new_best
    out['verdict'] = ('NEW STRICT n15 BEST FOUND' if new_best else
                      'BASELINE_ONLY_NO_STRICT_IMPROVEMENT')
    out['R_phi_positive'] = bool(Decimal(base_dec160['R_phi']) > 0)
    with open(os.path.join(OUT, '08_validation.json'), 'w') as f:
        json.dump(out, f, indent=1)
    print('VALIDATION', out['verdict'], 'cands', len(cands), 'valid', valid,
          'best_Rphi', best['R_phi'] if best else None, 'best_D', best['D'] if best else None,
          'delta', delta, 'best_source', best_src, 'elapsed %.1f' % out['elapsed'], flush=True)


if __name__ == '__main__':
    main()
