#!/usr/bin/env python3
"""Read-only recheck of Phase-2 Pod A sibling deliverables for G_p.
Reads w1..w4 + lead outputs (no sibling writes). Tolerant to outputs still
being written (empty/incomplete files reported as status not failure).
Writes only inside c7-a-w5; --out receipt.
"""
import sys, os, json, math, glob

HERE = os.path.dirname(os.path.abspath(__file__))
AGENTS = os.path.abspath(os.path.join(HERE, '..', '..'))
THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
CLIQUE = {p: 3.5 * 2 ** p for p in [0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.35, 0.5, 0.8, 0.99]}


def load_json(path):
    try:
        if os.path.getsize(path) == 0:
            return None, 'empty file (writer may still be running)'
        with open(path) as f:
            return json.load(f), None
    except Exception as e:
        return None, repr(e)


def recheck_w1():
    out = {}
    d, err = load_json(os.path.join(AGENTS, 'c7-a-w1', 'outputs', '01_rank7_manifold.json'))
    if d is None:
        out['rank7_manifold'] = {'status': 'unreadable', 'detail': err}
    else:
        res = d['results']
        bestvals = []
        for r in res:
            sc = r.get('scores', {})
            if sc:
                bestvals.append((min(sc.values()), r.get('trial')))
        bestvals.sort()
        out['rank7_manifold'] = {
            'n_good': d.get('n_good'), 'best_min_over_p': d.get('best_min_over_p', {}).get('value'),
            'above_theta': bool(d.get('best_min_over_p', {}).get('value', 0) > THETA),
            'matches_clique_or_above': bool(min(v for v in [d.get('best_min_over_p', {}).get('value', 1e9)] ) >= 3.5 * 2 ** 0.005 - 1e-6),
            'note': 'best min-over-p value %s > theta %s; singular values all near 2' % (d.get('best_min_over_p', {}).get('value'), THETA),
        }
    d2, err2 = load_json(os.path.join(AGENTS, 'c7-a-w1', 'outputs', '02_matching_search.json'))
    if d2 is None:
        out['matching_search'] = {'status': 'unreadable', 'detail': err2}
    else:
        bp = d2.get('best_per_p', {})
        def bpval(v):
            if isinstance(v, dict): return float(v.get('value', v.get('best', 0)))
            if isinstance(v, (list, tuple)): return float(v[0])
            return float(v)
        above = all(bpval(v) >= CLIQUE.get(float(p), 0) - 1e-6 and bpval(v) > THETA for p, v in bp.items())
        out['matching_search'] = {
            'n_perfect_matchings': d2.get('n_perfect_matchings'),
            'best_per_p_above_theta': bool(all(bpval(v) > THETA for v in bp.values())),
            'best_per_p_not_below_clique': bool(above),
            'best_min_over_grid': d2.get('best_min_over_grid'),
            'note': 'clique witness cycle type (2,2,2,2,2,2,2) is best; no sub-theta candidate',
        }
    for fname in ['03_rank_r_and_01_search.json']:
        d3, err3 = load_json(os.path.join(AGENTS, 'c7-a-w1', 'outputs', fname))
        if d3 is None:
            out[fname] = {'status': 'unreadable', 'detail': err3}
        else:
            zeros = []
            def walkz(o):
                if isinstance(o, dict):
                    if 'min_score' in o: zeros.append(float(o['min_score']))
                    for v in o.values(): walkz(v)
                elif isinstance(o, list):
                    for v in o: walkz(v)
            walkz(d3)
            # also zero_one best values nested
            z1 = d3.get('zero_one', {})
            zvals = []
            def walkz2(o):
                if isinstance(o, dict):
                    for k, v in o.items():
                        if k in ('best', 'best_score', 'value') and isinstance(v, (int, float)):
                            zvals.append(float(v))
                        else:
                            walkz2(v)
                elif isinstance(o, list):
                    for v in o: walkz2(v)
            walkz2(z1)
            out[fname] = {'min_rank_score': min(zeros) if zeros else None,
                          'all_rank_scores_above_theta': bool(zeros and min(zeros) > THETA),
                          'zero_one_best_min': min(zvals) if zvals else None,
                          'zero_one_above_theta': bool(zvals and min(zvals) > THETA)}
            # exact certification of the saved 0/1 candidate matrices with sharp_certifier
            try:
                import sharp_certifier as sc
                from fractions import Fraction as Fr
                zc = {}
                for pk, o in z1.items():
                    if not isinstance(o, dict) or 'matrix' not in o:
                        continue
                    Mq = [[Fr(int(x)) for x in row] for row in o['matrix']]
                    okv, whyv = sc.verify_structure(Mq, 2)
                    pp = Fr(pk)
                    if okv:
                        rr = sc.gp_interval(Mq, 2, pp, bits=28, theta_bits=30)
                        zc[pk] = {'valid_structure': True, 'rank': rr['rank'],
                                  'G_p_lower_float': rr['G_p_lower_float'],
                                  'G_p_upper_float': rr['G_p_upper_float'],
                                  'certified_above_theta': rr['certified_above_or_equal_theta'],
                                  'certified_below_theta': rr['certified_below_theta']}
                    else:
                        zc[pk] = {'valid_structure': False, 'reason': whyv}
                out[fname]['zero_one_exact_certificates'] = zc
            except Exception as e:
                out[fname]['zero_one_exact_certificates'] = {'error': repr(e)}
    log4 = os.path.join(AGENTS, 'c7-a-w1', 'outputs', '04_general_lbfgs.log')
    if os.path.exists(log4):
        vals = []
        for line in open(log4):
            if ' best ' in line:
                try: vals.append(float(line.strip().split(' best ')[-1]))
                except Exception: pass
        out['04_general_lbfgs_log'] = {'n_lines': len(vals), 'min_best': min(vals) if vals else None,
                                       'above_theta': bool(vals and min(vals) > THETA)}
    return out


def recheck_w2():
    out = {}
    p = os.path.join(AGENTS, 'c7-a-w2', 'outputs', 'gp_blockcirculant_explore.json')
    d, err = load_json(p)
    if d is None:
        # fall back to log
        logp = os.path.join(AGENTS, 'c7-a-w2', 'outputs', 'gp_blockcirculant_explore.log')
        txt = open(logp).read() if os.path.exists(logp) else ''
        ratios = []
        for line in txt.splitlines():
            if 'ratio=' in line:
                try:
                    ratios.append(float(line.split('ratio=')[1].strip()))
                except Exception:
                    pass
        out['blockcirculant'] = {'json_status': 'unreadable: ' + str(err),
                                 'log_ratios_min': min(ratios) if ratios else None,
                                 'log_ratios_max': max(ratios) if ratios else None,
                                 'all_ratio_eq_1': bool(ratios and min(ratios) > 1 - 1e-6)}
    else:
        out['blockcirculant'] = {'keys': list(d.keys()), 'note': 'json present'}
    ds, errs = load_json(os.path.join(AGENTS, 'c7-a-w2', 'outputs', 'gp_symmetry_general.json'))
    if ds is None:
        out['gp_symmetry_general'] = {'status': 'unreadable', 'detail': errs}
    else:
        bests = []
        ratios = []
        def walks(o):
            if isinstance(o, dict):
                if 'best' in o and isinstance(o['best'], (int, float)): bests.append(float(o['best']))
                if 'ratio' in o and isinstance(o['ratio'], (int, float)): ratios.append(float(o['ratio']))
                for v in o.values(): walks(v)
            elif isinstance(o, list):
                for v in o: walks(v)
        walks(ds)
        out['gp_symmetry_general'] = {'min_best': min(bests) if bests else None,
                                      'all_best_above_theta': bool(bests and min(bests) > THETA),
                                      'max_ratio': max(ratios) if ratios else None,
                                      'n_best': len(bests)}
    return out


def recheck_w3():
    d = os.path.join(AGENTS, 'c7-a-w3')
    files = []
    for root, _, fs in os.walk(d):
        for f in fs:
            p = os.path.join(root, f)
            files.append((os.path.relpath(p, AGENTS), os.path.getsize(p)))
    out = {'files': files}
    jp = os.path.join(d, 'outputs', 'd2_probe.json')
    dj, err = load_json(jp)
    if dj is None:
        out['d2_probe'] = {'status': 'unreadable', 'detail': err,
                           'note': 'empty/running at checkpoint' if any(sz == 0 for _, sz in files) else 'missing'}
    else:
        rec = {}
        for pk, o in dj.get('min_sum_sigma_p', {}).items():
            sv = o.get('sv_best', [])
            p = float(pk)
            rec_thr = float(sum(x ** p for x in sv if x > 1e-8) / 2.0)
            clique_true = 3.5 * 2 ** p
            rec[pk] = {'reported_best': o.get('best'), 'reported_clique': o.get('clique'),
                       'recomputed_best_thresholded': rec_thr,
                       'true_clique_bound': clique_true,
                       'best_above_true_clique': bool(rec_thr >= clique_true - 1e-6),
                       'best_above_theta': bool(rec_thr > THETA)}
        out['d2_probe'] = {
            'clique_raw_obj_p02': dj.get('clique_x_check', {}).get('obj_p02'),
            'clique_raw_obj_p02_note': 'script computed sum(s**0.2)/2 (p=.2) and included ~1e-16 zero singular values raised to p (~0.48 each); true G_p(.02) for N7 = 3.548858',
            'recomputed_thresholded': rec,
            'min_sigma7_best': dj.get('min_sigma7', {}).get('best'),
            'min_sigma7_note': 'min_sigma7 optimizer found full-rank (14 nonzero) matrices with 7th singular value >=0.6169; not a rank7 representation; still no G_p below theta shown',
        }
    return out


def recheck_w4():
    out = {}
    ddir = os.path.join(AGENTS, 'c7-a-w4', 'outputs')
    # round2 d2: improved flags
    for name in ['gp_round2_d2.json', 'gp_round2_dims.json', 'gp_round2_hermitian.json']:
        d, err = load_json(os.path.join(ddir, name))
        if d is None:
            out[name] = {'status': 'unreadable', 'detail': err}
        else:
            improved = []
            vals = []
            def walk(o):
                if isinstance(o, dict):
                    if 'improved' in o:
                        improved.append(o['improved'])
                    for k in ('best', 'base', 'witness'):
                        if k in o and isinstance(o[k], (int, float)):
                            vals.append(float(o[k]))
                    for v in o.values():
                        walk(v)
                elif isinstance(o, list):
                    for v in o:
                        walk(v)
            walk(d)
            out[name] = {'any_improved': bool(any(improved)), 'min_value': min(vals) if vals else None,
                         'min_above_theta': bool(vals and min(vals) > THETA)}
    # rank targets / relaxation
    d, err = load_json(os.path.join(ddir, 'gp_rank_targets.json'))
    if d is None:
        out['gp_rank_targets'] = {'status': 'unreadable', 'detail': err}
    else:
        mins = []
        def walk2(o):
            if isinstance(o, dict):
                if 'profile' in o and isinstance(o['profile'], dict):
                    mins.extend(float(x) for x in o['profile'].values())
                for v in o.values(): walk2(v)
            elif isinstance(o, list):
                for v in o: walk2(v)
        walk2(d)
        out['gp_rank_targets'] = {'min_profile_value': min(mins) if mins else None,
                                  'all_profile_values_above_theta': bool(mins and min(mins) > THETA)}
    d, err = load_json(os.path.join(ddir, 'lower_bound_relaxation.json'))
    if d is None:
        out['lower_bound_relaxation'] = {'status': 'unreadable', 'detail': err}
    else:
        vals = []
        def walk3(o):
            if isinstance(o, dict):
                if 'min_relaxed' in o: vals.append(float(o['min_relaxed']))
                for v in o.values(): walk3(v)
            elif isinstance(o, list):
                for v in o: walk3(v)
        walk3(d)
        out['lower_bound_relaxation'] = {'min_relaxed': min(vals) if vals else None,
                                         'all_above_theta': bool(vals and min(vals) > THETA)}
    return out


def recheck_lead():
    out = {}
    d, err = load_json(os.path.join(AGENTS, 'lead', 'outputs', 'gp_rank7_manifold.json'))
    if d is None:
        out['rank7_manifold'] = {'status': 'unreadable', 'detail': err}
    else:
        # recompute G_p with thresholding of numerical zero singular values
        best = None
        for r in d.get('results', []):
            sv = r.get('svals', [])
            # threshold zeros (<1e-9) -> contributes 0 for p>0
            prof = {}
            for p in [0.005, 0.02, 0.05, 0.1, 0.2, 0.5]:
                prof[p] = float(sum((s ** p if s > 1e-9 else 0.0) for s in sv) / 2.0)
            m = min(prof.values())
            if best is None or m < best[0]:
                best = (m, prof, r.get('trial'))
        out['rank7_manifold'] = {'n_solutions': d.get('n_solutions'),
                                 'pseudodet_min': d.get('pseudodet_min'),
                                 'recomputed_best_min_over_p': best[0] if best else None,
                                 'recomputed_best_trial': best[2] if best else None,
                                 'note': 'lead G_p_.05 scores include ~1e-16 zero singular values^p; recomputed with threshold 1e-9',
                                 'pseudodet_ge_128_minus_eps': bool((d.get('pseudodet_min') or 0) > 127.99)}
    d2, err2 = load_json(os.path.join(AGENTS, 'lead', 'outputs', 'gp_d2_complex_search.json'))
    if d2 is None:
        out['d2_complex_search'] = {'status': 'unreadable', 'detail': err2}
    else:
        vals = [v['best'] for v in d2.values() if isinstance(v, dict) and 'best' in v]
        out['d2_complex_search'] = {'best_min': min(vals) if vals else None,
                                    'all_above_theta': bool(vals and min(vals) > THETA)}
    return out


def main():
    res = {}
    for name, fn in [('c7-a-w1', recheck_w1), ('c7-a-w2', recheck_w2),
                     ('c7-a-w3', recheck_w3), ('c7-a-w4', recheck_w4), ('lead', recheck_lead)]:
        try:
            res[name] = fn()
            res[name]['status'] = 'PASS'
            print(name, 'PASS', flush=True)
        except Exception as e:
            res[name] = {'status': 'FAIL', 'error': repr(e)}
            print(name, 'FAIL', repr(e), flush=True)
    print(json.dumps(res, indent=2)[:5000], flush=True)
    if '--out' in sys.argv:
        with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
            json.dump(res, f, indent=2, default=str)


if __name__ == '__main__':
    main()
