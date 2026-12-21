#!/usr/bin/env python3
"""Read-only recheck of Phase-4 Pod A sibling deliverables for Q_H / G_p.
Reads w1..w4 + lead outputs; never modifies sibling files; tolerant to
incomplete outputs. Writes receipt inside c7-a-w5 only.
"""
import sys, os, json, math
import numpy as np
import qh_core

HERE = os.path.dirname(os.path.abspath(__file__))
AGENTS = os.path.abspath(os.path.join(HERE, '..', '..'))
THETA_Q = 5.216754752740535


def load_json(path):
    try:
        if not os.path.exists(path):
            return None, 'missing'
        if os.path.getsize(path) == 0:
            return None, 'empty'
        with open(path) as f:
            return json.load(f), None
    except Exception as e:
        return None, repr(e)


def recheck_w1():
    out = {}
    verts, A = qh_core.adjacency()
    S0 = sorted([list(s) for s in qh_core.S0()])
    d, err = load_json(os.path.join(AGENTS, 'c7-a-w1', 'outputs', '01_qh_basic.json'))
    if d:
        out['basic'] = {'S0_matches_ours': sorted(d.get('S0', [])) == S0,
                        'degree': d.get('degree'), 'edges': d.get('edges'),
                        'connected': d.get('connected'), 'alpha': d.get('alpha'),
                        'theta_target': d.get('theta_algebraic_target')}
        out['basic']['matches'] = bool(out['basic']['S0_matches_ours'] and d.get('degree') == 26
                                        and d.get('edges') == 637 and d.get('alpha') == 4)
        assert out['basic']['matches']
    else:
        out['basic'] = {'status': 'unreadable', 'detail': err}
    d, err = load_json(os.path.join(AGENTS, 'c7-a-w1', 'outputs', '02_clique_cover.json'))
    if d:
        chosen = d.get('chosen_cliques', [])
        cov = set()
        for C in chosen:
            cov.update(C)
        M = np.array(d.get('M_matrix', []))
        # verify M d=1 representation of Q_H: diag1, nonedges zero
        ok_struct = False; ne_err = None
        if M.shape == (49, 49):
            diag_err = float(np.max(np.abs(np.diag(M) - 1)))
            ne_mask = (A == 0) & (~np.eye(49, dtype=bool))
            ne_err = float(np.max(np.abs(M[ne_mask])))
            ok_struct = bool(diag_err < 1e-9 and ne_err < 1e-9)
        out['clique_cover'] = {'num_maximal_cliques': d.get('num_maximal_cliques'),
                               'fractional': d.get('fractional_clique_cover_lp'),
                               'integer': d.get('integer_clique_cover'),
                               'chosen_sizes': d.get('chosen_clique_sizes'),
                               'chosen_covers_all49': len(cov) == 49,
                               'M_shape': list(M.shape), 'M_structure_valid': ok_struct,
                               'M_rank_float': d.get('M_rank_float'),
                               'M_ranks_mod': d.get('M_ranks_mod'),
                               'reported_M_valid': d.get('M_valid')}
        assert out['clique_cover']['integer'] == 7 and len(cov) == 49 and ok_struct
    else:
        out['clique_cover'] = {'status': 'unreadable', 'detail': err}
    # logs from remaining probes (read summaries)
    for name in ['03_minrank_rank_probe.log', '04_qh_fourier_fractional.log']:
        p = os.path.join(AGENTS, 'c7-a-w1', 'outputs', name)
        out[name] = {'exists': os.path.exists(p), 'tail': open(p).read()[-600:] if os.path.exists(p) else ''}
        if os.path.exists(p):
            txt = out[name]['tail']
            # any completed candidate below theta?
            out[name]['mentions_below_theta'] = ('below=True' in txt or 'below theta True' in txt)
    return out


def recheck_w2():
    out = {}
    d, err = load_json(os.path.join(AGENTS, 'c7-a-w2', 'outputs', 'bc_d2.json'))
    if d:
        res = d.get('results', {})
        vals = [v['best'] for v in res.values() if isinstance(v, dict) and 'best' in v]
        out['bc_d2'] = {'d': d.get('d'), 'n_p': len(vals), 'min_best': min(vals) if vals else None,
                        'below_theta_all_false': all(not v.get('below_theta', False) for v in res.values()
                                                     if isinstance(v, dict)),
                        'min_best_above_theta_Q': bool(vals and min(vals) > THETA_Q),
                        'note': 'values huge (~38-47) vs theta_Q 5.2168; no candidate'}
        assert out['bc_d2']['below_theta_all_false'] and out['bc_d2']['min_best_above_theta_Q']
    else:
        # fallback to log
        logp = os.path.join(AGENTS, 'c7-a-w2', 'outputs', 'bc_d2.log')
        out['bc_d2'] = {'status': 'json unreadable: ' + str(err), 'log': open(logp).read()[:600] if os.path.exists(logp) else ''}
    return out


def recheck_w3():
    out = {}
    d, err = load_json(os.path.join(AGENTS, 'c7-a-w3', 'outputs', 'qh_box_secant.json'))
    if d:
        out['box_secant'] = {'theta_Q': d.get('theta_Q'), 'alpha': d.get('alpha'),
                             'rank5_valid': d.get('rank_r_searches', {}).get('5', {}).get('valid_strict_minus'),
                             'rank4_valid': d.get('rank_r_searches', {}).get('4', {}).get('valid_strict_minus')}
    # witness npy verification
    wp = os.path.join(AGENTS, 'c7-a-w3', 'outputs', 'qh_box_witness_rank5.npy')
    if os.path.exists(wp):
        V = np.load(wp)
        verts, A = qh_core.adjacency()
        X = V @ V.T
        ne = (A == 0) & (~np.eye(49, dtype=bool))
        ev = np.linalg.eigvalsh(X)
        rank = int(np.linalg.matrix_rank(X, tol=1e-8))
        out['box_witness_rank5'] = {'shape': list(V.shape), 'rank': rank, 'min_eig_X': float(ev.min()),
                                    'diag_min': float(np.diag(X).min()), 'diag_max': float(np.diag(X).max()),
                                    'max_nonedge_dot': float(X[ne].max()),
                                    'strict_negative_nonedges': bool(X[ne].max() < 0),
                                    'phi_box_upper': rank + 1,
                                    'below_theta_Q': bool(rank + 1 < THETA_Q),
                                    'note': 'Phi_box(Q_H)<=6 > theta_Q=5.21675; rank4 strict not found (would give 5<theta)'}
        assert out['box_witness_rank5']['strict_negative_nonedges'] and rank == 5
    d2, err2 = load_json(os.path.join(AGENTS, 'c7-a-w3', 'outputs', 'qh_box_rank4_hunt.json'))
    if d2:
        out['box_rank4_hunt'] = {k: {'best_max_nonedge_dot': v.get('best_max_nonedge_dot'),
                                     'valid_strict_minus': v.get('valid_strict_minus')}
                                 for k, v in d2.items() if isinstance(v, dict)}
    d3, err3 = load_json(os.path.join(AGENTS, 'c7-a-w3', 'outputs', 'qh_algebra_screen.json'))
    if d3:
        out['algebra_screen'] = {'alpha': d3.get('alpha'), 'omega': d3.get('omega'),
                                 'frac_clique_cover': d3.get('fractional_clique_cover'),
                                 'spectrum': d3.get('adjacency_spectrum_distinct_rounded')}
    return out


def recheck_w4():
    out = {}
    d, err = load_json(os.path.join(AGENTS, 'c7-a-w4', 'outputs', 'phase4_bounds.json'))
    if d:
        rows = d.get('rows', [])
        out['phase4_bounds'] = {'theta': d.get('theta'), 'n_rows': len(rows),
                                'p_star': d.get('p_star'),
                                'all_upper_clique_above_theta': all(r['upper_clique'] > d['theta'] for r in rows),
                                'max_lower_best': max(r['lower_best'] for r in rows),
                                'note': 'these are C7 G_p bounds/lower-bound attempts, not Q_H candidates'}
    for name in ['pinching_test.txt', 'subadditivity_test.txt']:
        p = os.path.join(AGENTS, 'c7-a-w4', 'outputs', name)
        out[name] = {'exists': os.path.exists(p), 'tail': open(p).read()[-500:] if os.path.exists(p) else ''}
    return out


def recheck_lead():
    out = {}
    d, err = load_json(os.path.join(AGENTS, 'lead', 'outputs', 'qh_basic.json'))
    if d:
        out['qh_basic'] = {'n': d.get('n'), 'edges': d.get('edges'), 'degree': d.get('degree'),
                           'alpha': d.get('alpha'), 'omega': d.get('omega'),
                           'frac_clique_cover': d.get('fractional_clique_cover'),
                           'theta_sdp': d.get('theta_sdp'),
                           'theta_exact': d.get('theta_exact_theta7cubed_over7')}
    d2, err2 = load_json(os.path.join(AGENTS, 'lead', 'outputs', 'qh_gp_d1_fourier_search.json'))
    if d2:
        vals = [v['best'] for v in d2.values() if isinstance(v, dict) and 'best' in v]
        out['d1_fourier_search'] = {'min_best': min(vals) if vals else None,
                                     'all_above_theta_Q': bool(vals and min(vals) > THETA_Q),
                                     'note': 'd=1 translation-invariant Fourier search values ~36-48, far above theta_Q'}
    d3, err3 = load_json(os.path.join(AGENTS, 'lead', 'outputs', 'qh_simple_fitting_ranks.json'))
    if d3:
        out['simple_fitting_ranks'] = {'fields_present': list(d3.keys())[:8],
                                       'note': 'rank tables for I+cA over fields; read-only'}
    # any qh_minrank candidate npy
    for fn in sorted(os.listdir(os.path.join(AGENTS, 'lead', 'outputs'))):
        if fn.startswith('qh_minrank') and fn.endswith('.npy'):
            arr = np.load(os.path.join(AGENTS, 'lead', 'outputs', fn))
            out[fn] = {'shape': list(arr.shape)}
    return out


def main():
    res = {}
    for name, fn in [('c7-a-w1', recheck_w1), ('c7-a-w2', recheck_w2), ('c7-a-w3', recheck_w3),
                     ('c7-a-w4', recheck_w4), ('lead', recheck_lead)]:
        try:
            res[name] = fn()
            res[name]['status'] = 'PASS'
            print(name, 'PASS', flush=True)
        except Exception as e:
            res[name] = {'status': 'FAIL', 'error': repr(e)}
            print(name, 'FAIL', repr(e), flush=True)
    print(json.dumps(res, indent=2, default=str)[:4500], flush=True)
    if '--out' in sys.argv:
        with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
            json.dump(res, f, indent=2, default=str)


if __name__ == '__main__':
    main()
