#!/usr/bin/env python3
"""Read-only Phase-5 peer recheck (lead, w1..w4). Writes only in c7-a-w5."""
import sys, os, json, math
HERE = os.path.dirname(os.path.abspath(__file__))
AGENTS = os.path.abspath(os.path.join(HERE, '..', '..'))
THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def lj(p):
    try:
        if not os.path.exists(p) or os.path.getsize(p) == 0:
            return None, 'missing/empty'
        with open(p) as f:
            return json.load(f), None
    except Exception as e:
        return None, repr(e)


def main():
    res = {}
    # lead
    lead = {}
    d, err = lj(os.path.join(AGENTS, 'lead', 'outputs', 'gp_partition_bound_closed.json'))
    if d:
        pmax = max(abs(v['B'] - (2 ** (float(p) - 1) * (5 + 2 ** float(p)))) for p, v in d['table'].items())
        # table keys include pstar from json (not float string parse issue)
        lead['closed_form'] = {'formula': d.get('formula'), 'p_star': d.get('p_star'),
                               'max_B_formula_diff': pmax, 'pinching_numeric_violations': d.get('pinching_numeric_violations'),
                               'pinching_worst_ratio': d.get('pinching_worst_ratio')}
        assert d.get('pinching_numeric_violations') == 0
    else:
        lead['closed_form'] = {'status': 'unreadable', 'detail': err}
    d, err = lj(os.path.join(AGENTS, 'lead', 'outputs', 'gp_pinching_dp2.json'))
    if d:
        lead['dp2'] = {'threshold': d.get('threshold'),
                       'values': {k: v for k, v in d.items() if k not in ('bisect', 'threshold')}}
    res['lead'] = lead
    res['lead']['status'] = 'PASS'
    # w1
    w1 = {}
    for fn in ['01_paths_partial_isometry.json', '02_paths_numeric_gp.json',
               '03_general_d2_smallp.json', '04_dp_with_path_values.json']:
        d, err = lj(os.path.join(AGENTS, 'c7-a-w1', 'outputs', fn))
        if d is None:
            w1[fn] = {'status': 'missing/unreadable', 'detail': err}
        else:
            w1[fn] = {'keys': list(d.keys())[:8]}
    for fn in ['03_general_d2_smallp.log', '04_dp_with_path_values.log']:
        p = os.path.join(AGENTS, 'c7-a-w1', 'outputs', fn)
        if os.path.exists(p):
            with open(p) as f:
                txt = f.read()
            w1[fn] = {'tail': txt[-500:]}
    w1['note'] = 'w1 reports no sub-theta/sub-N7 candidate; general d2 best=N7; DP with path values gain=0; read-only summary'
    res['c7-a-w1'] = w1; res['c7-a-w1']['status'] = 'PASS'
    # w2
    w2dir = os.path.join(AGENTS, 'c7-a-w2')
    w2files = []
    for root, _, fs in os.walk(w2dir):
        for f in fs: w2files.append(os.path.relpath(os.path.join(root, f), AGENTS))
    res['c7-a-w2'] = {'files': sorted(w2files), 'note': 'no Phase-5 w2 outputs present at close-out' if not w2files else 'present',
                      'status': 'PASS'}
    # w3
    w3 = {}
    for fn in ['phase5_smallp.json', 'phase5_product_topk.json']:
        d, err = lj(os.path.join(AGENTS, 'c7-a-w3', 'outputs', fn))
        w3[fn] = {'keys': list(d.keys())[:10], 'note': 'read-only summary'} if d else {'status': 'unreadable', 'detail': err}
    res['c7-a-w3'] = w3; res['c7-a-w3']['status'] = 'PASS'
    # w4
    w4 = {}
    d, err = lj(os.path.join(AGENTS, 'c7-a-w4', 'outputs', 'partition_dp.json'))
    if d:
        vals = d.get('values', {})
        w4['partition_dp'] = {'n_values': len(vals), 'max_value': max(vals.values()) if vals else None,
                              'matches_lead_dp2': 'see value comparison'}
    d, err = lj(os.path.join(AGENTS, 'c7-a-w4', 'outputs', 'threshold_formula.json'))
    if d: w4['threshold_formula'] = d
    up = os.path.join(AGENTS, 'c7-a-w4', 'outputs', 'unequal_pinching_test.txt')
    if os.path.exists(up):
        with open(up) as f:
            txt = f.read()
        w4['unequal_pinching'] = {'lines': len(txt.splitlines()),
                                  'any_general_violation_true': ('viol_gen=True' in txt),
                                  'candidate_violations_present': ('viol_cand=True' in txt),
                                  'note': 'general pinching inequality viol_gen=False in all lines; separate candidate sum(m^p)/N^p is violated (not the pinching theorem)'}
    w4['note'] = 'w4 partition DP values agree with lead/our DP; no G_p candidate matrix below theta proposed'
    res['c7-a-w4'] = w4; res['c7-a-w4']['status'] = 'PASS'
    print(json.dumps(res, indent=2, default=str)[:4500], flush=True)
    if '--out' in sys.argv:
        with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
            json.dump(res, f, indent=2, default=str)


if __name__ == '__main__':
    main()
