#!/usr/bin/env python3
"""Task 3: collect rho_2(C7^n) data, root sequence, comparison with theta, extrapolation.

Our C7^2 plain value comes from outputs/02_rho2_c7sq.json if present.
Recorded Stage41 bounds are quoted with their exact JSON sources in the README.
No finite-level number is treated as a Theta bound.
"""
import json
import os
import math
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
# recorded Stage 41 intervals (m1_wp1_1_c7_results.json, m1_wp1_3_c7_pow4_results.json)
REC = {
    1: dict(pos_lb=3.0, pos_ub=3.0, sgn_lb=3.0, sgn_ub=3.0),
    2: dict(pos_lb=10.001019581725018, pos_ub=10.01097889751517,
            sgn_lb=10.006281876191439, sgn_ub=10.014761948714701),
    3: dict(pos_lb=33.96868130628979, pos_ub=34.02902673386468,
            sgn_lb=34.05216940514958, sgn_ub=34.11384697581989),
    4: dict(pos_lb=114.63044418732723, pos_ub=116.37657659695438,
            sgn_lb=114.95502404377461, sgn_ub=116.70599359404446),
}
ALPHA_LOWER = {1: 3, 2: 10, 3: 33, 4: 108}  # known exact / corridor lower (alpha C7^4 in [108,112])


def mid(a, b):
    return 0.5 * (a + b)


def main():
    out = {'theta_C7': THETA, 'theta_powers': {str(n): THETA ** n for n in range(1, 5)}}
    # our computed values (if available)
    c7 = None
    p = os.path.join(OUT, '02_rho2_c7sq.json')
    if os.path.exists(p):
        with open(p) as f:
            c7 = json.load(f)
    c5 = None
    p5 = os.path.join(OUT, '02_rho2_c5sq.json')
    if os.path.exists(p5):
        with open(p5) as f:
            c5 = json.load(f)
    out['our_c7sq'] = c7
    out['our_c5sq'] = c5
    out['recorded_stage41_bounds'] = {str(k): v for k, v in REC.items()}
    out['recorded_notes'] = [
        'theta(C7)=3.3176672073940954; theta(C7)^2=11.006915699..., VSC(C7^2)=10.936722 (record, not recomputed here).',
        'alpha(C7^2)=10 exact (our MILP); alpha(C7^3)=33 recorded.',
        'Stage41 Las_2^+ and Las_2^signed are supermultiplicative under boxtimes; L_infty^+ = sup_n Las_2^+(C7^n)^{1/n} >= 114.630444^(1/4)=3.272088 > C23 floor 3.25884075 (A41-4).',
        'Stage41: fixed-level Las_2 retired as a Theta(C7) upper-bound engine; no theorem in the record proves L_infty^+ = theta. Upper bound theta is unconditional via level-2 <= level-1 = theta.',
    ]
    rows = []
    for n in range(1, 5):
        r = REC[n]
        pos_mid = mid(r['pos_lb'], r['pos_ub'])
        sgn_mid = mid(r['sgn_lb'], r['sgn_ub'])
        a_pos_lb = r['pos_lb'] ** (1.0 / n)
        a_pos_ub = r['pos_ub'] ** (1.0 / n)
        a_sgn_lb = r['sgn_lb'] ** (1.0 / n)
        a_sgn_ub = r['sgn_ub'] ** (1.0 / n)
        row = dict(
            n=n,
            alpha_lower=ALPHA_LOWER[n],
            theta_power=THETA ** n,
            pos_lb=r['pos_lb'], pos_ub=r['pos_ub'],
            sgn_lb=r['sgn_lb'], sgn_ub=r['sgn_ub'],
            pos_root_lb=a_pos_lb, pos_root_ub=a_pos_ub,
            sgn_root_lb=a_sgn_lb, sgn_root_ub=a_sgn_ub,
            pos_value_over_theta_n=pos_mid / (THETA ** n),
            pos_root_over_theta=mid(a_pos_lb, a_pos_ub) / THETA,
            pos_root_gap_to_theta=THETA - mid(a_pos_lb, a_pos_ub),
        )
        if n == 2 and c7 is not None:
            var = c7.get('variants', {}).get('plain', {})
            if var.get('value') is not None:
                row['our_plain_value'] = var['value']
                row['our_plain_root'] = var['value'] ** 0.5
                row['our_plain_root_over_theta'] = row['our_plain_root'] / THETA
                row['our_plain_gap_to_theta'] = THETA - row['our_plain_root']
        rows.append(row)
    out['rows'] = rows
    # root sequence from recorded Las_2^+ midpoints
    a = [0.0] + [mid(r['pos_lb'] ** (1.0 / n), r['pos_ub'] ** (1.0 / n)) for n in range(1, 5) for r in [REC[n]]]
    out['pos_midpoint_roots'] = {str(n): a[n] for n in range(1, 5)}
    # ratios of deficits and of theta^n - value
    out['deficits'] = {str(n): THETA - a[n] for n in range(1, 5)}
    out['deficit_ratios'] = {str(n): (THETA - a[n + 1]) / (THETA - a[n]) for n in range(1, 4)}
    # Aitken Delta^2 on last three recorded midpoint roots (n=2,3,4)
    a2, a3, a4 = a[2], a[3], a[4]
    aitken = a2 - (a3 - a2) ** 2 / (a4 - 2 * a3 + a2)
    out['aitken_n234_midpoints'] = aitken
    # linear fit log(theta - a_n) = c + b n using n=1..4
    d = np.array([THETA - a[n] for n in range(1, 5)])
    ns = np.arange(1, 5, dtype=float)
    b, c = np.polyfit(ns, np.log(d), 1)
    out['deficit_geometric_fit'] = dict(b=float(b), c=float(c), ratio_per_step=float(np.exp(b)),
                                        first_gap=float(d[0]),
                                        predicted_gap_at_n10=float(np.exp(c + b * 10)))
    # extrapolate a_n = theta - d_n from fit (by construction limit theta)
    out['extrapolated_limit_geometric_model'] = THETA
    # direct normalized ratios
    out['pos_value_ratios_to_theta_power'] = {
        str(r['n']): (mid(REC[r['n']]['pos_lb'], REC[r['n']]['pos_ub']) / (THETA ** r['n'])) for r in rows}
    out['pos_root_ratios_to_theta'] = {
        str(r['n']): (mid(REC[r['n']]['pos_lb'] ** (1.0 / r['n']), REC[r['n']]['pos_ub'] ** (1.0 / r['n'])) / THETA) for r in rows}
    # signed (=plain by diagonal PSD) sequence, our rho_2 definition
    b = [0.0] + [mid(REC[n]['sgn_lb'] ** (1.0 / n), REC[n]['sgn_ub'] ** (1.0 / n)) for n in range(1, 5)]
    out['signed_plain_midpoint_roots'] = {str(n): b[n] for n in range(1, 5)}
    out['signed_deficits'] = {str(n): THETA - b[n] for n in range(1, 5)}
    out['signed_deficit_ratios'] = {str(n): (THETA - b[n + 1]) / (THETA - b[n]) for n in range(1, 4)}
    out['signed_value_ratios_to_theta_power'] = {
        str(r['n']): (mid(REC[r['n']]['sgn_lb'], REC[r['n']]['sgn_ub']) / (THETA ** r['n'])) for r in rows}
    out['signed_root_ratios_to_theta'] = {
        str(r['n']): (mid(REC[r['n']]['sgn_lb'] ** (1.0 / r['n']), REC[r['n']]['sgn_ub'] ** (1.0 / r['n'])) / THETA) for r in rows}
    with open(os.path.join(OUT, '03_asymptotics_analysis.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print(json.dumps({k: out[k] for k in ['theta_C7', 'pos_midpoint_roots', 'deficits',
                                          'deficit_ratios', 'aitken_n234_midpoints',
                                          'deficit_geometric_fit',
                                          'pos_value_ratios_to_theta_power',
                                          'pos_root_ratios_to_theta',
                                          'signed_plain_midpoint_roots','signed_deficits','signed_deficit_ratios',
                                          'signed_value_ratios_to_theta_power','signed_root_ratios_to_theta']}, indent=2))
    for row in rows:
        print('n', row['n'], 'pos roots', row['pos_root_lb'], row['pos_root_ub'],
              'our plain', row.get('our_plain_value'), row.get('our_plain_root'))


if __name__ == '__main__':
    main()
