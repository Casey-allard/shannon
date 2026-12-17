#!/usr/bin/env python3
"""Step 23 Convocation / seat conjecturer -- arithmetic behind README.md.

CPU only, stdlib only (math, json). Asserts every number quoted in the conjecturer memo.
Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B value_suspects.py
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))

TH = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH_LO = 3.258840754746108517194270523056  # audited d=700 C23 lower bound
TH_LO_LEAN = 3.258840066218353            # pure-kernel Lean floor
THETA_W = 367.58856 ** (1.0 / 5.0)         # theta_w(P*)^(1/5), P* = C5[359,19,8,8,348]
THETA_W_SQ = 367.58856
AFFINE_MIXED_LM = 3.278704                # Theta_mix(1/2)^2/theta, 3-pt Aitken (ROUND5_NOTE)
SQRT5 = math.sqrt(5.0)
TH_BAR = 7.0 / TH


def poly(x):
    """Minimal polynomial of theta: x^3 + 7 x^2 - 49 x + 49."""
    return x ** 3 + 7.0 * x ** 2 - 49.0 * x + 49.0


def main():
    out = {}
    assert abs(poly(TH)) < 1e-10, poly(TH)
    # the three conjugates: 7*(2cos(k pi/7))/(2 + 2cos(k pi/7)), k = 1,3,5
    conj = []
    for k in (1, 3, 5):
        x = 2.0 * math.cos(k * math.pi / 7.0)
        conj.append(7.0 * x / (2.0 + x))
    assert abs(sum(conj) + 7.0) < 1e-9
    assert abs((conj[0] * conj[1] + conj[0] * conj[2] + conj[1] * conj[2]) + 49.0) < 1e-9
    assert abs(conj[0] * conj[1] * conj[2] + 49.0) < 1e-9
    out['theta'] = TH
    out['minpoly'] = 'x^3+7x^2-49x+49'
    out['conjugates'] = conj
    out['theta_bar'] = TH_BAR
    out['theta_lower'] = TH_LO
    out['theta_lower_lean'] = TH_LO_LEAN
    out['gap'] = TH - TH_LO
    out['rel_gap'] = (TH - TH_LO) / TH
    out['kappa'] = math.log(TH / TH_LO)
    assert abs((TH - TH_LO) / TH - 0.017733) < 1e-5
    assert abs(math.log(TH / TH_LO) - 0.017890) < 1e-5

    # ---- deficit table: (d, best known alpha(C7^d)) ----
    rec = [(1, 3), (2, 10), (3, 33), (4, 108), (5, 367), (6, 1109), (7, 3686),
           (8, 12143), (10, 134753), (20, 18184849857)]
    rows = []
    for d, a in rec:
        root = a ** (1.0 / d)
        rho = a / TH ** d
        rows.append(dict(d=d, alpha=a, root=root, rho=rho,
                         kappa_d=-math.log(rho) / d, share=root / TH))
    out['deficit_table'] = rows
    out['kappa_700'] = math.log(TH / TH_LO)
    for row in (rows[4], rows[8], rows[9]):
        assert abs(row['kappa_d'] - 0.0181) < 5e-4, row
    assert abs(rows[-1]['root'] - 3.2582581179981984) < 1e-9

    # ---- admissibility window for a G1-tight point: y in (7/x, sqrt5] ----
    win = []
    for x in [TH_LO, 3.26, 3.27, 3.28, 3.30, 3.31, TH]:
        win.append(dict(x=x, y_min=7.0 / x, y_max=SQRT5))
    out['window_G1_tight'] = win
    assert abs(7.0 / TH_LO - 2.148003) < 1e-5
    assert abs(7.0 / 3.30 - 2.121212) < 1e-5
    assert abs(7.0 / 3.31 - 2.114804) < 1e-5
    # any point with x<theta has strict complement surplus xy>7, y>theta(C7bar)
    assert all(r['y_min'] > TH_BAR for r in win[:-1])

    # ---- landmark gaps ----
    out['theta_w'] = THETA_W
    out['theta_w_sq'] = THETA_W_SQ
    out['theta_w_gap_to_lower'] = THETA_W - TH_LO
    out['affine_mixed_lm'] = AFFINE_MIXED_LM
    out['affine_gap_to_theta'] = TH - AFFINE_MIXED_LM
    out['affine_gap_to_lower'] = AFFINE_MIXED_LM - TH_LO
    out['theta4'] = TH ** 4
    out['theta3'] = TH ** 3
    out['theta2'] = TH ** 2
    out['seven_pow_3_5'] = 7.0 ** 0.6
    out['gap_if_theta_le_330'] = TH - 3.30
    assert abs(THETA_W - TH_LO - 6.9474e-5) < 1e-8
    assert abs(TH ** 4 - 121.152193) < 1e-5
    assert abs(7.0 ** 0.6 - 3.214096) < 1e-5
    assert abs(TH - 3.30 - 0.017667) < 1e-5

    out['witness'] = {
        'TN4_valid_lower': 121.130202, 'TN4_scs_heuristic': 121.234920,
        'TN4_theta4_threshold': TH ** 4, 'ILas2_n3_bracket': [33, 34],
        'alpha_u_lowe_K6_bracket': [367, 370], 'O_C7_open': 'O(C7)<theta unknown',
    }

    with open(os.path.join(HERE, 'value_suspects.json'), 'w') as f:
        json.dump(out, f, indent=1, sort_keys=True)
    print('theta =', repr(TH))
    print('conjugates =', conj)
    print('theta_w(P*)^(1/5) =', repr(THETA_W), ' gap to Theta_lo =', THETA_W - TH_LO)
    print('affine mixed-LM value =', AFFINE_MIXED_LM, ' gap to theta =', TH - AFFINE_MIXED_LM)
    print('theta^4 =', TH ** 4, ' theta^3 =', TH ** 3)
    print('7^(3/5) =', 7.0 ** 0.6)
    print('all assertions passed -> value_suspects.json')
    for r in rows:
        print('d=%3d alpha=%-12d root=%.9f rho=%.6f kappa_d=%.6f' % (
            r['d'], r['alpha'], r['root'], r['rho'], r['kappa_d']))


if __name__ == '__main__':
    main()
