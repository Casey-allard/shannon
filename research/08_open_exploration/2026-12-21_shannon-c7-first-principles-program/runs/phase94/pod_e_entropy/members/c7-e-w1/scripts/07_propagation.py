#!/usr/bin/env python3
"""Phase 94 w1: exact Decimal propagation of the new lower n30 record."""
import json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n30_lib as L
OUT = HERE.parent / 'outputs'

def main():
    t0 = time.time()
    prec = 230
    getcontext().prec = prec
    d = json.loads((OUT / '05_decimal_new_best.json').read_text())
    R9 = Decimal(d['n9']['R_phi'])
    R21_0 = Decimal(d['components']['zero']['R_phi'])
    new30 = Decimal(d['new_best']['R_phi'])
    old30 = R9 + R21_0
    delta = old30 - new30
    D = lambda x: Decimal(x)
    # old n48/n51 records from phase93 w3 exact tokens (221 digits)
    p93 = json.loads((HERE.parents[4] / 'phase93/pod_e_entropy/members/c7-e-w3/submission.json').read_text())
    recs = p93['propagation']['records']
    old48 = D(recs['n48']['Rphi']); old51 = D(recs['n51']['Rphi'])
    new48 = old48 - delta
    new51 = old51 - delta
    R18 = old48 - old30
    # cross-checks
    chk = dict(
        old30_matches_phase93_first200=str(old30)[:200] == recs['n30']['Rphi'][:200],
        old51_equals_old30_plus_R21=abs(old51 - (old30 + R21_0)) < Decimal(10) ** (-190),
        n48_equals_n30_plus_R18=abs(old48 - (old30 + R18)) < Decimal(10) ** (-190),
        delta_positive=delta > 0,
        new30_equals_old30_minus_delta=abs(new30 - (old30 - delta)) < Decimal(10) ** (-190),
    )
    periodic = {}
    for k in (0, 1, 2):
        old = R9 + (k + 1) * R21_0
        periodic['n30+k*n21_k=%d' % k] = dict(n=30 + 21 * k, old_Rphi=str(old), new_Rphi=str(old - delta))
    out = dict(prec=prec, delta=str(delta), old_n30=str(old30), new_n30=str(new30),
               R21_zero=str(R21_0), R9=str(R9), R18_from_n48=str(R18),
               old_n48=str(old48), new_n48=str(new48),
               old_n51=str(old51), new_n51=str(new51),
               R2_new=d['new_best']['R2'], R_J_new=d['new_best']['R_J'], R_full_new=d['new_best']['R_full'],
               periodic_B=periodic, checks=chk, all_checks_ok=all(chk.values()),
               formulas=dict(
                   n30='new R30 = R9 + p0*R21(0) + p+*R21(+t*) + p-*R21(-t*)',
                   n51='R51_old - delta; R51_new = R51_old - delta = R30_new + R21(0)',
                   n48='R48_old - delta; R48_new = R48_old - delta = R30_new + R18',
                   periodic='R(30+k*21)_new = R(30+k*21)_old - delta for all k>=0',
               ),
               affected_n30_compositions='every product code with an n30 factor lowers by delta; current n30 records: n30 (this), n51=n30+n21, n48=n30+n18; n57,n60 unchanged (best known forms do not contain n30)',
               elapsed=round(time.time() - t0, 2))
    with open(OUT / '07_propagation.json', 'w') as f:
        json.dump(out, f, indent=1)
    print('DELTA =', str(delta))
    print('NEW n30 =', str(new30)[:220])
    print('NEW n51 =', str(new51)[:220])
    print('NEW n48 =', str(new48)[:220])
    print('checks', chk)
if __name__ == '__main__':
    main()
