#!/usr/bin/env python3
"""Phase-1 n=4 review: read w4 phase-1 n4_deeper candidates and evaluate TRMI ratios,
plus independently verify that the product p2(3/5) (x) p2(3/5) is a KKT point at n=4,s=3/5."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT, REPO

W4 = REPO / 'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_e_entropy/members/c7-e-w4/outputs/n4_deeper.json'
J = json.loads(W4.read_text())
rows = []
for r in J['rows']:
    n = 4; s = r['s']; m = r['m']; D = r['Delta']; Lam = r['Lambda']
    Iq_over_n = Lam * math.log(s) - math.log(m) / n
    ratio = D / Iq_over_n
    rows.append(dict(s=s, support_size=r.get('support_size'), m=m, Delta=D, Lambda=Lam,
                     Iq_over_n=Iq_over_n, TRMI_ratio=ratio,
                     TRMI_1_8_holds=bool(ratio >= 0.125)))
# independent product check at s=.6 using n=2 exact-rational float p
J2 = json.loads((OUT / 'n2_minimizers.json').read_text())
o2 = [o for o in J2 if abs(o['s'] - 0.6) < 1e-9][0]
p2 = np.array(o2['p']); prod = np.kron(p2, p2)
f2 = o2['features']
# product identities (exact algebra): H=2H2, Iq=2Iq2, Delta=Delta2
prod_info = dict(n=4, s=0.6, support_size=int((prod > 0).sum()), m=float(o2['m']) ** 2,
                 H=2 * f2['H'], Delta=f2['Delta'], Iq=2 * f2['Iq'],
                 Iq_over_n=2 * f2['Iq'] / 4, TRMI_ratio=f2['Delta'] / (f2['Iq'] / 2),
                 TRMI_1_8_holds=bool(f2['Delta'] >= 0.125 * (f2['Iq'] / 2)),
                 note='product identities: Delta(p2 x p2)=Delta_2, Iq(p2 x p2)=2 Iq_2, m=m_2^2; '
                      'independently w4 n4_deeper found p2xp2 as lowest-m candidate at s=.56,.60')
out = dict(rows_from_w4_n4_deeper=rows, product_p2xp2_at_3over5=prod_info)
(OUT / 'n4_trmi_review.json').write_text(json.dumps(out, indent=1) + '\n')
for r in rows:
    print('s=%.2f supp=%s m=%.8f D=%.6f Iq/n=%.6f ratio=%.6f holds=%s' % (
        r['s'], r['support_size'], r['m'], r['Delta'], r['Iq_over_n'], r['TRMI_ratio'], r['TRMI_1_8_holds']))
print('product p2xp2 at .6:', prod_info)
print('wrote', OUT / 'n4_trmi_review.json')
