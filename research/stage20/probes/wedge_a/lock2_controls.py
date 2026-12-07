"""Lock-2 control (formal-verifier-20 #383): bootstrap leakage ratio L_aa on NON-independent controls of the
same density as the records (uniform random sets, d=3..5), plus the energy-identity violation showing
edge-freeness is what the energy identity uses.  Output: out/lock2_controls.json"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from wa_common import graph_data, spectral_diagnostics

HERE = os.path.dirname(os.path.abspath(__file__))
G = graph_data('C7')
rng = np.random.default_rng(7)
res = []
for d, M in ((3, 33), (4, 108), (5, 367)):
    for t in range(3):
        g = np.zeros(7 ** d)
        g[rng.choice(7 ** d, M, replace=False)] = 1
        g = g.reshape((7,) * d)
        o = spectral_diagnostics(g, G, d)
        o.update(label=f'random_M{M}_t{t}', d=d)
        res.append(o)
        print(o['label'], 'd', d, 'L_aa=%.4f L_ab=%.4f frac_Omega=%.4f energy=%.4g energy_if_IS=%.4g' % (
            o['L_aa'], o['L_ab'], o['frac_Omega'], o['energy'], o['energy_pred']))
json.dump(res, open(os.path.join(HERE, 'out', 'lock2_controls.json'), 'w'), indent=1)
