#!/usr/bin/env python3
"""Phase 4 w1: focused general (84-var, non-symmetric) numeric search for
O34_allones F567. Reports residual and numeric maps-only Jacobian rank per
seed/restart. Diagnostics only; NO claim of exact solution unless an exact
rational/Fraction-interval certificate is produced.
"""
import sys, os, json, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from scipy.optimize import least_squares
import search_general_o34 as S
T = S.build_T('567')
recs = []
base = int(sys.argv[1]) if len(sys.argv) > 1 else 100
nr = int(sys.argv[2]) if len(sys.argv) > 2 else 12
for seed in range(base, base + nr):
    rng = np.random.default_rng(seed)
    x0 = rng.normal(scale=1.0, size=84)
    t0 = time.time()
    sol = least_squares(S.residual, x0, args=(T,), method='trf', max_nfev=160,
                        ftol=1e-13, xtol=1e-13, gtol=1e-13)
    res = float(np.linalg.norm(sol.fun))
    rec = {'seed': seed, 'residual': res, 'seconds': time.time() - t0}
    if res < 1e-9:
        sv = np.linalg.svd(sol.jac, compute_uv=False)
        rec['numeric_rank'] = int(np.sum(sv > 1e-7 * sv[0]))
        rec['sv_tail'] = [float(x) for x in sv[-6:]]
        rec['x'] = [float(v) for v in sol.x]
    recs.append(rec)
    print(rec, flush=True)
with open(os.path.join(HERE, '..', 'outputs', 'f567_general_second_batch.json'), 'w') as fh:
    json.dump(recs, fh)
