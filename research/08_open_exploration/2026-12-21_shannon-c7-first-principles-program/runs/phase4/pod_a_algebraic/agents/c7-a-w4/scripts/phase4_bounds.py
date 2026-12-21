#!/usr/bin/env python3
"""Phase 4: consequences of the proved block-identity (pinching) lemma.

Theorem: G_p(G) >= n^p for every graph on n vertices and 0<p<=1.
For C7: G_p(C7) >= 7^p.
Proves G_p(C7) >= theta(C7) for p >= log_7(theta) ~ 0.61637.
Upper bound remains 3.5*2^p.
"""
import json
import math
import sys

OUT = sys.argv[1] if len(sys.argv) > 1 else None
THETA = 3.3176672073940954
THETA_LO = 3.2588407547461085
pstar = math.log(THETA) / math.log(7.0)
print(f"theta={THETA}, log_7(theta)={pstar:.10f}")
rows = []
for p in [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, pstar,
          0.65, 0.7, 0.8, 0.9, 0.95, 1.0]:
    lower_new = 7.0 ** p
    lower_old = THETA_LO
    lower = max(lower_new, lower_old)
    upper = 3.5 * 2.0 ** p
    closed = lower >= THETA - 1e-12
    rows.append(dict(p=p, lower_pinching=lower_new, lower_theta_lo=lower_old,
                     lower_best=lower, upper_clique=upper, above_theta=closed))
    print(f"p={p:<9.6f}: lower max(7^p,Theta_lo)={lower:.6f}, upper={upper:.6f}, "
          f"G_p>=theta? {closed}")
out = dict(theta=THETA, theta_lower=THETA_LO, p_star=pstar, rows=rows,
           statement="G_p(C7)>=7^p for all 0<p<=1 (proved); hence G_p(C7)>=theta(C7) for p>=log_7(theta).")
if OUT:
    with open(OUT, "w") as f:
        json.dump(out, f, indent=1)
print("DONE")
