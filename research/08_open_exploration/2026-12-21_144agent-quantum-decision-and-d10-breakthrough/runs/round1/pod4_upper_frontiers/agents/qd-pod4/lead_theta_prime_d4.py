#!/usr/bin/env python3
"""Lead qd-pod4: theta / theta' LP on C7^4 (2401 vertices, translation-reduced 1160 vars)."""
import sys, json, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lead_theta_prime_fast as L

out = []
for nonneg in (False, True):
    try:
        r = L.solve(7, 4, nonneg, save=True)
    except Exception as e:
        r = {"n": 7, "d": 4, "nonneg": nonneg, "status": "EXC", "error": repr(e)}
        print(json.dumps(r), flush=True)
    out.append(r)
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lead_theta_prime_d4_output.json'), 'w') as fh:
    json.dump(out, fh, indent=2)
