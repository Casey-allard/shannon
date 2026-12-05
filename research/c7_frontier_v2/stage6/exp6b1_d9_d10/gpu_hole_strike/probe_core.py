#!/usr/bin/env python3
"""Probe the free region H = Z_7^5 \\ N[J] for a given core J (file of ids)."""
import os, sys, json
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(__file__))
from c7lib import *
from hole_theta import lovasz_theta, alpha_cpsat, log
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix

J = load_ids(sys.argv[1])
assert is_indep(J)
H = hole_region(J)
A = adj_matrix(H)
nc, lab = connected_components(csr_matrix(A & ~np.eye(len(H), dtype=bool)), directed=False)
comps = []
for c in range(nc):
    idx = np.where(lab == c)[0]
    Hc = H[idx]; Ac = A[np.ix_(idx, idx)]
    a, aub, st = alpha_cpsat(Hc, Ac)
    th = lovasz_theta(Ac) if len(idx) > 1 else 1.0
    comps.append(dict(n=len(idx), alpha=a, theta=round(th, 5)))
comps.sort(key=lambda r: -r["n"])
a_tot = sum(c["alpha"] for c in comps); th_tot = sum(c["theta"] for c in comps)
log(json.dumps(dict(core=sys.argv[1], m=len(J), H=len(H), ncomp=nc, alpha=a_tot, theta=th_tot,
                    theta_gain=th_tot ** 2 - a_tot ** 2, comps=comps[:12])))
