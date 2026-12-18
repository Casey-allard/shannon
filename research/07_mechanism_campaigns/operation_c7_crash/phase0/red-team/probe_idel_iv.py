#!/usr/bin/env python3
"""Red-team probe: is the IDel constraint Sigma_d N(d) = M^2 a consequence of
translation-invariant level-2 Lasserre feasibility?  Test on the n=2 Las_2 optimum."""
import sys, json, math
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts")
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine

eng = C7FFTWedderburnEngine(2)
print("n_vars", eng.n_vars, "k counts", {k:int(np.sum(eng.k_of_orb==k)) for k in range(1,5)}, flush=True)

sol = eng.solve_admm(signed=False, max_iters=1500, rho_init=5.0, tol=1e-9, log_every=500)
y = np.asarray(sol["y"], dtype=float)
print("p_obj", sol["p_obj_raw"], "y0", y[0], "N*y0", eng.N*y[0], flush=True)

N = eng.N
coords = eng.coords
nonedge = []
for i in range(N):
    d = [int(x) for x in coords[i]]
    if any(min(x, 7-x) >= 2 for x in d):
        nonedge.append(i)

keys = [((2 << 48) | int(eng.v_bn_min[i])) for i in nonedge]
ukeys = np.array(sorted(set(keys)), dtype=np.uint64)
print("n distinct k2 keys", len(ukeys), "n_vars k2", int(np.sum(eng.k_of_orb==2)), flush=True)
print("k_of_orb first 5", eng.k_of_orb[:5], "boundary", eng.k_of_orb[1+len(ukeys)-2:1+len(ukeys)+2], flush=True)

sum_y = float(y[0])
for i in nonedge:
    k = (2 << 48) | int(eng.v_bn_min[i])
    idx = 1 + int(np.searchsorted(ukeys, k))
    sum_y += float(y[idx])
M = N*y[0]
EX2 = N*sum_y
print("M =", M, "E[X^2] =", EX2, "M^2 =", M*M, "ratio", EX2/(M*M), flush=True)
print("E[X^2]-M^2 =", EX2-M*M, flush=True)

out = {"M":float(M), "EX2":float(EX2), "M2":float(M*M), "ratio": float(EX2/(M*M)), "p_obj": float(sol["p_obj_raw"])}
json.dump(out, open("/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase0/red-team/probe_idel_iv.json","w"), indent=1)
np.save("/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase0/red-team/y_n2_las2pos.npy", y)
print("saved")
