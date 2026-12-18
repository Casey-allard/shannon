"""12_r2_fusion_passband_exactsize.py -- H22-006 x H22-003 fusion first test."""
import json, math, os, sys
import numpy as np
from scipy.optimize import linprog
import importlib.util

GF = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier"
TLB = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond"
sys.path.insert(0, GF); sys.path.insert(0, TLB)
spec = importlib.util.spec_from_file_location("gftlp", os.path.join(GF, "w1_bck_type_lp.py"))
gftlp = importlib.util.module_from_spec(spec); spec.loader.exec_module(gftlp)
spec2 = importlib.util.spec_from_file_location("tlba05", os.path.join(TLB, "a05_grid_idem_cs.py"))
tlba05 = importlib.util.module_from_spec(spec2); spec2.loader.exec_module(tlba05)

THETA = 3.3176672073940954
ALPHA = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367}

out = {}
for d in [1, 2, 3, 4, 5]:
    DD = tlba05.data(d)
    ty = DD["ty"]; N = DD["N"]; phi = DD["phi"]; i0 = DD["i0"]; em = DD["em"]
    n = DD["n"]
    m3 = np.array([t[3] for t in ty])
    pb = (m3 == 0)
    c = (N[pb][:, None] * phi[pb]).sum(0) / 7.0 ** d
    Drows = np.array([m for m in range(n) if m != i0], dtype=int)
    A_ub = -phi[Drows]; b_ub = np.zeros(len(Drows))
    E = np.vstack([np.eye(n)[i0][None, :], np.ones((1, n))])
    b_eq = np.array([1.0, float(ALPHA[d])])
    bounds = [(0.0, 0.0) if em[i] else (0.0, None) for i in range(n)]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b_eq, bounds=bounds, method="highs")
    Pmin = float(res.fun); thr = (THETA / 7.0) ** d
    print("d=%d fixed-M LP min P_pass=%.6g thr=%.6g ratio=%.6f status=%d" % (d, Pmin, thr, Pmin/thr, res.status), flush=True)
    P = 1.0 - Pmin
    M0 = gftlp.max_fhat0(d, 0.0, Q=7)[0]
    thetad = THETA ** d
    best = (thetad, 0.0)
    for ep in [0, 1e-6, 1e-5, 1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3, 1.0]:
        Me = M0 if ep == 0 else gftlp.max_fhat0(d, ep, Q=7)[0]
        V = 7.0 ** d * (1 + ep * P) / Me
        if V < best[0]: best = (V, ep)
    print("   BCK w/ P=1-Pmin: best V=%.6f ratio=%.6f eps=%g" % (best[0], best[0]/thetad, best[1]), flush=True)
    out[str(d)] = {"Pmin": Pmin, "ratio_to_threshold": Pmin/thr, "best_V": best[0],
                   "best_V_ratio": best[0]/thetad, "best_eps": best[1]}
json.dump(out, open("r2_fusion_passband_exactsize.json", "w"), indent=1)
print("saved")
