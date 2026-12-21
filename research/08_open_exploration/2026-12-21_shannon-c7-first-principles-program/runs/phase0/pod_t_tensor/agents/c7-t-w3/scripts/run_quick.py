#!/usr/bin/env python3
"""Fast reproducible capture of w3's key certified numbers (all exact bounds)."""
import sys, os, json, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from pathlib import Path
import numpy as np
import w3_lib as L

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "outputs"
t0 = time.time()
out = {}

def rec(lo, hi):
    return {"lo": float(lo), "hi": float(hi)}

# exact ranks
Tcl = L.all_ones_clique(); Tco = L.cover_clique(); Tp3 = L.all_ones_p3()
out["exact_ranks_Q"] = {
 "T_clique": L.flattening_ranks(Tcl),
 "T_cover": L.flattening_ranks(Tco),
 "T_P3_all_ones": L.flattening_ranks(Tp3),
}
print("exact ranks", out["exact_ranks_Q"], flush=True)

th = [Fraction(1,3)]*3
# T_cover identity von Neumann entropy certified
r = L.certified_F_bounds_full(Tco, th)
out["T_cover"] = {"ranks": r["ranks"], "F_identity_lower": rec(*r["F_lower"]),
                  "F_upper_flattening": rec(*r["F_upper"]),
                  "entropy_nats": [[float(a), float(b)] for a,b in r["entropy_nats"]],
                  "exact_F_all_theta": 4.0,
                  "exact_reason": "direct sum of 4 rank-1 tensors; semiring spectral point additive on direct sum =4"}
print("cover", out["T_cover"]["F_identity_lower"], flush=True)

# T_clique refined via saved rational GL
gl = json.loads((OUT/"clique_GL_q1000.json").read_text())
den = gl["denominator"]
gs = [[[Fraction(x, den) for x in row] for row in M] for M in gl["matrices"]]
S_gl = L.apply_local_GL(Tcl, gs)
pur_gl = L.purity_bounds_S(S_gl)
plo, phi = L.certified_F_lower_from_purities(th, [x[0] for x in pur_gl])
out["T_clique"] = {"ranks": L.flattening_ranks(Tcl),
                   "F_GL_refined_purity_lower": rec(plo, phi),
                   "purities_GL": [float(x[0]) for x in pur_gl],
                   "F_upper_flattening": rec(*L.power_product_bounds([7,7,7], th)[:2]),
                   "exact_reason": "upper =7 from exact flattening ranks [7,7,7]; lower from exact rational purity bound H(rho)>=H_2(rho)=-log_2 Tr(rho^2), certified by rational log intervals, on rational GL transform outputs/clique_GL_q1000.json"}
# identity von Neumann entropy certified (cover-like fast: integer matrix charpoly)
r2 = L.certified_F_bounds_full(Tcl, th)
out["T_clique"]["F_identity_lower"] = rec(*r2["F_lower"])
out["T_clique"]["identity_entropy_nats"] = [[float(a), float(b)] for a,b in r2["entropy_nats"]]
print("clique", out["T_clique"]["F_GL_refined_purity_lower"], flush=True)

# fixed-basis support entropy counterexample on T_cover
rho, m = L.support_functional_rho(L.T_to_numpy(Tco), theta=None)
lo, hi = L.support_lower_rational(Tco)
out["support_counterexample_T_cover"] = {"support_size": m, "rho_sym_numeric": rho,
    "rho_sym_uniform_certified_lower": rec(lo, hi), "F_theta_exact": 4.0}
print("rho cover", rho, flush=True)

# C5 calibration quick
A5 = np.zeros((5,5), bool)
for i in range(5):
    A5[i,i] = True; A5[i,(i+1)%5]=True; A5[i,(i-1)%5]=True
Tc5 = [[[Fraction(int(A5[u,a] and A5[u,b] and A5[a,b])) for b in range(5)] for a in range(5)] for u in range(5)]
r5 = []
for mode in range(3):
    rows=[]
    if mode==0:
        for u in range(5): rows.append([Tc5[u][a][b] for a in range(5) for b in range(5)])
    elif mode==1:
        for a in range(5): rows.append([Tc5[u][a][b] for u in range(5) for b in range(5)])
    else:
        for b in range(5): rows.append([Tc5[u][a][b] for u in range(5) for a in range(5)])
    r5.append(L.frac_rank(rows))
# purity based certified lower for C5 clique
pur = L.purity_bounds_S(Tc5)
plo, phi = L.certified_F_lower_from_purities(th, [x[0] for x in pur])
out["C5_clique"] = {"ranks": r5, "purity_lower_certified": rec(plo, phi)}
print("C5", r5, flush=True)

out["elapsed_s"] = round(time.time()-t0, 2)
with open(OUT/"quick_results.json", "w") as f:
    json.dump(out, f, indent=1)
print("WROTE quick_results.json elapsed", out["elapsed_s"])
