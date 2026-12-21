#!/usr/bin/env python3
"""Phase 14 (c7-e-w3): analytic bound fragments and per-coordinate obstruction.

Reads outputs/01_sequential_phi.json, reports:
  * R_phi, R2=sum E[-ln C_i]-target, R1=sum E[1-C_i]-target; min c/c2 over pilot;
  * tensor scaling identities (HxH etc);
  * phi(C) enumeration vs -ln C and 1-C on grid C;
  * per-coordinate obstruction: q_i supported on <=3 symbols with diagonal mass
    1-p and adjacent total p has C <= 1-2p+2p^2, so
      phi(C_i) >= -ln C_i >= -ln(1-2p+2p^2)=:g(p).
    Compare g(p) with p ln(1/s). For s=u1 (.554958) and .6, g(p)<p ln(1/s)
    for p above threshold p*(s) close to 1 (deterministic adjacent prefixes
    have p=1,C=1,phi=0 but energy cost ln(1/s)>0). Example H n3 i=1,2 are
    deterministic conditionals with C=1,Eadj=.25475; their energy contributions
    are not paid per-coordinate but by i=0 entropy.
Outputs outputs/02_theory_bounds.json.
"""
import json
import math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)

with open(OUT / "01_sequential_phi.json") as f:
    dat = json.load(f)
rows = dat["cases"]

outrows = []
for r in rows:
    R1 = sum(1.0 - x["E_C"] for x in r["rows"]) - r["target"]
    outrows.append(dict(name=r["name"], n=r["n"], Rphi=r["Rphi"], c=r["c"],
                        EneglnC=r["EneglnC"], R2=r["R2"], c2=r["c2"],
                        R1=R1, c1=R1 / r["n"], loss=r["loss"]))

min_c = min(outrows, key=lambda z: z["c"])
min_c2 = min(outrows, key=lambda z: z["c2"])
min_c1 = min(outrows, key=lambda z: z["c1"])

# phi grid
def phi7(C):
    C = min(1.0, max(1.0 / 7.0, float(C)))
    best = float("inf")
    for m in range(1, 8):
        if abs(C - 1.0 / m) < 1e-12:
            best = min(best, math.log(m))
        if m == 1:
            continue
        for k in range(1, m):
            p = k / m
            var = C / m - 1.0 / (m * m)
            if var < -1e-14:
                continue
            var = max(0.0, var)
            d = math.sqrt(var / (p * (1.0 - p)))
            b = 1.0 / m + (1.0 - p) * d
            a = 1.0 / m - p * d
            if a < -1e-12 or b < -1e-12:
                continue
            H = -(k * b * math.log(b) if b > 0 else 0.0)
            if a > 0:
                H += -((m - k) * a * math.log(a))
            best = min(best, H)
    return best

grid = []
for C in [1 / 7, .2, .3, .363, .5, .588, .7, .8, .9, 1.0]:
    ph = phi7(C)
    grid.append(dict(C=C, phi=ph, neglnC=-math.log(C), one_minus_C=1 - C,
                     phi_ge_neglnC=bool(ph >= -math.log(C) - 1e-12),
                     phi_ge_1mC=bool(ph >= 1 - C - 1e-12)))

# per-coordinate threshold p*(s): g(p) = p ln(1/s), g(p)=-ln(1-2p+2p^2)
thresholds = {}
for s in [U1, 0.6]:
    target_coeff = math.log(1.0 / s)
    ps = np.linspace(0, 1, 10001)
    g = -np.log(1 - 2 * ps + 2 * ps * ps)
    diff = g - ps * target_coeff
    # last root before p=1 (diff positive near 0, negative near 1)
    idx = np.where(diff < 0)[0]
    pstar = float(ps[idx[0]]) if len(idx) else None
    thresholds[str(s)] = dict(s=s, ln_inv_s=target_coeff, p_star=pstar,
                              g_at_pstar=float(-math.log(1 - 2 * pstar + 2 * pstar ** 2)) if pstar else None,
                              g_at_1=0.0, rhs_at_1=target_coeff)
# H sequential values from dat
Hcase = [r for r in rows if r["name"] == "H_n3"][0]
obstruction = dict(per_coord_g="g(p)=-ln(1-2p+2p^2) where p=1-d_i is adjacent conditional mass; phi(C_i)>=-ln C_i>=g(p) because C_i<=1-2p+2p^2",
                   thresholds=thresholds,
                   H_i1_i2=[r for r in Hcase["rows"] if r["i"] in (1, 2)],
                   note="H i=1,2 conditionals are deterministic (C=1,E_H=0,E_phi=0) while E_adj=.254749; energy cost is paid by i=0 (Ephi=.602528 vs target per coord .150012). Any per-coordinate inequality phi(C_i)>=p_i ln1/s fails at p=1; cross-coordinate/prefix structure is required.")

out = dict(rows=outrows, min_c=min_c, min_c2=min_c2, min_c1=min_c1,
           phi_grid=grid, per_coordinate_obstruction=obstruction,
           tensor_scaling=dat["tensor_scaling"],
           best_uniform_constant_upper_caps=dict(c_phi=min_c["c"], c_R2=min_c2["c2"], c_R1=min_c1["c1"]))
with open(OUT / "02_theory_bounds.json", "w") as f:
    json.dump(out, f, indent=1)

print("min c_phi", min_c["c"], "at", min_c["name"], "min c2", min_c2["c2"], "at", min_c2["name"], "min c1", min_c1["c1"], "at", min_c1["name"])
print("thresholds", thresholds)
for g in grid:
    print("C %.3f phi %.5f -lnC %.5f 1-C %.5f" % (g["C"], g["phi"], g["neglnC"], g["one_minus_C"]))
print("H i1/i2", obstruction["H_i1_i2"])
