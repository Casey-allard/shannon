#!/usr/bin/env python3
"""Gain-budget necessary condition for multi-coset/rank>=2 maps and p* summary."""
import json
from decimal import Decimal, getcontext
import numpy as np
import lib99 as P
OUT=P.OUT; getcontext().prec=80
ex=json.loads((OUT/"04_exact_decimal.json").read_text())
d21=Decimal(ex["delta21"]); pstar=Decimal(ex["pstar63"]); R0=Decimal(ex["R_scalar"][0]); Rmin=Decimal(ex["R_scalar"][1])
# full n21 spectrum floats to get high-coset minimum outside {0,±t*}
R21=P.R21_array(); t21=P.L.TSTAR["n21"]
span=[P.code_of_vec((c*t21)%7) for c in range(7)]
mask=np.ones(len(R21),dtype=bool); mask[span]=False
Rhigh=float(R21[mask].min()); lossmin=float(Rhigh-float(R21[0]))
c21=Decimal(str(lossmin))
# n63 other-coset lower bound: R21(tD)+2*R21min - R63_0 for tD outside {0,±t*},
# and scalar ±2,±3 losses from 04 grid (R63(q,0,0)-R63_0)
R63_0=Decimal(ex["R63_0"]); R63min=Decimal(ex["R63_min"])
ws=json.loads((OUT/"05_general_search.json").read_text())
R63s=[Decimal(str(x)) for x in ws["R63_scalar"]]
scalar_other_loss=min((R63s[q]-R63s[0] for q in (2,3,4,5)), default=Decimal('999'))
# outside span tD bound: R0+lossmin+2*Rmin - R63_0
out_loss=Decimal(ex["R_scalar"][0])+c21+Decimal(ex["R_scalar"][1])+Decimal(ex["R_scalar"][1])-R63s[0]
c63=min(scalar_other_loss,out_loss)
def bmax(c): return d21*(Decimal(1)-pstar)/(d21+c)
B21=bmax(c21); B63=bmax(c63)
hmax=max(ws["exhaustive"][k]["hyper"][0] for k in ("2","3","4"))
outmin=1.0-hmax
rec=dict(delta21=str(d21),pstar=str(pstar),R63_0=str(R63_0),R63_min=str(R63min),
         loss_min_other21=str(c21),Rhigh=Rhigh,
         loss_min_other63_lower=str(c63),scalar_other_loss63=str(scalar_other_loss),outside_loss63=str(out_loss),
         Bmax21=str(B21),Bmax63=str(B63),
         hyper_max_zero_mass_exhaustive_support_le4=hmax,
         hyper_min_outside_mass=outmin,
         outside_mass_far_above_Bmax=bool(outmin>float(B63)*10),
         rank2_excluded_by_budget=bool(outmin>float(B21) and outmin>float(B63)),
         best_benefit21=ws["exhaustive"]["4"]["ben21"][0],baseline_benefit21=ws["baseline"]["ben21"],
         best_benefit63=ws["exhaustive"]["4"]["ben63"][0],baseline_benefit63=ws["baseline"]["ben63"],
         best_pmax21=dict(support4=ws["exhaustive"]["4"]["best_pmax21_exact"][0],
                          hill=ws["hillclimb"]["pmax21"][0],random=ws["random_dense"]["pmax21"][0]),
         best_pmax63=dict(support4=ws["exhaustive"]["4"]["best_pmax63_exact"][0],
                          hill=ws["hillclimb"]["pmax63"][0],random=ws["random_dense"]["pmax63"][0]),
         all_pmax_below_pstar=bool(max(ws["exhaustive"]["4"]["best_pmax21_exact"][0],ws["hillclimb"]["pmax21"][0],ws["random_dense"]["pmax21"][0])<float(pstar) and max(ws["exhaustive"]["4"]["best_pmax63_exact"][0],ws["hillclimb"]["pmax63"][0],ws["random_dense"]["pmax63"][0])<float(pstar)),
         d21pstar=str(d21*pstar), target63=str(Decimal(ex["gamma21"])*63),
         R63_0_minus_target63=str(R63_0-Decimal(ex["gamma21"])*63),
         exact_gamma63=ex["gamma63"],exact_gamma21=ex["gamma21"],exact_diff=ex["gamma63_minus_gamma21"],
         p_required63=ex["p_required"])
(OUT/"06_budget_summary.json").write_text(json.dumps(rec,indent=1))
print(json.dumps(rec,indent=1))
