#!/usr/bin/env python3
"""Phase 36 (c7-e-w3): n21 7D hitting theory, PG(6,7) counts, direct-sum dim7 values, H-L."""
import json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u)
HL21=14*math.log(7)-21*math.log(theta)
HL9=6*math.log(7)-9*math.log(theta)
# factors
K6=dict(R2=.190253473026168,Rphi=.328820050559286)
Ks=dict(R2=.0307471079749511,Rphi=.328194578472768)
line=dict(R2=.0812512110886575,Rphi=.15249066)
n9=dict(R2=.00629075876710283,Rphi=.516431574789006)
n9phi=dict(R2=.26145148765148,Rphi=.429682791149131)
n12=dict(R2=.043910864451,Rphi=.654844100)
n12phi=dict(R2=.348599872,Rphi=.573899143626)
n6minR2=dict(R2=.0219554322,Rphi=.327422050)
n15minR2=dict(R2=.028246190993,Rphi=.843853625)
n18R2=dict(R2=.012581517534,Rphi=1.032863149578)
n18Rphi=dict(R2=.364658131,Rphi=.909595504277)
def add(*ds):
 out={}
 for k in ["R2","Rphi"]:
  out[k]=sum(d[k] for d in ds)
 return out
direct={
 "n9best+n9best+line":add(n9,n9,line),
 "n9best+2*n6R2min":add(n9,n6minR2,n6minR2),
 "n12KstarKstar+n9best":add(n12,n9),
 "Kstar^3+line":add(Ks,Ks,Ks,line),
 "K6^3+line":add(K6,K6,K6,line),
 "n18R2min+line":add(n18R2,line),
 "n18Rphimin+line":add(n18Rphi,line),
 "n15bestR2+n6R2min":add(n15minR2,n6minR2),
 "n9Rphimin+2*n6R2min":add(n9phi,n6minR2,n6minR2),
 "n12bestRphi+n6R2min+2*line":add(n12phi,n6minR2,line,line),
}
for nm,r in direct.items():
 print("%-28s R2 %.9f Rphi %.9f"%(nm,r["R2"],r["Rphi"]))
out=dict(PG_points=(7**7-1)//6,nonzero_vectors=7**7-1,Kperp_n21=7**14,u1=u,theta=theta,H_L=dict(n9=HL9,n21=HL21),direct_sums=direct,
         known_minima=dict(n6=dict(R2=.0219554322,Rphi=.2968474043),n9=dict(R2=.00629075876710283,Rphi=.429682791149131),n12=dict(R2=.043910864451,Rphi=.573899143626),n15=dict(R2=.028246190993,Rphi=.72638980658),n18=dict(R2=.012581517534,Rphi=.909595504277),n21_direct=dict(R2=min(r["R2"] for r in direct.values()),Rphi=min(r["Rphi"] for r in direct.values()))),
         theory=dict(covering="PG(6,7) has (7^7-1)/6=823542/6=137257 projective points and823542 nonzero vectors. Hitting K dim7 iff every point's21 coordinate values cover all3 classes F7*/{+-1}; iff K cap {0,+-1,+-2}^21={0}; iff 42 affine hyperplanes l_i=+-3 (2n=42) cover K\\{0} (each7^6=117649 vectors). Kperp size7^{14}=678223072849; uniform p exact P21 u1 minimizer; H-L=14ln7-21lnθ=2.058242447592.",
                     direct_sums="R2/Rphi additive; all known dim7 direct sums positive; min R2=.050201623 at n9best+2*n6R2min = n12K*K*+n9best; Rphi min about1.062086164 at n18Rphimin+line (n6bestR2+n9Rphimin+line^2). All >> n9 minima .006290758767/.429682791149. Direct sums cannot beat smallest positive factor.",
                     shears="Triangular upper-block shears preserve hitting in dim7; optimized shears can lower R2 (n9 direct .111998+ -> .006290759) but n21 general scan not done in this member; no theoretical obstruction to drop/negative known.",
                     behavior="Dimension minima: n6 .021955/.296847; n9 .00629076/.42968279; n12 .04391086/.57389914; n15 .02824619/.72638981; n18 .01258152/.90959550; n21 direct .05020162/1.062086. Non-monotone; n9 still lowest tested both. R2 fragile, Rphi robust; shears could lower but no evidence/proof/obstruction; no counterexample."))
with open(OUT/"01_n21_theory.json","w") as f:json.dump(out,f,indent=1)
