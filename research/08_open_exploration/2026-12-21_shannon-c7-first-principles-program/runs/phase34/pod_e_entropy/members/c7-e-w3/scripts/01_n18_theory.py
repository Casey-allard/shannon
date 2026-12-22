#!/usr/bin/env python3
"""Phase 34 (c7-e-w3): n18 6D hitting theory, PG(5,7) counts, direct-sum table, H-L, corrections."""
import json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
HL18=12*ln*7 if False else 12*math.log(7)-18*math.log(theta)
HL15=10*math.log(7)-15*math.log(theta)
HL12=8*math.log(7)-12*math.log(theta)
HL9=6*math.log(7)-9*math.log(theta)
HL6=4*math.log(7)-6*math.log(theta)
K6=dict(R2=.190253473026168,Rphi=.328820050559286,RJ=.105648766899412,Rfull=-.065347000818146,Ea=2.01228718898936)
Ks=dict(R2=.0307471079749511,Rphi=.328194578472768,RJ=-.0203981199596945,Rfull=.0481711110785468,Ea=1.77039155760588)
line=dict(R2=.0812512110886575,Rphi=.15249066,RJ=.0812512110886575,Rfull=.0812512110886575,Ea=.7642479631112)
n9sh=dict(R2=.00629075876710283,Rphi=.516431574789006,RJ=-.0208225700997304,Rfull=.00317578486879433,Ea=2.80124395554572)
n12R2=dict(R2=.043910864451,Rphi=.654844100,RJ=.005354764,Rfull=.096342222)
n12Rphi=dict(R2=.348599872,Rphi=.573899143626,RJ=.272202479,Rfull=-.047301849)
# n6 best-R2 orbit Rphi corrected from phase30 synthesis: Rphi15best=.843853625, n9sh .516431574789 => n6bestRphi=.327422050
n6best=dict(R2=.0219554322,Rphi=.843853625-.516431574789,RJ=None,Rfull=None)
n15best=dict(R2=.028246190993,Rphi=.843853625,RJ=-.018145188,Rfull=.051346896)
def add(*ds):
    keys=set().union(*[set(d) for d in ds]); out={}
    for k in keys:
        if all(k in d and d[k] is not None for d in ds): out[k]=sum(d[k] for d in ds)
    return out
direct={
 "n9best+n9best":add(n9sh,n9sh),
 "K6+K6+K6":add(K6,K6,K6),
 "K*+K*+K*":add(Ks,Ks,Ks),
 "K6+K6+K*":add(K6,K6,Ks),
 "K6+K*+K*":add(K6,Ks,Ks),
 "n6+n12bestR2":add(K6,n12R2),
 "n6+n12bestRphi":add(K6,n12Rphi),
 "n15bestR2+line":add(n15best,line),
 "n9best+K6+line":add(n9sh,K6,line),
}
for nm,r in direct.items():
    if r is None: continue
    print("%-22s R2 %.9f Rphi %.9f RJ %s Rfull %s Ea %s"%(nm,r.get("R2",0),r.get("Rphi",0),("%.9f"%r["RJ"]) if "RJ" in r else "NA",("%.9f"%r["Rfull"]) if "Rfull" in r else "NA",("%.6f"%r["Ea"]) if "Ea" in r else "NA"))
print("PG(5,7) points",(7**6-1)//6,"vectors",7**6-1,"Kperp n18",7**12,"HL18",HL18,"HL9",HL9,"HL12",HL12,"HL15",HL15)
out=dict(PG_points=(7**6-1)//6,nonzero_vectors=7**6-1,Kperp_n18=7**12,u1=u,theta=theta,
         H_L=dict(n6=HL6,n9=HL9,n12=HL12,n15=HL15,n18=HL18),direct_sums=direct,
         factors=dict(K6=K6,Kstar=Ks,line=line,n9best=n9sh,n12bestR2=n12R2,n12bestRphi=n12Rphi,n6bestR2=n6best,n15bestR2=n15best),
         known_minima=dict(n6=dict(R2=.0219554322,Rphi=.2968474043),n9=dict(R2=.00629075876710283,Rphi=.429682791149),n12=dict(R2=.043910864451,Rphi=.573899143626),n15=dict(R2=.028246190993,Rphi=.72638980658),n18_direct=dict(R2=.012581517534,Rphi=1.032863149578)),
         corrections=dict(n18_hyperplanes="For n=18, r=6: each coordinate gives two affine hyperplanes l_i=3 and l_i=4, total 36 affine hyperplanes in K, each of size 7^{5}=16807; earlier carried '18 hyperplanes' for n15 was wrong (n15 r=5: 30 hyperplanes each7^4=2401). Correct general count 2n hyperplanes each 7^{r-1} vectors.",
                          n6bestRphi_pairing="Phase30 direct table row K6bestR2+n9shear listed Rphi .813278979 using global n6 Rphi min .29684740, but that min belongs to a different n6 orbit; the specific n6 best-R2 orbit has Rphi .327422050 (from phase30 synthesis n15bestRphi .843853625 minus .516431575). Corrected K6bestR2+n9shear R2 .028246190993,Rphi .843853625. Direct sum R2 values unaffected."),
         theory=dict(covering="PG(5,7) has (7^6-1)/6=117648/6=19608 projective points and117648 nonzero vectors. Hitting K dim6 iff every point's18 coordinate values cover all3 classes F7*/{+-1}; iff K cap {0,+-1,+-2}^18={0}; iff 36 affine hyperplanes l_i=+-3 cover K\\{0} (each7^5=16807 vectors). Kperp size7^{12}=13841287201; uniform p exact P18 u1 minimizer; H-L=12ln7-18lnθ=1.7642078122.",
                     containment="For arbitrary q in Delta_{7^6}, p_q(x)=q(Kx)/|Kperp| has Fourier support K and is exact P18 u1 face minimizer; index |G/H|=7^6=117649 cosets; same Fourier/hitting proof. H acts; quotient trie analog.",
                     shears="Triangular upper-block shears preserve hitting in dim6: block filtration with diagonal hitting codes; earlier rows arbitrary into later blocks, later rows zero earlier; first nonzero block coefficient hits. Direct sums also hitting; shears/order changes can lower R2/Rphi (n9 shear .2715 direct ->.00629 optimized). No exhaustive n18 scan in this member.",
                     behavior="R2/Rphi tensor-additive on direct sums; all known direct-sum n18 values positive and >=.01258 R2. Dimension is not monotone: n9 R2 .00629076 remains lowest tested; n12 best .04391086, n15 best .02824619, n18 direct best .01258152 (2*n9); Rphi n9 min .42968279 remains lowest tested (n12 .57389914,n15 .72638981,n18 direct1.03286). Shears in n18 could in principle lower R2 toward/below .00629 or negative; no theoretical obstruction or proof; stronger coupling may increase collision variance/Jensen gap as in n9 but no evidence yet. R2 fragile, Rphi robust; no uniform lower bound; no counterexample found."))
with open(OUT/"01_n18_theory.json","w") as f:json.dump(out,f,indent=1)
