#!/usr/bin/env python3
"""Phase 30 (c7-e-w3): 5D hitting K<=F7^15 covering counts, direct-sum n15 values, H-L, shear mechanism notes."""
import json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
H6=math.log(2401); L6=6*ln*theta if False else 6*math.log(theta); HL6=H6-L6
H9=6*math.log(7); L9=9*math.log(theta); HL9=H9-L9
H12=8*math.log(7); L12=12*math.log(theta); HL12=H12-L12
H15=10*math.log(7); L15=15*math.log(theta); HL15=H15-L15
# known factor values
K6=dict(R2=.190253473026168,Rphi=.328820050559286,RJ=.105648766899412,Rfull=-.065347000818146,Ea=2.01228718898936)
Ks=dict(R2=.0307471079749511,Rphi=.328194578472768,RJ=-.0203981199596945,Rfull=.0481711110785468,Ea=1.77039155760588)
# n9 shear best R2
sh=dict(R2=.00629075876710283,Rphi=.516431574789006,RJ=-.0208225700997304,Rfull=.00317578486879433,Ea=2.80124395554572)
# n6 best R2/Rphi (phase27)
n6best=dict(R2=.0219554322,Rphi=.2968474043)
# n12 best
n12R2=dict(R2=.043910864451,Rphi=.654844100,RJ=.005354764,Rfull=.096342222)
n12Rphi=dict(R2=.348599872,Rphi=.573899143626,RJ=.272202479,Rfull=-.047301849)
line=dict(R2=.0812512110886575,Rphi=.15249066,RJ=.0812512110886575,Rfull=.0812512110886575,Ea=.7642479631112)
def add(*ds):
    out={}
    for k in ["R2","Rphi","RJ","Rfull","Ea"]:
        out[k]=sum(d.get(k,0.0) for d in ds)
    return out
direct={
 "K6+n9shear":add(K6,sh),
 "K*+n9shear":add(Ks,sh),
 "K6+K6+line":add(K6,K6,line),
 "K*+K*+line":add(Ks,Ks,line),
 "K6+K*+line":add(K6,Ks,line),
 "line^5":add(line,line,line,line,line),
 "K6bestR2+n9shear":dict(R2=n6best["R2"]+sh["R2"],Rphi=n6best["Rphi"]+sh["Rphi"]),
 "n12bestR2+line":dict(R2=n12R2["R2"]+line["R2"],Rphi=n12R2["Rphi"]+line["Rphi"]),
 "n12bestRphi+line":dict(R2=n12Rphi["R2"]+line["R2"],Rphi=n12Rphi["Rphi"]+line["Rphi"]),
}
for nm,r in direct.items():
    print("%-22s R2 %.9f Rphi %.9f RJ %s Rfull %s Ea %s"%(nm,r["R2"],r["Rphi"],("%.9f"%r["RJ"]) if "RJ" in r else "NA",("%.9f"%r["Rfull"]) if "Rfull" in r else "NA",("%.6f"%r["Ea"]) if "Ea" in r else "NA"))
print("PG(4,7) points",(7**5-1)//6,"vectors",7**5-1,"Kperp n15",7**10,"HL15",HL15,"HL6",HL6,"HL9",HL9,"HL12",HL12)
out=dict(PG_points=(7**5-1)//6,nonzero_vectors=7**5-1,Kperp_n15=7**10,u1=u,theta=theta,
         H_L=dict(n6=HL6,n9=HL9,n12=HL12,n15=HL15),direct_sums=direct,
         factors=dict(K6=K6,Kstar=Ks,n9shear=sh,line=line,n6bestR2=n6best,n12bestR2=n12R2,n12bestRphi=n12Rphi),
         known_minima=dict(n6=dict(R2=.0219554322,Rphi=.2968474043),n9=dict(R2=.00629075876710283,Rphi=.429682791149),n12=dict(R2=.043910864451,Rphi=.573899143626)),
         theory=dict(covering="PG(4,7) has (7^5-1)/6=2801 points and16806 nonzero vectors. Hitting K dim5 iff every projective point's15 coordinate values cover all3 classes F7*/{+-1}; iff K cap {0,+-1,+-2}^15={0}; iff 18 affine hyperplanes l_i=+-3 cover K\\{0} (each7^4=2401 vectors). Kperp size7^{15-5}=7^10=282475249; uniform p exact P15 u1 minimizer.",
                     direct_sums="Block direct sums hitting and R2/Rphi/RJ/Rfull additive. Values all positive; e.g. K6+n9shear R2 .196544,Rphi .845252; K*+n9shear .037038/.844626; K6+K6+line .461758/.810131; line^5 .406256/.762453; n12best+line .125162/.807335. No direct-sum n15 negative; direct sums inherit positive factors.",
                     shears="Triangular upper-block shears preserve hitting (first nonzero block coefficient hits in its diagonal block unaffected by upper rows). n9 optimized shear is K6+line triangular shear; n12 K*+K* order minimization lowers R2 .061494->.043911 but stays > n9 .006291; n12 Rphi .654844. For n15, shears of K6+n9shear, K6+K6+line, n9+n9+line etc are candidates; broader w2/w4 scans not in this member at writing.",
                     mechanism="Shears/order changes alter D=Kperp cap box and prefix trie, increasing high-collision/deterministic tails and target/E[a], inflating Jensen gap between RJ and R2. n9 shear min R2 .006290759>0,RJ=-.020822570,Rphi=.516431575; n12 bestR2 .043910864>0,Rphi=.654844; no R2/Rphi<=0. R2 margin very small at n9; Rphi robust .43+. No sign obstruction theorem; finite scans non-exhaustive.",
                     obstruction="No proof R2/Rphi positive; no theoretical obstruction to negative. Direct sums positive, shears can lower R2 by orders (n9 .2715 direct -> .00629 optimized) but not below0 in tested; n12 best R2 .04391 >n9; dimension increase not monotone. Rphi>=R2, so R2 is the more fragile live target; any negative would kill only R2, not Rphi/entropy."))
with open(OUT/"01_n15_theory.json","w") as f:json.dump(out,f,indent=1)
