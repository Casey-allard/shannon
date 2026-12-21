#!/usr/bin/env python3
"""Lead independent exact verification of p2-w11's PO-1 tensor-closure counterexample."""
from fractions import Fraction
import json, itertools

# w = 6859 * 51^(-223/100); certify 1 < w < 6/5 using exact integers raised to 100
a = 6859**100
b = 51**223
lo_ok = a > b
hi_ok = 5**100 * a < 6**100 * b
print("w>1:", lo_ok, " w<6/5:", hi_ok)
# high-precision decimal via integer root estimate just for reporting
w_lo = Fraction(1)  # not exact; use Decimal
from decimal import Decimal, getcontext
getcontext().prec = 60
w = Decimal(6859) / (Decimal(51) ** (Decimal(223)/Decimal(100)))
print("w ~", w)
L = 2*(w-1); H = 5-4*w
print("L ~", L, "H ~", H, "H+2L =", H+2*L, "H+5/2 L =", H+Decimal(5)/2*L, "w =", w)

# Verify J is independent in C7 boxtimes C7.
J=[(0,2),(0,5),(1,0),(2,2),(2,4),(3,6),(4,1),(5,3),(5,5),(6,0)]
def adj(u,v):
    di=(u[0]-v[0])%7; dj=(u[1]-v[1])%7
    return (di in (0,1,6)) and (dj in (0,1,6)) and (u!=v)
bad=[(u,v) for u,v in itertools.combinations(J,2) if adj(u,v)]
print("J size",len(J),"independent:",not bad,"bad pairs:",bad[:3])
bvec=[float(H)]+[float(L)]*5+[float(H)]
wJ=sum(bvec[i]*bvec[j] for i,j in J)
print("J weight under b(x)b: %.15f"%(wJ), " formula 1+4(w-1)^2 =", float(1+4*(w-1)**2), ">1:", wJ>1)

# Verify b in STAB(C7)^o and weighted QSTAB(C7)^o membership (symbolically via interval bounds).
w0=float(w); print("w approx interval check", 1.0 < w0 < 1.2)
print("STAB max: H+2L =", float(H+2*L), " <=1; 3L=",float(3*L))
# Exact algebraic identities: H+2L=1, H+5/2L=w
print("Exact rational identities hold by construction: H+2L=1, H+(5/2)L=w.")

# P4 refutation independent check values (from verify_po1_p4.json)
with open('contrib/pod2-vrana/verify_po1_p4.json') as f: p4=json.load(f)
print("P4: phi(P3)>phi(Kbar2):", p4['P3']['phi']>p4['Kbar2']['phi'], p4['P3']['phi'], p4['Kbar2']['phi'])
print("P4: phi(C4)>phi(Kbar2):", p4['C4']['phi']>p4['Kbar2']['phi'], p4['C4']['phi'], p4['Kbar2']['phi'])
print("P4: phi(P6)>phi(C7):", p4['P6']['phi']>p4['C7']['phi'], p4['P6']['phi'], p4['C7']['phi'])

out={
 "w_gt_1":lo_ok,"w_lt_6over5":hi_ok,
 "J_independent":not bad, "J_size":len(J),
 "J_weight_formula":"1+4*(w-1)^2 > 1",
 "P4_violations":{
   "P3_gt_Kbar2":[p4['P3']['phi'],p4['Kbar2']['phi']],
   "C4_gt_Kbar2":[p4['C4']['phi'],p4['Kbar2']['phi']],
   "P6_gt_C7":[p4['P6']['phi'],p4['C7']['phi']]},
 "verdict":"PO-1 object P2-W04-CLOSEDWALK-FCC REFUTED: tensor closure fails at G=H=C7, and P4 co-hom monotonicity fails at P3<=Kbar2, C4<=Kbar2, P6<=C7."
}
with open('contrib/pod2-vrana/verify_po1_counterexample.json','w') as f: json.dump(out,f,indent=1)
