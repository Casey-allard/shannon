#!/usr/bin/env python3
"""Independent check of c7-l-w2's linear-code n=5 claim and D_7 witnesses.
No shared code with the pod.  Pure exact integer arithmetic.
"""
import itertools, json
from fractions import Fraction
import auditlib as AL
from decimal import getcontext, Decimal

P=7
out={}
# ---- D_7(2)=5 witness from w2: base-7 ints [1,7,9,11,22] -> vectors
ints=[1,7,9,11,22]
vecs=[tuple((v//P**i)%P for i in range(2)) for v in ints]
def sums_distinct(vecs,m):
    sums=set()
    for mask in range(1<<len(vecs)):
        s=[0]*m
        for i,v in enumerate(vecs):
            if mask>>i&1:
                for j in range(m): s[j]=(s[j]+v[j])%P
        sums.add(tuple(s))
    return len(sums)==(1<<len(vecs))
out["D7_m2_w5"]={"vectors":vecs,"dissociated":sums_distinct(vecs,2)}

# ---- parity check M over F7: 2 x 5
M=[[1,0,2,4,1],[0,1,1,1,3]]
# columns of M are the 5-witness (as vectors)
cols=[tuple(M[r][c] for r in range(2)) for c in range(5)]
# verify columns are dissociated in F_7^2
out["M_columns"]={"cols":cols,"dissociated":sums_distinct(cols,2)}
# enumerate kernel H = {x in F7^5: Mx=0}
H=[]
for x in itertools.product(range(P),repeat=5):
    if all(sum(M[r][c]*x[c] for c in range(5))%P==0 for r in range(2)):
        H.append(x)
out["kernel_size"]=len(H)
# H cap {-1,0,1}^5 = {0}
box_hits=[x for x in H if x!=(0,0,0,0,0) and all(v in (0,1,6) for v in x)]
out["box_hits_nonzero"]=len(box_hits)
# pairwise conflict check on all H (differences are in H, so box test equivalent)
bad=0; total=0
Hset=H
for i in range(len(H)):
    for j in range(i+1,len(H)):
        total+=1
        d=tuple((H[i][k]-H[j][k])%P for k in range(5))
        if all(v in (0,1,6) for v in d):
            bad+=1
out["pairs_checked"]=total
out["bad_pairs"]=bad
out["rate"]=7**(3/5)

# ---- theta-based upper bounds D_7(m) <= floor(m/(1-log_7 theta))
getcontext().prec=80
th=AL.theta_c7(70)
log7th=th.ln()/Decimal(7).ln()
c=1/(1-log7th)
out["log7_theta"]=str(log7th)
out["D_upper_coeff"]=str(c)
out["D_upper"]={m:int(Decimal(m)*c) for m in range(1,13)}
out["D_lower_floor5m2"]={m:(5*m)//2 for m in range(1,13)}
out["exact_or_bracket"]={m:(out["D_lower_floor5m2"][m],out["D_upper"][m]) for m in range(1,13)}
print(json.dumps(out,indent=2))
