
from fractions import Fraction
from math import comb
# a[i][k] = coefficient numerator (over 7) of z^k in c_i
a=[[4,0,3,2,2,3],
   [2,0,3,3,3,3],
   [-1,0,-2,-1,-1,-2],
   [2,0,0,-1,-1,0],
   [-1,0,-2,-1,-1,-2],
   [-1,0,-2,-1,-1,-2],
   [2,0,0,-1,-1,0]]
c=[[Fraction(x,7) for x in row] for row in a]

def ucoeffs(row):
    out=[Fraction(0)]*6
    for k in range(6):
        for j in range(k+1):
            out[j]+=row[k]*comb(k,j)
    return out

def v7(x):
    # x Fraction
    n,d=x.numerator,x.denominator
    v=0
    while n%7==0: n//=7; v+=1
    while d%7==0: d//=7; v-=1
    return v

def val_pi(row):
    uc=ucoeffs(row)
    return min(j+6*v7(c) for j,c in enumerate(uc) if c!=0)

vals=[val_pi(r) for r in c]
print("v_pi(c):",vals)
m=min(vals)
print("min v:",m)
# reduction: multiply by u^{-m} (u ~ -pi); then set u=0 and z=1
red=[]
for i,r in enumerate(c):
    uc=ucoeffs(r)
    # coefficient of u^{-m}? multiply c by u^{-m}: terms c_j u^{j-m}; at u=0 we need j=m.
    if m>=0:
        val=uc[m] if m<len(uc) else Fraction(0)
        # then reduce in F7: value: if rational has denom 7 -> careful. multiply by appropriate unit?
        red.append(val)
    else:
        # negative power: multiply by u^{-m} gives coefficients from j=|m|: c_{|m|}
        val=uc[-m] if -m<len(uc) else Fraction(0)
        red.append(val)
print("red rational:",red)
# to map to F7: multiply all by common denominator (must be invertible mod 7)
from math import lcm
den=lcm(*[x.denominator for x in red]) if any(x!=0 for x in red) else 1
print("den",den, "den%7",den%7)
redm=[ (x.numerator*(den//x.denominator))%7 if x.denominator==den else None for x in red]
redm=[ (x*(den))%7 for x in red]
print("red mod 7 (times den):", [int(x.numerator*den/x.denominator)%7 for x in red])
# now evaluate g on D with z->1
import itertools
D=[d for d in itertools.product((-1,0,1),repeat=2) if any(d)]
rr=[int(x.numerator*den/x.denominator)%7 for x in red]
gs=sum(rr)%7
print("g(0)=",gs)
for d in D:
    print(d, sum(rr)%7)
