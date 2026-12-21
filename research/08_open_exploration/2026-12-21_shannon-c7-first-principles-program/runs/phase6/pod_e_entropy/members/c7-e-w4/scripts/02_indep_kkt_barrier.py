#!/usr/bin/env python3
"""Analytic barrier: no Delta=0 (independent-set) KKT point in the window.
For uniform p on an independent set S of size k in C7^n at coupling s:
W_SS=I, m=1/k, Delta=0, I_q=ln k>0.  KKT off-support requires
cov(y)=sum_{x in S} W_s^n(y,x) >= 1 for all y outside S.  But
sum_y cov(y)=k*(1+2s)^n, sum_{y in S} cov(y)=k, so average over outside is
k*((1+2s)^n-1)/(7^n-k). Necessarily this >=1.
n=2: threshold k>=49/((1+2s)^2-1); at s=.6 denominator 3.84 -> k>=12.8 > alpha_2=10;
     at s=u1 denom 3.451? -> k>=14.2 >10. Impossible for all s>=u1 (row sum increasing in s).
n=3: at s=.6 (1+2s)^3=10.648 -> k>=343/9.648=35.55 > alpha_3=33:
     2.2^3=10.648, (10.648-1)=9.648, 343/9.648=35.55. At s=u1 smaller row sum -> bigger threshold.
     Hence no independent-set KKT at n=3 for any s in [u1,.6]. (Even if alpha_3 were >33
     this average bound alone kills it at s=.6; alpha_3=33 is known.)
n=4: at s=.6 (1+2s)^4=23.4256 -> necessary k >= 2401/22.4256 = 107.07 -> k in {107,108}
     (alpha_4=108). Not automatically impossible; independent-set KKT search n=4 would be needed.
"""
import json, math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); res={}
for n,alpha in [(1,3),(2,10),(3,33),(4,108)]:
    vals=[]
    for s in [u1,0.6]:
        row=(1+2*s)**n
        kth=7**n/(row)  # k*(row-1)/(7^n-k)>=1 <=> k*row >=7^n <=> k>=7^n/row
        vals.append({"s":s,"row_sum":row,"k_min_necessary":7**n/row,"alpha_n":alpha,"possible":bool(7**n/row<=alpha)})
    res[str(n)]=vals
    print("n",n,vals)
with open(OUT/"indep_kkt_barrier.json","w") as f: f.write(json.dumps(res,indent=2)+"\n")
