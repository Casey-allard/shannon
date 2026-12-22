#!/usr/bin/env python3
"""Phase-11: exact/numeric M_bin for uniform global minimizers at s=u1 (all n).
Uniform p=1/7^n is global at u1 with m=theta^-n; r=(theta/7)^n.
Lambda_uniform = ln(7/theta?); term per n = n*(ln7-Iq1/n - Delta)?"""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from entropy_lib import OUT, U1, THETA
ln7=math.log(7); I1=math.log(THETA)+(2*U1/(1+2*U1))*math.log(U1)  # uniform stationary I1 = ln theta + (2u/(1+2u))ln u
Delta_u=math.log(7/THETA)
term_per_n=(ln7-I1)-Delta_u  # = nLambda ln(1/u1)/n = Lambda ln(1/u1)
def hbin(t):
    if t<=0 or t>=1: return 0.0
    return -t*math.log(t)-(1-t)*math.log(1-t)
rows=[]
for n in range(1,9):
    r=(THETA/7)**n; H=math.log(7**n); L=n*math.log(THETA); Mbin=hbin(r)-n*term_per_n
    rows.append(dict(n=n,r=r,M_bin=Mbin,c_bin=Mbin/n,H=H,L=L,Delta=Delta_u,H_YX_per_n=ln7-I1,term_per_n=term_per_n))
    print('n%d r=%.9f Mbin=%.9f c=%.9f'%(n,r,Mbin,Mbin/n))
out=dict(rows=rows,term_per_n=term_per_n,Lambda_log=term_per_n/math.log(1/U1),I1_uniform=I1,limit_c=-term_per_n,note='Uniform p=1/7^n at s=u1 is a global minimizer (m=theta^-n), non-vertex for n>=2. r=theta^n/7^n ->0; M_bin=h_bin(r)-n*term_per_n -> -infinity, c-> -term_per_n=-.30977. Refutes binary Gibbs target for every c>0.')
with open(OUT/'uniform_u1_margin.json','w') as f: json.dump(out,f,indent=1)
print('term_per_n',term_per_n,'limit c',-term_per_n)
