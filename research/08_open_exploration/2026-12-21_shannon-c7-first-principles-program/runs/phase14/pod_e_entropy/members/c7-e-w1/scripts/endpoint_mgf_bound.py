#!/usr/bin/env python3
"""Phase-4 PSD/Renyi route: bound M=E_q[s^{a/2}] using only a in {0,...,n}, q0=Pr_q[a=0]=q_x,
and mean E_q[a]=n Lambda.  Convexity of a -> s^{a/2} on {1,...,n} gives the extreme endpoint bound
M <= q0 + A s^{1/2} + B s^{n/2},
A=[n(1-q0)-mu]/(n-1), B=[mu-(1-q0)]/(n-1), mu=n Lambda (n>=2); n=1: M=q0+(1-q0)s^{1/2}.
If M_bound <= T:=e^{4H(p)} m_n(s)^{9/2}, then RENYI(3/2) follows. Test all computed points."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT

def check(name,p,s,n):
    p=np.asarray(p,float); p=p/p.sum(); W=tensor_W(s,n); m=float(p@W@p); f=features(p,s,n)
    H=f['H']; q0=f['qx']; mu=f['E']; lam=f['Lambda']; t=s**1.5
    Mact=float(p@tensor_W(t,n)@p/m)
    if n==1: Mb=q0+(1-q0)*math.sqrt(s)
    else:
        A=(n*(1-q0)-mu)/(n-1); B=(mu-(1-q0))/(n-1)
        Mb=q0+A*math.sqrt(s)+B*(s**(n/2))
    T=math.exp(4*H+4.5*math.log(m))
    D32=(math.log(Mact)+math.log(m))/0.5 - math.log(m) if False else 2*math.log(Mact)-math.log(m)
    # RENYI holds iff Mact<=T; bound sufficient if Mb<=T
    return dict(name=name,n=n,s=s,m=m,H=H,q0=q0,mu=mu,Mact=Mact,Mbound=float(Mb),T=float(T),
                Mbound_le_T=bool(Mb<=T+1e-12),Mact_le_T=bool(Mact<=T+1e-12),
                margin_T_minus_Mbound=float(T-Mb),ratio_Mbound_over_T=float(Mb/T),
                A=float((n*(1-q0)-mu)/(n-1)) if n>1 else None,B=float((mu-(1-q0))/(n-1)) if n>1 else None)

out=[]
s=.6; den=5-s-s*s; p1=np.zeros(7); p1[0]=1/den; p1[1]=(1-s)/den; p1[2]=(1-s)/den; p1[3]=1/den; p1[5]=(1+s-s*s)/den
out.append(check('n1_global',p1,.6,1))
J2=json.loads((OUT/'n2_minimizers.json').read_text()); o2=[o for o in J2 if abs(o['s']-.6)<1e-9][0]
out.append(check('n2_candidate',o2['p'],.6,2))
J3=json.loads((OUT/'n3_minimizers.json').read_text()); pstar=np.array([o for o in J3['grid'] if abs(o['s']-.6)<1e-9][0]['p'])
out.append(check('n3_pstar',pstar,.6,3))
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
W3=tensor_W(.6,3)
for nm,S in [('S62',S62),('S65',S65)]:
 k=len(S); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W3[np.ix_(S,S)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
 sol=np.linalg.solve(M,b); p=np.zeros(343); p[S]=sol[:k]
 out.append(check(nm,p,.6,3))
# all n2 and n3 grid candidates
for o in J2: out.append(check('n2_s=%.3f'%o['s'],o['p'],o['s'],2))
for o in J3['grid']: out.append(check('n3_s=%.3f'%o['s'],o['p'],o['s'],3))
# n2 crystal s=.7
cy=json.loads((OUT/'crystal_global_trmi.json').read_text()); from entropy_lib import kkt_solve_support; from fractions import Fraction as F
rec=cy['points'][0]; pex,mex=kkt_solve_support(2,F(rec['s']),cy['support']); p=np.zeros(49)
for i,v in pex.items(): p[i]=float(v)
out.append(check('n2_crystal_s=.7',p,.7,2))
for r in out:
    print('%-16s n=%d s=%.4f Mb=%.6f T=%.6f Mb<=T=%s (ratio %.5f) Mact=%.6f' % (
      r['name'],r['n'],r['s'],r['Mbound'],r['T'],r['Mbound_le_T'],r['ratio_Mbound_over_T'],r['Mact']))
(OUT/'endpoint_mgf_bound.json').write_text(json.dumps(out,indent=1)+'\n')
print('wrote',OUT/'endpoint_mgf_bound.json')
