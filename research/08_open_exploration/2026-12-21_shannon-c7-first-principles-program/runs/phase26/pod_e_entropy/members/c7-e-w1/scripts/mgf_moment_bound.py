#!/usr/bin/env python3
"""Bound E_q[s^{a/2}] from mean/variance of a in {0,...,n} by linear programming.
Tests whether RENYI(3/2) could follow from mean+variance (using actual or universal upper bound)."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import linprog
from entropy_lib import tensor_W, features, OUT

def mgf_bound(n,s,mu,V):
    c=-0.5*math.log(s)
    f=np.array([math.exp(-c*a) for a in range(n+1)])
    # maximize f.w subject sum w=1, sum a w=mu, sum a^2 w=mu^2+V, w>=0
    Aeq=np.array([[1.0]* (n+1), list(range(n+1)), [a*a for a in range(n+1)]])
    beq=np.array([1.0,mu,mu*mu+V])
    res=linprog(-f,A_eq=Aeq,b_eq=beq,bounds=[(0,1)]*(n+1),method='highs')
    return (-res.fun if res.success else float('nan')), (res.x if res.success else None)

def test(name,p,s,n):
    p=np.asarray(p,float); p=p/p.sum(); W=tensor_W(s,n); m=float(p@W@p); f=features(p,s,n)
    mu=f['E']; V=f['Vara']; c=-0.5*math.log(s)
    Eact=float(p@tensor_W(s**1.5,n)@p/m)  # E_q[s^{a/2}]
    # direct from
    maxact,_=mgf_bound(n,s,mu,V); maxuniv,_=mgf_bound(n,s,mu,n*n*f['Lambda']*(1-f['Lambda']))
    target=math.exp(4*f['H']+4.5*math.log(m))
    print(name,'mu',mu,'V',V,'Vmax',n*n*f['Lambda']*(1-f['Lambda']),'Eact',Eact,'LP_actual',maxact,'LP_univ',maxuniv,'target',target,'actual<=target?',Eact<=target,'LPact<=target',maxact<=target,'LPuniv<=target',maxuniv<=target)
    return dict(mu=mu,V=V,Vmax=n*n*f['Lambda']*(1-f['Lambda']),Eact=Eact,LP_actual=maxact,LP_univ=maxuniv,target=target)
out={}
s=.6; den=5-s-s*s; p1=np.zeros(7); p1[0]=1/den; p1[1]=(1-s)/den; p1[2]=(1-s)/den; p1[3]=1/den; p1[5]=(1+s-s*s)/den
out['n1']=test('n1',p1,.6,1)
J2=json.loads((OUT/'n2_minimizers.json').read_text()); o2=[o for o in J2 if abs(o['s']-.6)<1e-9][0]
out['n2']=test('n2',o2['p'],.6,2)
J3=json.loads((OUT/'n3_minimizers.json').read_text()); pstar=np.array([o for o in J3['grid'] if abs(o['s']-.6)<1e-9][0]['p'])
out['pstar']=test('pstar',pstar,.6,3)
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
W3=tensor_W(.6,3); k=len(S62); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W3[np.ix_(S62,S62)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
sol=np.linalg.solve(M,b); p62=np.zeros(343); p62[S62]=sol[:k]
out['S62']=test('S62',p62,.6,3)
(OUT/'mgf_moment_bound.json').write_text(json.dumps(out,indent=1)+'\n')
print('wrote',OUT/'mgf_moment_bound.json')
