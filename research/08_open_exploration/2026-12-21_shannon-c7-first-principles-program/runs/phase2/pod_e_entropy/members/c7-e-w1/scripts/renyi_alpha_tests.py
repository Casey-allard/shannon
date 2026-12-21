#!/usr/bin/env python3
"""Test Rényi upper bounds D_alpha(q||p tensor p) as sufficient spectral-type majorants:
I_q <= D_alpha for alpha>1, D_alpha = 1/(alpha-1) log( p^T W_{s^alpha}^{tensor n} p / m^alpha ).
Check candidate (RENYI-alpha): 8 n Delta >= D_alpha at window points and S62/S65/crystals."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT, W1_float, adj_count_matrix
from fractions import Fraction as F
from entropy_lib import kkt_solve_support

def stats(name,p,s,n):
    p=np.asarray(p,float); p=p/p.sum(); W=tensor_W(s,n); m=float(p@W@p); f=features(p,s,n); nD=n*f['Delta']
    vals={}
    for alpha in [1.0+1e-6,1.1,1.25,1.5,1.75,2.0]:
        if abs(alpha-1.0)<1e-5:
            Da=f['Iq']
        else:
            Wsa=tensor_W(s**alpha,n)
            E=float(p@Wsa@p)
            Da=(math.log(E)-alpha*math.log(m))/(alpha-1)
        vals[str(alpha)]=dict(Dalpha=Da, ratio_8nD_over_Dalpha=(8*nD/Da if Da>1e-12 else None), holds=bool(8*nD>=Da-1e-9))
    return dict(name=name,n=n,s=s,m=m,nDelta=nD,Iq=f['Iq'],vals=vals)

out=[]
s=.6; den=5-s-s*s; p1=np.zeros(7); p1[0]=1/den; p1[1]=(1-s)/den; p1[2]=(1-s)/den; p1[3]=1/den; p1[5]=(1+s-s*s)/den
out.append(stats('n1_global',p1,.6,1))
J2=json.loads((OUT/'n2_minimizers.json').read_text()); o2=[o for o in J2 if abs(o['s']-.6)<1e-9][0]
out.append(stats('n2_candidate',o2['p'],.6,2))
J3=json.loads((OUT/'n3_minimizers.json').read_text()); pstar=np.array([o for o in J3['grid'] if abs(o['s']-.6)<1e-9][0]['p'])
out.append(stats('n3_pstar',pstar,.6,3))
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
W3=tensor_W(.6,3)
for nm,S in [('S62_local_KKT',S62),('S65_local_KKT',S65)]:
    k=len(S); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W3[np.ix_(S,S)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    sol=np.linalg.solve(M,b); p=np.zeros(343); p[S]=sol[:k]
    out.append(stats(nm,p,.6,3))
cy=json.loads((OUT/'crystal_global_trmi.json').read_text())
for rec in cy['points'][:2]:
    sol=kkt_solve_support(2,F(rec['s']),cy['support']); pex,m=sol; p=np.zeros(49)
    for i,v in pex.items(): p[i]=float(v)
    out.append(stats('n2_crystal_s='+rec['s'],p,float(F(rec['s'])),2))
for r in out:
    print(r['name'],'nD=%.6f Iq=%.6f'%(r['nDelta'],r['Iq']),{a:(round(v['Dalpha'],6),round(v['ratio_8nD_over_Dalpha'],5),v['holds']) for a,v in r['vals'].items()})
(OUT/'renyi_alpha_tests.json').write_text(json.dumps(out,indent=1)+'\n')
print('wrote',OUT/'renyi_alpha_tests.json')
