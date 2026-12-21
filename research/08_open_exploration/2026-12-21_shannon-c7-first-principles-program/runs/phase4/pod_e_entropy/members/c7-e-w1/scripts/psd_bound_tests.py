#!/usr/bin/env python3
"""Phase-4: PSDness of W_t, t=s^{3/2} (t<u1 for s<=3/5) and upper bounds on E_t=p^T W_t^{tensor n} p."""
import sys, os, json, math, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from entropy_lib import tensor_W, features, OUT, W1_float

def test(name,p,s,n):
    p=np.asarray(p,float); p=p/p.sum(); t=s**1.5
    W=tensor_W(s,n); m=float(p@W@p); f=features(p,s,n); H=f['H']; nD=n*f['Delta']; D32=None
    Wt=tensor_W(t,n); Et=float(p@Wt@p)
    evWt=np.linalg.eigvalsh(Wt)
    idx=np.where(p>1e-13)[0]; ps=p[idx]; Wss=Wt[np.ix_(idx,idx)]
    lamS=np.linalg.eigvalsh(Wss)
    norm2=float((ps*ps).sum())
    lam_max_full=evWt[-1]
    lam_min_full=evWt[0]
    # D_{3/2}
    D=(math.log(Et)-1.5*math.log(m))/0.5
    return dict(name=name,n=n,s=s,t=t,m=m,H=H,nDelta=nD,Et=Et,D32=D,
                ratio_8nD_over_D=8*nD/D,
                RENYI32_holds=bool(8*nD>=D-1e-9),
                Wt_min_eig_full=float(lam_min_full), Wt_max_eig_full=float(lam_max_full),
                Wt_min_eig_support=float(lamS[0]), Wt_max_eig_support=float(lamS[-1]),
                norm2=norm2, trivial_support_bound=float(lamS[-1]*norm2),
                ratio_Et_over_support_bound=float(Et/(lamS[-1]*norm2)) if lamS[-1]*norm2>0 else None)
out=[]
s=.6; den=5-s-s*s; p1=np.zeros(7); p1[0]=1/den; p1[1]=(1-s)/den; p1[2]=(1-s)/den; p1[3]=1/den; p1[5]=(1+s-s*s)/den
out.append(test('n1_global',p1,.6,1))
J2=json.loads((OUT/'n2_minimizers.json').read_text()); o2=[o for o in J2 if abs(o['s']-.6)<1e-9][0]
out.append(test('n2_candidate',o2['p'],.6,2))
J3=json.loads((OUT/'n3_minimizers.json').read_text()); pstar=np.array([o for o in J3['grid'] if abs(o['s']-.6)<1e-9][0]['p'])
out.append(test('n3_pstar',pstar,.6,3))
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
W3=tensor_W(.6,3)
for nm,S in [('S62',S62),('S65',S65)]:
 k=len(S); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W3[np.ix_(S,S)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
 sol=np.linalg.solve(M,b); p=np.zeros(343); p[S]=sol[:k]
 out.append(test(nm,p,.6,3))
# n1 at u1, .56,.58; n2 at .56,.58
for sval in [0.5549581320873712,0.56,0.58]:
 den=5-sval-sval*sval; pp=np.zeros(7); pp[0]=1/den; pp[1]=(1-sval)/den; pp[2]=(1-sval)/den; pp[3]=1/den; pp[5]=(1+sval-sval*sval)/den
 out.append(test('n1_s=%.4f'%sval,pp,sval,1))
for o in J2:
 if o['s'] in (0.56,0.58,0.6): out.append(test('n2_s=%.2f'%o['s'],o['p'],o['s'],2))
for r in out:
 print('%-14s n=%d s=%.4f t=%.4f Et=%.8f D32=%.6f 8nD=%.6f ratio=%.6f Wt_min_full=%.4f Wt_max_full=%.3f max_supp=%.3f norm2=%.5f triv_bound=%.5f Et/triv=%.4f' % (
  r['name'],r['n'],r['s'],r['t'],r['Et'],r['D32'],8*r['nDelta'],r['ratio_8nD_over_D'],r['Wt_min_eig_full'],r['Wt_max_eig_full'],r['Wt_max_eig_support'],r['norm2'],r['trivial_support_bound'],r['ratio_Et_over_support_bound']))
(OUT/'psd_bound_tests.json').write_text(json.dumps(out,indent=1)+'\n')
print('wrote',OUT/'psd_bound_tests.json')
