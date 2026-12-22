#!/usr/bin/env python3
"""Phase-9: second-moment/variance/Paley-Zygmund/higher-moment bounds on q_x=Pr_q[a=0]
using a in {0,...,n}, E[a]=nLambda, E[a^2], Var. Tests against qx<=m^(1/16)
at known points. Also LP max q0 given mean and second moment."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import linprog
from entropy_lib import tensor_W, features, OUT, U1, THETA, pstar_numpy, states
ln7=math.log(7)
S62=[3,18,20,29,30,34,38,39,43,48,54,57,59,64,67,73,74,98,108,117,118,127,131,132,137,139,140,142,143,152,162,171,176,178,193,194,196,205,207,214,216,218,229,231,240,258,266,268,275,276,278,280,290,292,295,300,302,305,307,310,319,337]
S65=[10,20,22,23,29,30,34,39,43,45,48,54,57,59,61,64,73,74,79,98,108,117,118,127,131,132,137,139,140,142,152,162,171,172,176,178,193,194,196,205,207,214,216,227,229,231,240,258,266,268,275,276,278,280,281,283,290,292,300,301,302,304,306,319,337]
def solve_support(n,s,S):
 W=tensor_W(s,n); k=len(S); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(S,S)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
 sol=np.linalg.solve(M,b); p=np.zeros(7**n); p[S]=sol[:k]; return p
S=states(3); Hidx=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
J2=json.loads((OUT/'n2_minimizers.json').read_text()); p2u1=np.array([o for o in J2 if abs(o['s']-U1)<1e-12][0]['p']); p2s6=np.array([o for o in J2 if abs(o['s']-.6)<1e-12][0]['p'])
den=5-U1-U1*U1; pb=np.zeros(7); pb[0]=1/den; pb[1]=(1-U1)/den; pb[2]=(1-U1)/den; pb[3]=1/den; pb[5]=(1+U1-U1*U1)/den; p1u1=np.roll(pb,1)
pts=[('u1 hyperplane H',3,U1,pH),('H def s=.6',3,.6,pH),('S62',3,.6,solve_support(3,.6,S62)),('S65',3,.6,solve_support(3,.6,S65)),('p*',3,.6,pstar_numpy()),('n2 S20',2,.6,p2s6),('p1 u1',1,U1,p1u1),('p2 u1',2,U1,p2u1),('p1xp2',3,U1,np.kron(p1u1,p2u1)),('p2xp2 n4',4,.6,np.kron(p2s6,p2s6))]
def lp_q0(n,E,E2):
 # variables q0..qn; maximize q0 = minimize -q0; constraints sum1,E,E2
 c=np.zeros(n+1); c[0]=-1
 Aeq=np.array([[1.0]*(n+1), list(range(n+1)), [a*a for a in range(n+1)]])
 beq=np.array([1.0,E,E2])
 res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,1)]*(n+1),method='highs')
 return -res.fun if res.success else None
rows=[]
for name,n,s,p in pts:
 f=features(p,s,n); E=f['E']; Var=f['Vara']; E2=Var+E*E; Lam=E/n; m=f['m']; qx=f['qx']; thr=m**(1/16)
 Bmean=1-Lam; BPZ=1-E*E/E2 if E2>0 else 0; BLp=lp_q0(n,E,E2)
 Vuniv=n*n*Lam*(1-Lam)
 E2_PZ_thr=E*E/(1-thr) if thr<1 else float('inf')
 rec=dict(name=name,n=n,s=s,m=m,qx=qx,qx_threshold=thr,qx_margin=thr-qx,Delta=f['Delta'],Lambda=Lam,E=E,Var=Var,E2=E2,R_over_n=(E2/(n*E) if E>0 else None),
          B_mean_only=Bmean,B_PaleyZygmund=BPZ,B_moment_LP=BLp,
          Bmean_minus_thr=Bmean-thr,BPZ_minus_thr=BPZ-thr,BLP_minus_thr=(BLp-thr if BLp is not None else None),
          Var_over_universal_bound=(Var/Vuniv if Vuniv>0 else None),
          E2_PZ_threshold=E2_PZ_thr, E2_actual_le_PZ_threshold=bool(E2<=E2_PZ_thr), E2_trivial_le_PZ_threshold=bool(n*E<=E2_PZ_thr),
          PZ_holds_if_B_le_thr=bool(BPZ<=thr+1e-12), LP_holds_if_B_le_thr=bool(BLp<=thr+1e-12) if BLp is not None else None)
 rows.append(rec)
 print('%-16s n%d qx=%.5f thr=%.5f | meanB=%.5f BPZ=%.5f BLP=%.5f | BPZ-thr=%+.5f BLP-thr=%+.5f | V/Vuniv=%.3f R/n=%.3f'%(name,n,qx,thr,Bmean,BPZ,BLp if BLp is not None else -1,BPZ-thr,(BLp-thr if BLp is not None else 0),rec['Var_over_universal_bound'],rec['R_over_n']))
out=dict(rows=rows,note='Mean-only bound qx<=1-Lambda fails at S62/S65 (1-Lambda > m^(1/16)); Paley-Zygmund using actual E[a^2] and two-moment LP upper bounds on q0 pass all tested points, including tightest hyperplane. This isolates a sufficient second-moment upper bound; no universal improved E[a^2] bound proved (universal Var<=n^2 Lambda(1-Lambda) is equivalent to trivial a<=n and gives only mean-only bound).')
(OUT/'second_moment_bound.json').write_text(json.dumps(out,indent=1)+'\n')
print('wrote',OUT/'second_moment_bound.json')
