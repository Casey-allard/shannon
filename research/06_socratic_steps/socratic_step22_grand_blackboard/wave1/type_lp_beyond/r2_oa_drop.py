#!/usr/bin/env python3
"""r2_oa_drop: quantify the OA-strength x exact-size-cut interaction.

For d=2..6, T=1..Tmax: max feasible integer M with OA(T) equalities + Delsarte
(+ line-orbit integrality cuts, + capacity).  OA(1) forces 7|M (1st Fourier vanish).
"""
import json, math, os, sys
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import b02_tseng_yu as B
THETA=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))

def solve_cell(DD,T,M,use_line=True):
    n=DD['n']; i0=DD['i0']; phi=DD['phi']; em=DD['em']; wt=DD['wt']
    Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
    Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T],dtype=int)
    E=np.vstack([np.eye(n)[i0][None,:], np.ones((1,n))]); b_eq=np.array([1.0,float(M)])
    if len(Orows): E=np.vstack([E,phi[Orows]]); b_eq=np.concatenate([b_eq,np.zeros(len(Orows))])
    A_ub=[-phi]; b_ub=[np.zeros(n)]
    if use_line:
        LR=B.line_cut_matrix(DD); r=M%7; rho=r*(7-r)
        A_ub.append(-LR); b_ub.append(np.full(len(LR),-((M*M+rho)/(M*7.0))))
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    return linprog(np.zeros(n),A_ub=np.vstack(A_ub),b_ub=np.concatenate(b_ub),A_eq=E,b_eq=b_eq,bounds=bounds,method='highs')

if __name__=='__main__':
    grid=json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert/results/04_grid.json'))
    tmax=grid['tmax']; out={}
    for d in range(2,7):
        DD=B.data(d); M0=int(math.floor(THETA**d))
        for T in range(1,int(tmax[str(d)])+1):
            # OA(1) => 7|M; scan multiples of 7 downward from M0
            M=M0-(M0%7); best=None
            while M>=7:
                r=solve_cell(DD,T,M,use_line=True)
                if r.status==0: best=M; break
                M-=7
            rec=dict(d=d,T=T,M0=M0,maxM=best,drop=(None if best is None else M0-best))
            out[f'{d}_{T}']=rec
            print(d,T,'M0',M0,'-> max OA+lines M',best,'drop',rec['drop'], flush=True)
    json.dump(out,open(os.path.join(HERE,'results','r2_oa_drop.json'),'w'),indent=1)
