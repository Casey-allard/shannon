#!/usr/bin/env python3
"""r2_oa_exactsize: fusion test H22-002/H22-004 Q-psi OA strength x H22-003 Tseng-Yu cuts.

For each feasible Q-psi cell (d,T), d=2..6, M0=floor(theta^d): solve feasibility with
Delsarte + OA(T) equalities + anchor + sum=M0, then add line-orbit integrality cuts and
capacity cuts.  Does any cell become infeasible (a drop) ?
"""
import json, math, os, sys
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import b02_tseng_yu as B

THETA=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))

def solve_cell(DD,T,M0,use_line=False,use_cap=False):
    n=DD['n']; i0=DD['i0']; phi=DD['phi']; em=DD['em']; wt=DD['wt']
    Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
    Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T],dtype=int)
    # equalities: anchor=1, sum a=M0, OA rows
    E=np.vstack([np.eye(n)[i0][None,:], np.ones((1,n))])
    b_eq=np.array([1.0,float(M0)])
    if len(Orows): E=np.vstack([E,phi[Orows]]); b_eq=np.concatenate([b_eq,np.zeros(len(Orows))])
    A_ub=[-phi]; b_ub=[np.zeros(n)]
    if use_line:
        LR=B.line_cut_matrix(DD)
        r=M0%7; rho=r*(7-r)
        A_ub.append(-LR); b_ub.append(np.full(len(LR), -((M0*M0+rho)/(M0*7.0))))
    if use_cap:
        CR,ss,Us=B.capacity_matrix(DD)
        rhs=[];
        for i,s in enumerate(ss):
            U=Us[i]; q,rr=divmod(M0,U); rhs.append((q*U*U+rr*rr)/M0)
        A_ub.append(CR); b_ub.append(np.array(rhs))
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    return linprog(np.zeros(n),A_ub=np.vstack(A_ub),b_ub=np.concatenate(b_ub),A_eq=E,b_eq=b_eq,bounds=bounds,method='highs')

if __name__=='__main__':
    grid=json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert/results/04_grid.json'))
    tmax=grid['tmax']; out={}
    for d in range(2,7):
        DD=B.data(d); M0=int(math.floor(THETA**d))
        for T in range(0,int(tmax[str(d)])+1):
            r0=solve_cell(DD,T,M0)
            r1=solve_cell(DD,T,M0,use_line=True)
            r2=solve_cell(DD,T,M0,use_line=True,use_cap=True)
            rec=dict(d=d,T=T,M0=M0,base=int(r0.status),lines=int(r1.status),lines_cap=int(r2.status))
            out[f'{d}_{T}']=rec
            print(d,T,'base',r0.status,'+line',r1.status,'+cap',r2.status, flush=True)
    json.dump(out,open(os.path.join(HERE,'results','r2_oa_exactsize.json'),'w'),indent=1)
