#!/usr/bin/env python3
"""Search monomial <4> <=_deg certificates by sampling 4 allowed diagonal tuples first."""
import sys, os, json, itertools
sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
N=7
def adj(u,v): return u==v or (u-v)%N in (1,N-1)
def P3(t): return adj(t[0],t[1]) and adj(t[0],t[2])
def K3(t): return adj(t[0],t[1]) and adj(t[0],t[2]) and adj(t[1],t[2])
idx=lambda kind,i:{'a':0,'b':4,'c':8}[kind]+i
def solve_from_diag(diag, allowed, cap=60):
    A=[t[0] for t in diag]; B=[t[1] for t in diag]; C=[t[2] for t in diag]
    Aeq=[]; beq=[]
    for i in range(4):
        row=np.zeros(12); row[idx('a',i)]=row[idx('b',i)]=row[idx('c',i)]=1; Aeq.append(row); beq.append(0)
    Aub=[]; bub=[]
    for i in range(4):
        for j in range(4):
            for l in range(4):
                if i==j==l: continue
                if allowed((A[i],B[j],C[l])):
                    row=np.zeros(12); row[idx('a',i)]=row[idx('b',j)]=row[idx('c',l)]=-1
                    Aub.append(row); bub.append(-1)
    Aeq=np.array(Aeq); beq=np.array(beq); Aub=np.array(Aub) if Aub else np.zeros((0,12)); bub=np.array(bub) if len(bub) else np.zeros(0)
    r=linprog(np.zeros(12),A_ub=Aub,b_ub=bub,A_eq=Aeq,b_eq=beq,bounds=[(None,None)]*12,method='highs')
    if not r.success: return None,'lp-inf'
    cons=[LinearConstraint(Aeq,beq,beq)]
    if len(Aub): cons.append(LinearConstraint(Aub,-np.inf*np.ones(len(Aub)),bub))
    m=milp(np.zeros(12),constraints=cons,integrality=np.ones(12),bounds=Bounds(-cap,cap))
    if m.success: return [int(round(v)) for v in m.x],'ok'
    return None,'lp-ok-no-int'
def search(pattern, ntrials=3000, seed=1):
    allowed=P3 if pattern=='P3' else K3
    sup=[t for t in itertools.product(range(N),repeat=3) if allowed(t)]
    rng=np.random.default_rng(seed)
    best=None; ok=0; lp=0
    for tr in range(ntrials):
        diag=[sup[int(i)] for i in rng.integers(0,len(sup),4)]
        sol,st=solve_from_diag(diag,allowed)
        if sol is not None:
            ok+=1; best={'diag':diag,'sol':sol}; 
            if ok>=1: break
        elif st=='lp-ok-no-int': lp+=1
    return {'pattern':pattern,'trials':tr+1,'found':ok,'lp_ok_no_int':lp,'best':best,'support_size':len(sup)}
def main():
    out={}
    out['K3']=search('K3',ntrials=4000,seed=3)
    print('K3',out['K3']['found'],out['K3']['trials'])
    out['P3']=search('P3',ntrials=6000,seed=4)
    print('P3',out['P3']['found'],out['P3']['trials'])
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs','find_degen4.json'),'w') as f: json.dump(out,f,indent=1)
if __name__=='__main__': main()
