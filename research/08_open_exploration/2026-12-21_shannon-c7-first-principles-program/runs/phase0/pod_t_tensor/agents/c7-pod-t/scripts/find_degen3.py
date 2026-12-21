#!/usr/bin/env python3
"""Corrected randomized search: monomial degeneration <4> <=_deg T valid for every
P3-fitting T that has T(A_i,B_i,C_i)!=0 at the 4 selected diagonal tuples (so valid for
generic / all-ones P3-fitting tensors; diagonal tuples need only be P3-allowed)."""
import sys, os, json
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
N=7
def adj(u,v): return u==v or (u-v)%N in (1,N-1)
def P3(t): return adj(t[0],t[1]) and adj(t[0],t[2])
def clique(t): return adj(t[0],t[1]) and adj(t[0],t[2]) and adj(t[1],t[2])
idx = lambda kind,i: {'a':0,'b':4,'c':8}[kind]+i
def solve(A,B,C,pattern='P3'):
    for i in range(4):
        if not (P3((A[i],B[i],C[i])) if pattern=='P3' else clique((A[i],B[i],C[i]))): return None
    Aeq=[]; beq=[]
    for i in range(4):
        row=np.zeros(12); row[idx('a',i)]=row[idx('b',i)]=row[idx('c',i)]=1; Aeq.append(row); beq.append(0)
    Aub=[]; bub=[]
    for i in range(4):
        for j in range(4):
            for l in range(4):
                if i==j==l: continue
                ok=P3((A[i],B[j],C[l])) if pattern=='P3' else clique((A[i],B[j],C[l]))
                if ok:
                    row=np.zeros(12); row[idx('a',i)]=row[idx('b',j)]=row[idx('c',l)]=-1
                    Aub.append(row); bub.append(-1)
    Aeq=np.array(Aeq); beq=np.array(beq); Aub=np.array(Aub) if Aub else np.zeros((0,12)); bub=np.array(bub) if len(bub) else np.zeros(0)
    r=linprog(np.zeros(12),A_ub=Aub,b_ub=bub,A_eq=Aeq,b_eq=beq,bounds=[(None,None)]*12,method='highs')
    if not r.success: return None
    cons=[LinearConstraint(Aeq,beq,beq)]
    if len(Aub): cons.append(LinearConstraint(Aub,-np.inf*np.ones(len(Aub)),bub))
    m=milp(np.zeros(12),constraints=cons,integrality=np.ones(12),bounds=Bounds(-30,30))
    if m.success: return [int(round(v)) for v in m.x]
    return None
def main():
    rng=np.random.default_rng(20261221)
    found=[]; nfeas=0; tested=0
    for trial in range(4000):
        A=[int(x) for x in rng.integers(0,7,4)]; B=[int(x) for x in rng.integers(0,7,4)]; C=[int(x) for x in rng.integers(0,7,4)]
        tested+=1
        sol=solve(A,B,C,'P3')
        if sol is not None:
            found.append({'A':A,'B':B,'C':C,'sol':sol}); nfeas+=1
            print('FOUND',A,B,C,sol,flush=True)
            if nfeas>=3: break
    print('tested',tested,'feasible',nfeas)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs','find_degen3.json'),'w') as f:
        json.dump({'found':found,'tested':tested,'feasible':nfeas},f,indent=1)
if __name__=='__main__': main()
