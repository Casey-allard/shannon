#!/usr/bin/env python3
"""Search for monomial degeneration <4> <=_deg T valid for ALL P3-fitting C7 tensors.

Condition: choose A,B,C in V^4 and integer exponents alpha,beta,gamma with
 e_ijl = alpha_i + beta_j + gamma_l; require e_iii = 0 and (A_i,B_i,C_i) P3-allowed;
 and for all non-diagonal (i,j,l) with (A_i,B_j,C_l) P3-allowed: e_ijl >= 1.
Also diag tuples must be in support (P3-allowed).
"""
import sys, itertools, json
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds

N=7
def adj(u,v): return u==v or (u-v)%N in (1,N-1)
def P3(t): return adj(t[0],t[1]) and adj(t[0],t[2])
def clique(t): return adj(t[0],t[1]) and adj(t[0],t[2]) and adj(t[1],t[2])

def constraints_and_solve(A,B,C, pattern='P3', verbose=False):
    # variables x = alpha(4), beta(4), gamma(4) (integers allowed; LP rational feasibility?)
    # We need integer solution; matrix totally unimodular-like? use milp.
    idx = lambda kind,i: {'a':0,'b':4,'c':8}[kind]+i
    Aeq=[]; beq=[]
    for i in range(4):
        row=np.zeros(12)
        row[idx('a',i)]=row[idx('b',i)]=row[idx('c',i)]=1
        Aeq.append(row); beq.append(0)
    Aub=[]; bub=[]
    for i in range(4):
        for j in range(4):
            for l in range(4):
                if i==j==l: continue
                t=(A[i],B[j],C[l])
                ok = P3(t) if pattern=='P3' else clique(t)
                if ok:
                    row=np.zeros(12)
                    row[idx('a',i)]=row[idx('b',j)]=row[idx('c',l)]=-1
                    Aub.append(row); bub.append(-1)  # -e <= -1
    # also diagonal tuples must be in support
    for i in range(4):
        t=(A[i],B[i],C[i])
        ok = P3(t) if pattern=='P3' else clique(t)
        if not ok:
            return None, 'diag-not-allowed'
    c=np.zeros(12)
    Aeq=np.array(Aeq); Aub=np.array(Aub) if len(Aub) else np.zeros((0,12))
    beq=np.array(beq); bub=np.array(bub) if len(bub) else np.zeros(0)
    # LP first (rationals): variables free
    res=linprog(c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=[(None,None)]*12, method='highs')
    if not res.success:
        return None,'infeasible'
    # MILP for integrality
    cons=[LinearConstraint(Aeq, beq, beq)]
    if len(Aub): cons.append(LinearConstraint(Aub, -np.inf*np.ones(len(Aub)), bub))
    mres=milp(c, constraints=cons, integrality=np.ones(12), bounds=Bounds(-50,50))
    if mres.success:
        return [int(round(v)) for v in mres.x], 'feasible-int'
    return None,'LP-feasible-not-int'

def main():
    # stage-30 vertices
    A=[1,6,3,4]; B=[2,6,3,5]; C=[2,5,3,4]
    sol,status=constraints_and_solve(A,B,C,'P3')
    print('Stage30 vertices, P3:', status, None if sol is None else sol[:4])
    sol,status=constraints_and_solve(A,B,C,'K3')
    print('Stage30 vertices, clique:', status, None if sol is None else sol[:4])
    # random search over A,B,C with 4 distinct-ish vertices
    rng=np.random.default_rng(20261221)
    found=[]
    for trial in range(20000):
        A=[int(x) for x in rng.integers(0,7,4)]
        B=[int(x) for x in rng.integers(0,7,4)]
        C=[int(x) for x in rng.integers(0,7,4)]
        # quick necessary: diagonals allowed
        if not all(P3((A[i],B[i],C[i])) for i in range(4)): continue
        sol,status=constraints_and_solve(A,B,C,'P3')
        if sol is not None:
            print('FOUND', A,B,C, sol, status, flush=True)
            found.append({'A':A,'B':B,'C':C,'sol':sol})
            if len(found)>=3: break
    print('found count', len(found))
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs','find_degen.json'),'w') as f:
        json.dump({'stage30_P3':str(constraints_and_solve([1,6,3,4],[2,6,3,5],[2,5,3,4],'P3')[1]),
                   'found':found}, f, indent=1)

if __name__=='__main__':
    import os
    main()
