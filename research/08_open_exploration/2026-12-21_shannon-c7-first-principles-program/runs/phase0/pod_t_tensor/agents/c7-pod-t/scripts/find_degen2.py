#!/usr/bin/env python3
"""Search for a UNIVERSAL monomial degeneration <4> <=_deg T valid for all P3-fitting
C7 tensors: diagonal tuples must be genuine diagonal (v_i,v_i,v_i) so T(v_i,v_i,v_i)!=0
for every fitting T. Variables alpha,beta,gamma in Z^4, e_iii=0, and for all non-diag
P3-allowed selected triples e_ijl >= 1."""
import sys, os, itertools, json
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds

N=7
def adj(u,v): return u==v or (u-v)%N in (1,N-1)
def P3(t): return adj(t[0],t[1]) and adj(t[0],t[2])

idx = lambda kind,i: {'a':0,'b':4,'c':8}[kind]+i

def solve_for_vertices(V4):
    """V4 = list of 4 vertices. Returns (sol, status)."""
    Aeq=[]; beq=[]
    for i in range(4):
        row=np.zeros(12); row[idx('a',i)]=row[idx('b',i)]=row[idx('c',i)]=1
        Aeq.append(row); beq.append(0)
    Aub=[]; bub=[]
    for i in range(4):
        for j in range(4):
            for l in range(4):
                if i==j==l: continue
                if P3((V4[i],V4[j],V4[l])):
                    row=np.zeros(12); row[idx('a',i)]=row[idx('b',j)]=row[idx('c',l)]=-1
                    Aub.append(row); bub.append(-1)
    Aeq=np.array(Aeq); beq=np.array(beq)
    Aub=np.array(Aub) if Aub else np.zeros((0,12)); bub=np.array(bub) if len(bub) else np.zeros(0)
    res=linprog(np.zeros(12), A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=[(None,None)]*12, method='highs')
    if not res.success:
        return None,'infeasible'
    cons=[LinearConstraint(Aeq, beq, beq)]
    if len(Aub): cons.append(LinearConstraint(Aub, -np.inf*np.ones(len(Aub)), bub))
    mres=milp(np.zeros(12), constraints=cons, integrality=np.ones(12), bounds=Bounds(-50,50))
    if mres.success:
        return [int(round(v)) for v in mres.x], 'feasible-int'
    return None,'LP-feasible'

def main():
    found=[]; feasLP=0; infeas=0
    # exhaustive over 7^4 (with symmetry can reduce, but fine)
    for V4 in itertools.product(range(N), repeat=4):
        sol,status=solve_for_vertices(list(V4))
        if sol is not None:
            found.append({'v':list(V4),'sol':sol})
            print('FOUND universal P3 seal:', V4, sol, flush=True)
            if len(found)>=5: break
        elif status=='LP-feasible': feasLP+=1
        else: infeas+=1
    print('found', len(found), 'LPfeas', feasLP, 'infeas', infeas)
    out=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs','find_degen2.json')
    with open(out,'w') as f: json.dump({'found':found,'lp_feasible_no_int':feasLP,'infeasible':infeas},f,indent=1)

if __name__=='__main__':
    main()
