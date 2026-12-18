#!/usr/bin/env python3
"""Quantised sign-uncertainty LP on Z_7^d (Chebyshev radius grading).
For each (r1,r2) test existence of nonzero type-symmetric f with
f(0)<=0, fhat(0)<=0, f>=0 outside Chebyshev ball r1, fhat>=0 outside ball r2.
"""
import json, os, math, importlib.util
import numpy as np
from scipy.optimize import linprog

HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('tl', os.path.join(HERE,'w1_bck_type_lp.py'))
tl=importlib.util.module_from_spec(spec); spec.loader.exec_module(tl)

def rad(t):
    for i in (3,2,1):
        if t[i] > 0: return i
    return 0

def feasible(d, r1, r2):
    ty, A = tl.krawtchouk(d)
    T=len(ty); z0=ty.index((d,0,0,0))
    N=tl.type_multiplicity(ty,d)
    # vars f_t; eq: sum N f = -1 ; f_z0 <= 0 ; f_t>=0 for rad>r1 ; (Af)_s>=0 for rad(s)>r2
    A_ub=[]; b_ub=[]
    for i,t in enumerate(ty):
        if i==z0:
            row=np.zeros(T); row[i]=1.0; A_ub.append(row); b_ub.append(0.0)
        elif rad(t)>r1:
            row=np.zeros(T); row[i]=-1.0; A_ub.append(row); b_ub.append(0.0)
    for si,s in enumerate(ty):
        if rad(s)>r2 and si!=z0:
            A_ub.append(-A[si,:].copy()); b_ub.append(0.0)
    A_eq=np.zeros((1,T)); A_eq[0,:]=N
    res=linprog(np.zeros(T), A_ub=np.array(A_ub), b_ub=np.array(b_ub), A_eq=A_eq, b_eq=np.array([-1.0]),
                bounds=[(None,None)]*T, method='highs')
    return bool(res.success)

if __name__=='__main__':
    out={}
    for d in (1,2):
        tab={}
        for r1 in range(0,4):
            for r2 in range(0,4):
                ok=feasible(d,r1,r2)
                tab[f'{r1},{r2}']=ok
        out[d]=tab
        print('d=',d)
        for r1 in range(4):
            print('  r1=',r1, [ (r2, tab[f'{r1},{r2}']) for r2 in range(4)])
    json.dump(out, open(os.path.join(HERE,'w1_sign_uncertainty_lp.json'),'w'), indent=1)
    print('saved')