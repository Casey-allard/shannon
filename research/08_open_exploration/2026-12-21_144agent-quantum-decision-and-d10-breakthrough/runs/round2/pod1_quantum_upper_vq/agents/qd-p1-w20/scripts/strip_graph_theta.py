#!/usr/bin/env python3
"""Lovasz theta of the per-message orthogonal-decomposition strip graph G_m.

G_m: vertices (i,b), i=0..m-1, b in Z7.
Edges: same message i and b!=b' (orthogonal decomposition), OR i!=j and
cyclic |b-b'|<=1.  A projective packing of G_m corresponds to orthogonal
projection effects P_i^b with per-message orthogonal decomposition and
strip cross-orthogonality; its value is (1/d) sum_{i,b} rank P_i^b.
Numerical CLARABEL SDP; theta(G_m)=m for m<=3 and theta(C7) for m>=4.
Writes outputs/strip_graph_theta.json.
"""
from __future__ import annotations
import json, time
from pathlib import Path
import numpy as np, cvxpy as cp
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/"outputs"/"strip_graph_theta.json"

def theta_Gm(m):
    N=7*m; V=[(i,b) for i in range(m) for b in range(7)]
    edges=[]
    for a in range(N):
        i,b=V[a]
        for c in range(a+1,N):
            j,bp=V[c]
            if i==j or min((b-bp)%7,(bp-b)%7)<=1: edges.append((a,c))
    X=cp.Variable((N,N),symmetric=True)
    cons=[X>>0,cp.trace(X)==1]+[X[a,c]==0 for a,c in edges]
    prob=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    t0=time.time(); prob.solve(solver=cp.CLARABEL)
    return {"m":m,"vertices":N,"edges":len(edges),"status":prob.status,
            "theta":float(prob.value),"elapsed_s":round(time.time()-t0,2)}

def main():
    th7=7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
    res=[theta_Gm(m) for m in (1,2,3,4,5,6,7,8,11)]
    out={"schema":"shannon-strip-graph-theta-w20-v1","theta_C7":float(th7),"results":res,
         "note":"CLARABEL numerical SDP; theta(G_m)=m for m<=3 and =theta(C7)=3.317667... for m>=4",
         "rho_status":"alpha_p(G_m)<=theta(G_m); this does NOT give the required 3d bound for m>=4"}
    OUT.parent.mkdir(parents=True,exist_ok=True)
    OUT.write_text(json.dumps(out,indent=2)+"\n")
    for r in res: print(r)
    print("theta_C7",th7,"wrote",OUT)

if __name__=="__main__": main()
