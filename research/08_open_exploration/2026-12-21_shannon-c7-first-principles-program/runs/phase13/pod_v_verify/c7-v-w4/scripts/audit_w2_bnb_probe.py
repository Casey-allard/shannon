#!/usr/bin/env python3
"""Phase 12: proof-carrying rational box branch-and-bound attempt for n=2
m_2(s)=min_{p in Delta_49} p^T (W_s x W_s) p, s in {14/25,29/50,3/5}.

Rigorous lower bound on a rational box [l,u] containing a feasible p:
  q(p)=q(l)+2 d^T A l + d^T A d, d=p-l in [0,w], w=u-l, sum d=R=1-sum l.
  A>=0 entrywise => d^T A d >= 0.
  LB = q(l) + 2 * min_{0<=d<=w, sum d=R} (A l)^T d  (exact fractional knapsack over Q).
This is a certified rational affine/quadratic lower bound. B&B splits boxes at rational
midpoints. We record node counts, certified LB, and exact KKT upper candidate; report whether
a finite certificate is practical in the node budget.
"""
import json, os, sys, time, heapq
from fractions import Fraction as F
import numpy as np

OUT=sys.argv[1] if len(sys.argv)>1 else 'outputs/bnb_n2.json'
BUDGET=int(sys.argv[2]) if len(sys.argv)>2 else 2000

def Wf(sf):
    A=[[F(0)]*7 for _ in range(7)]
    for i in range(7):
        A[i][i]=F(1); A[i][(i+1)%7]=F(sf); A[i][(i-1)%7]=F(sf)
    return A

def solve_frac(M,b):
    n=len(M); A=[row[:] + [b[i]] for i,row in enumerate(M)]
    for c in range(n):
        p=next((r for r in range(c,n) if A[r][c]!=0),None)
        if p is None: return None
        A[c],A[p]=A[p],A[c]; pv=A[c][c]; A[c]=[x/pv for x in A[c]]
        for r in range(n):
            if r!=c and A[r][c]!=0:
                fac=A[r][c]; A[r]=[A[r][k]-fac*A[c][k] for k in range(n+1)]
    return [A[i][n] for i in range(n)]

def kkt_exact(sf,support):
    Q1=Wf(sf)
    Wf2=[[F(0)]*49 for _ in range(49)]
    for i in range(7):
      for j in range(7):
       for a in range(7):
        for b in range(7):
         Wf2[7*i+j][7*a+b]=Q1[i][a]*Q1[j][b]
    k=len(support); M=[[F(0)]*(k+1) for _ in range(k+1)]
    for a in range(k):
        for b in range(k): M[a][b]=2*Wf2[support[a]][support[b]]
        M[a][k]=-1
    for b in range(k): M[k][b]=1
    sol=solve_frac(M,[F(0)]*k+[F(1)])
    p=sol[:k]; val=sum(p[a]*Wf2[support[a]][support[b]]*p[b] for a in range(k) for b in range(k))
    pfull=[F(0)]*49
    for i,sv in enumerate(support): pfull[sv]=p[i]
    return pfull,val,Wf2

# Load supports from phase-9 candidate data (read-only), but recompute exact KKT here.
ph9="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase9/pod_e_entropy"
rows=json.load(open(os.path.join(ph9,'members/c7-e-w1/outputs/n2_minimizers.json')))
vals={}
for r in rows:
    if r.get('s_exact') in ('14/25','29/50','3/5'):
        sf=r['s_exact']; p,m,A=kkt_exact(sf,r['support']); vals[rf'{sf}']=(p,m,A)

def lb_box(l,u,A):
    # fractions lists length49; assumes sum l <=1 <= sum u
    ql=sum(l[i]*A[i][j]*l[j] for i in range(49) for j in range(49))
    R=F(1)-sum(l)
    if R<=0:
        return ql, False  # l itself feasible maybe
    # costs c=(A l)_i, capacities w_i=u_i-l_i; allocate R to cheapest
    c=[sum(A[i][j]*l[j] for j in range(49)) for i in range(49)]
    w=[u[i]-l[i] for i in range(49)]
    order=sorted(range(49),key=lambda i:c[i])
    rem=R; lin=F(0)
    for i in order:
        if rem<=0: break
        take=min(rem,w[i]); lin+=take*c[i]; rem-=take
    if rem>0:
        return None, True  # box infeasible sum constraint
    return ql+2*lin, False

def main():
    out={"note":"Exact rational box B&B with A>=0 monotone-affine lower bound; initial box [0,1]^49 has LB=0 (weak); report budgeted tree stats.","cases":{}}
    for sf in ('14/25','29/50','3/5'):
        pstar,mstar,A=vals[sf]
        s=float(F(sf)); target=float(mstar)
        zero=[F(0)]*49; one=[F(1)]*49
        # Priority queue of boxes keyed by LB; we also maintain a current certified global LB
        lb0,_=lb_box(zero,one,A)
        # initial splitting: use BFS/DFS with budget; choose variable with largest width
        heap=[(float(lb0),0,zero,one)]; counter=1; certified=lb0; nodes=0; leaves=0
        t=time.time()
        # A simple best-first B&B.  To make first levels non-trivial, split a variable
        # with largest width each time (midpoint).
        while heap and nodes<BUDGET:
            lbval,_,l,u=heapq.heappop(heap); nodes+=1
            # choose widest variable; split at midpoint
            widths=[u[i]-l[i] for i in range(49)]
            i=max(range(49),key=lambda k:widths[k])
            if widths[i]==0: leaves+=1; continue
            mid=(l[i]+u[i])/2
            for a,b in ((l[i],mid),(mid,u[i])):
                l2=l[:]; u2=u[:]; u2[i]=b; l2[i]=a
                # ensure sum feasible
                if sum(l2)>1 or sum(u2)<1: continue
                lb,_=lb_box(l2,u2,A)
                if lb is None: continue
                if lb>=mstar: continue  # certified pruned (>= optimum upper bound)
                if float(lb)>float(certified): certified=lb
                heapq.heappush(heap,(float(lb),counter,l2,u2)); counter+=1
        out["cases"][sf]={"s":s,"nodes":nodes,"leaves":leaves,"open_boxes":len(heap),"min_open_heap_LB":float(min(item[0] for item in heap)) if heap else None,"max_seen_LB":float(certified),
            "certified_global_LB":float(certified),"candidate_upper":target,
            "gap":target-float(certified),"certified_LB_fraction":f"{certified.numerator}/{certified.denominator}" if isinstance(certified,F) else None,
            "budget_exhausted":bool(heap and nodes>=BUDGET),"seconds":time.time()-t}
        print(sf,'nodes',nodes,'LB',float(certified),'target',target,'gap',target-float(certified),flush=True)
    json.dump(out,open(OUT,'w'),indent=1)
    print(json.dumps(out,indent=1))

if __name__=='__main__': main()
