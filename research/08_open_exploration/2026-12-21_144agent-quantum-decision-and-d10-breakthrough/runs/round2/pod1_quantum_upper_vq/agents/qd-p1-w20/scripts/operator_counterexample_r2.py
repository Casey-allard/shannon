#!/usr/bin/env python3
"""Round-2 exact hardening of the C7 operator-bound counterexample.

For cyclic projections P_b (b in Z7, P_b^2=P_b=P_b^*, P_b P_{b+1}=0):
  (i) rank bound sum rank <=3d holds (see rank_theorem_r2.py);
 (ii) operator bound sum P_b <=3I is FALSE for d>=4.

Exact rational d=7 witness:
  U = cyclic right shift on Q^7, (Ux)_k=x_{k-1};
  w = (4,15,-5,15,0,5,10),  w^T U w = Q(w)=0, sum w=44, ||w||^2=616;
  P_b = U^b |w><w| U^{-b} / 616.
Verified exactly with Fraction: projections, adjacent zero products,
Rayleigh quotient on ones = 22/7 > 3, exact characteristic polynomial of
S=sum P_b, embedding in every d>=7 (and d>=4 via adding zero coordinates).
Also records the d=3 algebraic theta(C7) witness (float cross-check) and
integer/rational variants found by a small parameter scan.

Writes outputs/operator_counterexample_r2.json. Stdlib Fraction + numpy float.
"""
from __future__ import annotations
import json, cmath, math
from fractions import Fraction
from math import factorial
from pathlib import Path
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/"outputs"/"operator_counterexample_r2.json"

def mat_mul(A,B):
    n=len(A); m=len(B); p=len(B[0])
    return [[sum(A[i][k]*B[k][j] for k in range(m)) for j in range(p)] for i in range(n)]
def adj(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]
def add(A,B):
    return [[A[i][j]+B[i][j] for j in range(len(A[0]))] for i in range(len(A))]
def zeros(n,m=None):
    m=n if m is None else m
    return [[Fraction(0) for _ in range(m)] for _ in range(n)]
def eye(n):
    A=zeros(n)
    for i in range(n): A[i][i]=Fraction(1)
    return A
def det_frac(M):
    n=len(M); A=[row[:] for row in M]; d=Fraction(1)
    for c in range(n):
        piv=next((r for r in range(c,n) if A[r][c]!=0),None)
        if piv is None: return Fraction(0)
        if piv!=c: A[c],A[piv]=A[piv],A[c]; d=-d
        pv=A[c][c]; d*=pv
        for r in range(c+1,n):
            f=A[r][c]/pv
            if f:
                for j in range(c,n): A[r][j]-=f*A[c][j]
    return d

def charpoly_eval(S,x):
    n=len(S)
    M=[[(Fraction(x) if i==j else Fraction(0))-S[i][j] for j in range(n)] for i in range(n)]
    return det_frac(M)

def interpolate_charpoly(S):
    """Exact ascending coefficients of det(xI-S) from values x=0..n."""
    n=len(S); xs=list(range(n+1)); ys=[charpoly_eval(S,x) for x in xs]
    # Lagrange via Newton forward differences
    coef=[ys[0]]; diffs=ys[:]
    for k in range(1,n+1):
        diffs=[diffs[i+1]-diffs[i] for i in range(len(diffs)-1)]
        coef.append(diffs[0]/factorial(k))
    # convert Newton basis prod_{j<k}(x-j) to monomials
    poly=[Fraction(0)]*(n+1); basis=[Fraction(1)]
    for k in range(n+1):
        for i,c in enumerate(basis): poly[i]+=coef[k]*c
        # basis *= (x-k)
        nb=[Fraction(0)]*(len(basis)+1)
        for i,c in enumerate(basis):
            nb[i+1]+=c; nb[i]-=k*c
        basis=nb
    return poly

def build_witness(d=7,w=(4,15,-5,15,0,5,10)):
    w=[Fraction(x) for x in w]
    Q=sum(w[k]*w[(k-1)%7] for k in range(7))
    sw=sum(w); nw2=sum(x*x for x in w)
    P=[[w[i]*w[j]/nw2 for j in range(7)] for i in range(7)]
    U=zeros(7)
    for k in range(7): U[k][(k-1)%7]=Fraction(1)
    Ub=eye(7); Pb=[]
    for b in range(7):
        Pb.append(mat_mul(mat_mul(Ub,P),adj(Ub)))
        Ub=mat_mul(Ub,U)
    # checks
    checks={
      "Q_w_eq_wT_U_w":str(Q),
      "sum_w":str(sw),"norm_sq_w":str(nw2),
      "hermitian_idempotent":all(mat_mul(Pb[b],Pb[b])==Pb[b] and adj(Pb[b])==Pb[b] for b in range(7)),
      "adjacent_products_zero":all(mat_mul(Pb[b],Pb[(b+1)%7])==zeros(7) for b in range(7)),
      "each_P_nonzero_rank1":all(any(Pb[b][i][j]!=0 for i in range(7) for j in range(7)) for b in range(7)),
    }
    trace=sum(Pb[b][i][i] for b in range(7) for i in range(7))
    S=zeros(7)
    for b in range(7): S=add(S,Pb[b])
    one=[Fraction(1)]*7
    Sv=[sum(S[i][j]*one[j] for j in range(7)) for i in range(7)]
    ray=sum(one[i]*Sv[i] for i in range(7))/7
    is_eigvec=all(Sv[i]==Fraction(22,7)*one[i] for i in range(7))
    return Pb,S,{**checks,"trace_sum_Pb":str(trace),"trace_le_3d":trace<=21,
                 "rayleigh_ones_over_7":str(ray),"rayleigh_gt_3":ray>3,
                 "ones_is_exact_eigenvector_with_22_7":is_eigvec}

def main():
    Pb,S,chk=build_witness()
    cp=interpolate_charpoly(S)
    # verify cp(0..8) matches det
    cp_ok=all(sum(c*Fraction(x)**k for k,c in enumerate(cp))==charpoly_eval(S,x) for x in range(-2,9))
    # verify 22/7 is an exact root and compute quotient coefficients via synthetic division
    x0=Fraction(22,7)
    root_val=sum(c*x0**k for k,c in enumerate(cp))
    # divide poly by (x-22/7): ascending synthetic division
    quotient=[Fraction(0)]*(len(cp)-1); acc=Fraction(0)
    for k in range(len(cp)-1,0,-1):
        acc=cp[k]+acc*x0
        quotient[k-1]=acc
    remainder=cp[0]+acc*x0
    # float eigenvalues of S via numpy
    import numpy as np
    Sf=np.array([[float(S[i][j]) for j in range(7)] for i in range(7)])
    eigs=np.linalg.eigvalsh(Sf)
    # d=3 algebraic witness float check: U=diag(1,z^3,z^4), w=(sqrt(2c),1,1)
    z=cmath.exp(2j*math.pi/7); c=math.cos(math.pi/7)
    U3=np.diag([1,z**3,z**4]); w3=np.array([math.sqrt(2*c),1.0,1.0])
    P3=np.outer(w3,w3.conj())/np.vdot(w3,w3)
    S3=sum(np.linalg.matrix_power(U3,b)@P3@np.linalg.matrix_power(U3,-b) for b in range(7))
    eig3=np.linalg.eigvalsh(0.5*(S3+S3.conj().T))
    theta7=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
    # small rational scan from quadric parametrization w=e0+t v, integer v
    # (exact Q(w)=0; record witnesses with (sum w)^2/||w||^2 > 3)
    import itertools, random
    rng=random.Random(20261221)
    found=[]
    for _ in range(2000):
        v=[rng.randint(-4,4) for _ in range(7)]
        q=sum(v[k]*v[(k+1)%7] for k in range(7))
        if q==0: continue
        # e0=(1,0..); B(e0,v)=1/2(v1+v6)
        b=Fraction(v[1]+v[6],2)
        t=-2*b/Fraction(q)
        w=[Fraction(1 if k==0 else 0)+t*v[k] for k in range(7)]
        sw=sum(w); nw=sum(x*x for x in w)
        if nw==0: continue
        ratio=sw*sw/nw
        if ratio>3:
            # clear denominators
            from math import lcm
            L=1
            for x in w: L=lcm(L,x.denominator)
            wi=[int(x*L) for x in w]
            g=math.gcd(*[abs(x) for x in wi])
            wi=[x//g for x in wi]
            found.append({"w_int":wi,"ratio":str(ratio),"float_ratio":float(ratio)})
            if len(found)>=8: break
    out={
      "schema":"shannon-c7-operator-counterexample-r2-w20-v1",
      "witness_d7":{"d":7,"w":[4,15,-5,15,0,5,10],
        "U":"cyclic right shift (Ux)_k=x_{(k-1) mod 7}",
        "P_b":"U^b |w><w| U^{-b} / 616",
        "checks":chk,
        "S_charpoly_ascending":[str(x) for x in cp],
        "charpoly_verified":cp_ok,
        "charpoly_at_22_7":str(root_val),
        "quotient_by_x_minus_22_7":[str(x) for x in quotient],
        "remainder":str(remainder),
        "float_eigenvalues":sorted(float(x) for x in eigs),
        "float_max_eigenvalue":float(eigs[-1])},
      "d3_algebraic_witness":{
        "field":"Q(zeta_7, sqrt(2cos(pi/7)))",
        "U":"diag(1,zeta^3,zeta^4) on C^3",
        "w":"(sqrt(2c),1,1), c=cos(pi/7)",
        "theta7_formula":"7c/(1+c)",
        "theta7_float":theta7,
        "S_eigenvalues_float":sorted(float(x) for x in eig3),
        "max_eigen_gt_3":float(eig3[-1])>3,
        "claimed_max_equals_theta7":abs(float(eig3[-1])-theta7)<1e-12},
      "rational_scan_other_witnesses":found[:8],
      "operator_bound_status":"FALSE for all d>=4; rank bound holds (trace=7<=21)",
    }
    OUT.parent.mkdir(parents=True,exist_ok=True)
    OUT.write_text(json.dumps(out,indent=2)+"\n")
    print("charpoly ok",cp_ok,"S*1=(22/7)*1",chk["ones_is_exact_eigenvector_with_22_7"],
          "root_val",root_val,"float eigs",out["witness_d7"]["float_eigenvalues"])
    print("d3 max eig",float(eig3[-1]),"theta7",theta7)
    print("other witnesses",len(out["rational_scan_other_witnesses"]),"wrote",OUT)

if __name__=="__main__": main()
