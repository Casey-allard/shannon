#!/usr/bin/env python3
"""Audit of Pod S phase9 w4 n=1 collision theorem: P_1={p>=0,sum1,hat p(1)=hat p(2)=0};
Fourier only modes 0,±3: p_x=(1/7)(1+2 rho cos(2pi*3x/7 - phi)).
Positivity forces rho<=u1=1/(2cos(pi/7)); max ||p||^2=(1+2u1^2)/7; compare targets."""
import json, math, cmath
P=7
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
# check Fourier parametrization and extremal p1
rho=u1
p=[(1+2*rho*math.cos(2*math.pi*3*x/7))/7 for x in range(7)]
# p corresponds phi=0; shift phases phi grid
def collision(rho,phi):
    q=[(1+2*rho*math.cos(2*math.pi*3*x/7-phi))/7 for x in range(7)]
    return sum(v*v for v in q), min(q), q
# FT normalization check: sum_x p_x e^{-2pi i kx/7}
def ft(p,k): return sum(p[x]*cmath.exp(-2j*math.pi*k*x/P) for x in range(P))
# numerical max rho by binary search for each phi (positivity)
maxnorm=0; best=None
for j in range(3600):
    phi=2*math.pi*j/3600
    lo,hi=0.0,1.0
    # feasible rho where min q>=0; find upper via bisection on minq
    for _ in range(60):
        mid=(lo+hi)/2
        q=[(1+2*mid*math.cos(2*math.pi*3*x/7-phi))/7 for x in range(P)]
        if min(q)>=0: lo=mid
        else: hi=mid
    r=lo; nrm=sum(v*v for v in q)
    if nrm>maxnorm: maxnorm=nrm; best=(phi,r)
exact_norm=(1+2*u1*u1)/7; target=7**(-2/3)
out={"u1":u1,"theta":theta,"p1":[float(x) for x in p],"p1_min":min(p),"p1_negative_count":sum(1 for x in p if x< -1e-14),
 "FT_zero_check_k1_k2":[abs(ft(p,1)),abs(ft(p,2))],"sum":sum(p),
 "collision_extremal":sum(v*v for v in p),"exact_formula_(1+2u1^2)/7":exact_norm,"formula_matches":abs(sum(v*v for v in p)-exact_norm)<1e-15,
 "random_phi_max_collision":maxnorm,"best_phi_rho":best,"target_7^-2/3":target,"target_minus_extremal":target-exact_norm,
 "strict_below_target":exact_norm<target,
 "H_extremal":-sum(v*math.log(v) for v in p if v>0),"H_floor_n1":(2/3)*math.log(7),
 "psd_obstruction":"M=-I+A^THA; any v in ker A has v^TMv=-||v||^2<0 => no PSD M. ker dims 7^n-5^n: n1 2,n2 24,n3 218 (verified audit_face_dims n2,n3; n1 rank4 of7 =>ker3? Wait rank4 constraint includes sum=1? affine constraints Fourier B^1 minus0 has4 real constraints; linear system includes sum? A p=b; ker A has dimension N-rank(A). Rank of constraints incl sum? Phase w4 writes 7^n-5^n=2 for n1: ker(A) of Fourier B^n constraints (not affine sum?) Let's check: constraints A includes Fourier on B^n? B^n includes zero freq=sum; rank5^n; ker dim7^n-5^n=2 for n1; yes if A includes zero frequency + 4 nonzero =5 constraints, rank5, ker2. For p=u+z, z in zero-mode subspace dim7^n-5^n. audit_face_dims used nonzero constraints rank4, kernel3 incl constant vector; affine dim2. So ker(A_with_sum)=zero-mode subspace dim2,24,218. Correct."}
print(json.dumps(out,indent=2))
