#!/usr/bin/env python3
"""Stability, integrality and rationality checks for the C7 theta face.

Run:  PYTHONPATH=/tmp/theta_deps python3 stability_checks.py
Needs numpy + scipy.  Reads the 980 C7^2 optima from the prior campaign.
"""
import json, math, itertools, pathlib
import numpy as np

ROOT=pathlib.Path(__file__).resolve().parent
REPO=ROOT.parents[3]
TXT=REPO/'research/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt'

def main():
    th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
    lam=np.array([1+math.cos(2*math.pi*k/7)/math.cos(math.pi/7) for k in range(7)])
    lam0,lam1,lam2=map(float,lam[[0,1,2]])
    Lmax=lam1*lam0
    out={'theta':th,'lambda':lam.tolist(),'lambda0':lam0,'lambda1':lam1,'lambda2':lam2,
         'Lmax_n2':float(Lmax),'relative_spectral_gap':lam2}
    # ---- 980 exact 10-codes of C7^2 ----
    lines=TXT.read_text().splitlines()
    codes=[[int(x) for x in l.split()] for l in lines if l.strip()]
    assert len(codes)==980
    delta=1.0-10.0/(th*th); eps=[]; qvals=[]; identity_err=[]; spec_lo=[]; spec_hi=[]
    for C in codes:
        pts=[(v//7,v%7) for v in C]; M=len(C); N=49
        sh={}
        for k in itertools.product(range(7),repeat=2):
            z=sum(complex(math.cos(2*math.pi*(k[0]*a+k[1]*b)/7),math.sin(2*math.pi*(k[0]*a+k[1]*b)/7)) for a,b in pts)
            sh[k]=abs(z)**2
        nonZ=[k for k in sh if not (k==(0,0) or k[0] in (3,4) or k[1] in (3,4))]
        Q=sum(lam[k[0]]*lam[k[1]]*sh[k] for k in nonZ)/(N*M)
        e=sum(sh[k] for k in nonZ)/(N*M)
        qvals.append(Q); eps.append(e); identity_err.append(abs(Q-delta))
        spec_lo.append(delta-lam2*e); spec_hi.append(Lmax*e-delta)
    out['codes980']={'count':len(codes),'delta':delta,'eps_min':float(min(eps)),'eps_max':float(max(eps)),
        'Q_min':float(min(qvals)),'Q_max':float(max(qvals)),'max_abs_Q_minus_delta':float(max(identity_err)),
        'min_delta_minus_lambda2_eps':float(min(spec_lo)),'min_Lmax_eps_minus_delta':float(min(spec_hi))}
    # ---- LP lower floor for eps at n=2, M=10 ----
    # variables p_k (49), constraints sum p=1, p_0=M/49, sum_{nonZ} L(k) p_k = delta.
    # Minimize eps = sum_{nonZ} p_k.
    from scipy.optimize import linprog
    ks=[(a,b) for a in range(7) for b in range(7)]
    nz=[i for i,k in enumerate(ks) if not (k==(0,0) or k[0] in (3,4) or k[1] in (3,4))]
    cvec=np.zeros(49); cvec[nz]=1.0
    A=[]; rhs=[]
    A.append(np.ones(49)); rhs.append(1.0)
    row=np.zeros(49); row[0]=1.0; A.append(row); rhs.append(10.0/49.0)
    row=np.zeros(49)
    for i,k in enumerate(ks):
        row[i]=lam[k[0]]*lam[k[1]] if i in nz else 0.0
    A.append(row); rhs.append(delta)
    rr=linprog(cvec,A_eq=np.array(A),b_eq=np.array(rhs),bounds=[(0,None)]*49,method='highs')
    out['lp_floor']={'value':float(rr.fun),'formula_delta_over_Lmax':float(delta/Lmax),
        'normalized_eps_floor':float(delta/(Lmax)) ,'eps_in_p_units':float(rr.fun),
        'status':rr.message}
    # ---- explicit probability vector illustrating constant eps -> tiny delta ----
    c=0.05
    d2=c*lam2*lam2
    M=(th*th)*(1-d2)
    p0=M/49.0  # p(0)=M/N
    rest=1.0-p0-c
    out['constant_eps_example_n2']={'eps':c,'delta_achieved':float(d2),'p0':float(p0),
        'kernel_rest':float(rest),'M':float((th*th)*(1-d2)),'sum_nonZ_L_p':float(c*lam2*lam2),
        'note':'p0=M/49, rest on kernel (L=0); satisfies all scalar R0 constraints.'}
    # ---- cubic / norm bound ----
    roots=np.sort(np.roots([1,7,-49,49]).real)
    others=[float(r) for r in roots if abs(r-th)>0.1]
    th2=min(others,key=abs); th3=max(others,key=abs)
    out['cubic']={'minpoly':'x^3+7x^2-49x+49','roots':roots.tolist(),'theta_other':th2,'theta3':th3,
        'theta_times_abs_theta3':float(th*abs(th3))}
    # |N(theta^n-M)|>=1 => |theta^n-M| >= 1/(|theta2^n-M||theta3^n-M|)
    # and both factors <= 2*theta^n, 2*|theta3|^n for n>=1 (theta2<theta<|theta3|).
    row=[]
    for n in range(1,9):
        lb=1.0/(4.0*(th*abs(th3))**n)
        rel=lb/(th**n)
        row.append({'n':n,'abs_gap_lb':float(lb),'relative_lb':float(rel),
                    'floor_theta_n':math.floor(th**n)})
    out['norm_bound']=row
    # ---- C5^2 exact calibration ----
    C=[(i,(2*i)%5) for i in range(5)]
    ok=True
    for a,b in itertools.combinations(C,2):
        d=((a[0]-b[0])%5,(a[1]-b[1])%5)
        if d in [(0,0),(1,0),(4,0),(0,1),(0,4),(1,1),(1,4),(4,1),(4,4)]: ok=False
    support=[]
    for k in itertools.product(range(5),repeat=2):
        z=sum(np.exp(2j*np.pi*(k[0]*a+k[1]*b)/5) for a,b in C)
        if abs(z)>1e-8: support.append(k)
    out['c5sq_calibration']={'code':C,'independent':bool(ok),'size':len(C),'theta_sq':5.0,
        'fourier_support':support,'support_in_Z2':all(k==(0,0) or k[0] in (2,3) or k[1] in (2,3) for k in support),
        'delta':0.0}
    (ROOT/'stability_checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    main()