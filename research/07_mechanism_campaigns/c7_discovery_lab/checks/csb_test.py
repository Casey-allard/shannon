#!/usr/bin/env python3
import numpy as np, json, os

BASE='/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-sp5/'

def digits_from_indices(S,n):
    S=np.asarray(S,dtype=np.int64)
    return np.stack([(S//(7**i))%7 for i in range(n)],axis=1)

def evaluate(S,p,s,n,label):
    p=np.asarray(p,dtype=np.float64); p=p/p.sum()
    d=digits_from_indices(S,n)
    diff=(d[:,None,:]-d[None,:,:])%7
    adj=(diff==1)|(diff==6)
    eq=(diff==0)
    allowed=np.all(eq|adj,axis=2)
    a=adj.sum(axis=2).astype(np.float64)
    W=np.where(allowed, np.power(s,a), 0.0)
    m=float(p@W@p)
    mx=W@p
    if np.any(mx<=0): raise RuntimeError('dead mx')
    h=(W*(p[None,:])*a).sum(axis=1)/mx
    m2=(W*(p[None,:])*a*a).sum(axis=1)/mx
    var=m2-h*h
    E=float(p@h)
    Vh=float(p@((h-E)**2))
    EVar=float(p@var)
    Var=float(p@(a*a@p)) - E*E  # not right; use p^T W a2? use direct q weighted
    # E_q[a^2] = sum_x p_x mx_x/m * m2_x = sum_x p_x m2_x/m * mx_x? easier from h,m2 above
    Eq_a2=float(p@(mx*m2)/m)
    Var=Eq_a2-E*E
    rhs=h+(h-E)**2
    slack=rhs-var
    info=dict(label=label,n=n,s=s,m=m,E=E,Vh=Vh,EVar=EVar,Var=Var,Var_minus_E=Var-E,Theta=2*Vh-(Var-E),CSB_min_slack=float(slack.min()),CSB_violations=int((slack<-1e-12).sum()),support=int(len(p)),sum_slack=float(slack.sum()),min_slack_idx=int(slack.argmin()),identity_err=float(abs(Var-(EVar+Vh))),maxp=float(p.max()))
    # worst 5
    order=np.argsort(slack)[:5]
    info['worst5']=[{'i':int(i),'p':float(p[i]),'a_exp':float(h[i]),'a_var':float(var[i]),'rhs':float(rhs[i]),'slack':float(slack[i])} for i in order]
    return info

OUT={}
for name in ['dir1','sparse500']:
    S=np.load(BASE+'sp5_locmin_'+name+'_S.npy'); p=np.load(BASE+'sp5_locmin_'+name+'.npy')
    OUT['n5_'+name]=evaluate(S,p,0.60,5,'n5_'+name)

# n=3 33-code branch at .60 (and .62 if present)
for tag,fn in [('0.600','/tmp/p1proof_code33_0.600.npy'),('0.620','/tmp/p1proof_code33_0.620.npy')]:
    if os.path.exists(fn):
        p=np.load(fn); p=p/p.sum(); S=np.arange(343)
        # if p has zeros, we can drop zero support for speed; evaluate expects S and same len
        nz=np.flatnonzero(p>0); S=nz; p=p[nz]
        OUT['n3_code_'+tag]=evaluate(S,p,float(tag),3,'n3_code_'+tag)

# n=2 calibration using a saved phase1 minimizer if available? skip; do direct check from known arrays below

with open('csb_test_out.json','w') as f: json.dump(OUT,f,indent=2)
for k,v in OUT.items():
    print(k, {kk:v[kk] for kk in ['n','m','E','Vh','EVar','Var_minus_E','Theta','CSB_min_slack','CSB_violations','support','identity_err']})
    print(' worst5',v['worst5'])
