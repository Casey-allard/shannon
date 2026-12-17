#!/usr/bin/env python3
# Verify the corrected FP-2 condition Phi_n >= E_q[a] at the n=3 33-code branch, s=.60.
import numpy as np, json
p=np.load('/tmp/p1proof_code33_0.600.npy').astype(float); p=p/p.sum(); S=np.flatnonzero(p>0); p=p[S]
n=3; s=0.60; d=np.stack([(S//7**i)%7 for i in range(n)],1)
diff=(d[:,None,:]-d[None,:,:])%7; adj=(diff==1)|(diff==6); eq=(diff==0)
allowed=np.all(eq|adj,2); a=adj.sum(2).astype(float); W=np.where(allowed,s**a,0.0)
m=float(p@W@p); mx=W@p; h=(W*p[None,:]*a).sum(1)/mx; E=float(p@h); Vh=float(p@((h-E)**2))
m2=(W*p[None,:]*a*a).sum(1)/mx; var=m2-h*h; Var=float(p@var)+Vh; VE=Var-E; Theta=2*Vh-VE
K=(W*p[None,:])/m; sp=np.sqrt(p); Kt=sp[:,None]*K/sp[None,:]
lams,vec=np.linalg.eigh((Kt+Kt.T)/2); v=sp*(h-E); c=vec.T@v
ukinv=float(np.sum(c*c/lams)); Phi=2*ukinv-VE; out=dict(E=E,Vh=Vh,VE=VE,Theta=Theta,ukinv=ukinv,Phi=Phi,Phi_minus_E=Phi-E,lambda_min=float(lams.min()),lambda_max=float(lams.max()),n=3,s=s)
print(out)
with open('fp2_phi_check_out.json','w') as f: json.dump(out,f,indent=2)