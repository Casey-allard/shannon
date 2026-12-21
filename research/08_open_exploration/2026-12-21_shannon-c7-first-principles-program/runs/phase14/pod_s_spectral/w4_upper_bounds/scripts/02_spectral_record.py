#!/usr/bin/env python3
"""Phase 14 / w4: spectral/inertia bounds and theta-ceiling records for G^2."""
import itertools,json,math,pathlib
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'02_spectral_record.json'
P=7;h=(1,1,2,3);U1=1/(2*math.cos(math.pi/7));TH=7/(1+2*U1)
D4=[v for v in itertools.product(range(P),repeat=4) if all(x in(0,1,6) for x in v)]
H={tuple(k*x%P for x in h) for k in range(P)}
def canon(v): return min(tuple((v[i]+g[i])%P for i in range(4)) for g in H)
zero=canon((0,0,0,0));S={canon(v) for v in D4}-{zero}
Hperp=[k for k in itertools.product(range(P),repeat=4) if sum(k[i]*h[i] for i in range(4))%P==0]
# eigenvalues sum over S of cos(k.s)
lam=[]
for k in Hperp:
 val=sum(math.cos(2*math.pi*sum(k[i]*s[i] for i in range(4))/P) for s in S)
 lam.append(val)
lam=np.array(lam)
print('N',len(lam),'degree',sum(1 for s in S)) # deg=80
print('eig min/max',lam.min(),lam.max(),'zeros',np.sum(np.abs(lam)<1e-8))
nplus=int(np.sum(lam>1e-8));nminus=int(np.sum(lam<-1e-8));nzero=int(np.sum(np.abs(lam)<1e-8))
print('counts + - 0',nplus,nminus,nzero)
# G^2 eigenvalues mu=(1+lam_i)(1+lam_j)-1
mu=(1+lam[:,None])*(1+lam[None,:])-1
mu=mu.ravel();N2=len(mu);d2=6400
p2=int(np.sum(mu>1e-7));m2=int(np.sum(mu<-1e-7));z2=int(np.sum(np.abs(mu)<=1e-7))
inertia=z2+min(p2,m2) if min(p2,m2)<N2 else None
lam_min=float(mu.min())
hoffman=N2*(-lam_min)/(d2-lam_min) if lam_min<0 else None
theta=float(TH**4/7);theta2=theta*theta
out={'G':{'N':343,'degree':80,'lambda_min':float(lam.min()),'lambda_max':float(lam.max()),'counts':[nplus,nminus,nzero]},
 'G2':{'N':N2,'degree':d2,'lambda_min':lam_min,'positive':p2,'negative':m2,'zero':z2,'inertia_bound':int(inertia) if inertia is not None else None,'hoffman_bound':hoffman},
 'theta_values':{'theta_G':theta,'theta_G2':theta2,'floor_theta_G2':math.floor(theta2)},
 'C7_pow8_records':{'theta_pow8':float(TH**8),'floor_theta_pow8':math.floor(TH**8),'alpha_C7_8_upper_from_theta':math.floor(TH**8),'divide_by_49':math.floor(TH**8)/49,'floor_quotient_upper':math.floor(math.floor(TH**8)/49),'note':'Phase0 L-05 records alpha(C7^d)<theta^d and floor(theta^d) for d<=10; floor(theta^8)=14677. Dividing by49 gives upper299, same as theta(G^2)=299.548 floor. No improvement from finite alpha(C7^8) theta ceiling.'},
 'conclusion':'Inertia/Hoffman bounds for G^2 are far above299; theta and Schrijver theta both299.548039152; floor299. Product baseline225; targets>=226/>=248 remain open.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2));print('wrote',OUT)
