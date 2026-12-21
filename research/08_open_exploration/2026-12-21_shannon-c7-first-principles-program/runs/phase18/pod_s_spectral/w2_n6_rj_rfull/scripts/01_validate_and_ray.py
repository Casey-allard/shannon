#!/usr/bin/env python3
r"""Validate R_J/R_full on HxH and product p1^6; evaluate p_outer and p_t ray."""
import itertools, json, math, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE)); import eval6
U1=eval6.U1; POW=eval6.POW
def Wn(n):
    M=np.zeros((7,7))
    for i in range(7): M[i,i]=1.0; M[i,(i+1)%7]=U1; M[i,(i-1)%7]=U1
    W=np.array([[1.0]])
    for _ in range(n): W=np.kron(W,M)
    return W
def small_eval(p,n):
    p=np.asarray(p,float); W=Wn(n); m=float(p@(W@p)); N=7**n
    # rows K_x(y)=p_y W_xy/m; C_x=sum K^2; C_full=sum p_x C_x
    K=(p[None,:]*W)/m; Cx=np.sum(K*K,axis=1); C_full=float(p@Cx)
    # sequential EC_i / Eadj via conditional grouping (n<=3 small)
    EC=[]; Eadj=[]
    for i in range(n):
        pref=7**i; seg=7**(n-i); fut=7**(n-i-1); ec=ea=0.0
        for x in range(N):
            px=float(p[x])
            if px<=1e-15: continue
            row=p*W[x]/m  # K_x(y) sums1
            for a in range(pref):
                sl=row[a*seg:(a+1)*seg]; Ppref=float(sl.sum())
                if Ppref<=1e-15: continue
                dist=sl.reshape(7,fut).sum(axis=1)/Ppref; C=float(np.sum(dist*dist))
                ds=[(x//(7**(n-1-j)))%7 for j in range(n)]
                ec+=px*Ppref*C; ea+=px*Ppref*(1.0-float(dist[ds[i]]))
        EC.append(ec); Eadj.append(ea)
    target=sum(Eadj)*math.log(1/U1)
    return {'E_C':EC,'E_adj':Eadj,'C_full':C_full,'target':target,'R_J':sum(-math.log(c) for c in EC)-target,'R_full':-math.log(C_full)-target}
# H n3 and HxH
coords=list(itertools.product(range(7),repeat=3)); H=[a*49+b*7+c for a,b,c in coords if (a+2*b+3*c)%7==0]
pH=np.zeros(343); pH[H]=1/49; p0=np.kron(pH,pH); sup0=np.array([a*343+b for a in H for b in H])
out={}
t0=time.time(); r0=eval6.fast_ec(p0,support=sup0); r0['seconds']=round(time.time()-t0,2); out['HxH_n6']=r0
print('HxH',r0['R_J'],r0['R_full'],r0['R2'],'sec',r0['seconds'],flush=True)
# H n3 small
h3=small_eval(pH,3); out['H_n3']=h3; print('H n3',h3['R_J'],h3['R_full'],flush=True)
# p1 n1 and p1^6
den=5-U1-U1*U1; aa=1/den; bb=(1-U1)/den; cc=(1+U1-U1*U1)/den
p1=np.zeros(7); p1[[0,1,2,3,5]]=[aa,bb,bb,aa,cc]
p1n=small_eval(p1,1); out['p1_n1']=p1n
p1_6=p1
for _ in range(5): p1_6=np.kron(p1_6,p1)
sup1=np.flatnonzero(p1_6>1e-16)
t0=time.time(); r16=eval6.fast_ec(p1_6,support=sup1); r16['seconds']=round(time.time()-t0,2); out['p1_pow6']=r16
out['p1_pow6_additivity']={'6x_n1':{'R_J':6*p1n['R_J'],'R_full':6*p1n['R_full']},'direct':{'R_J':r16['R_J'],'R_full':r16['R_full']}}
print('p1^6',r16['R_J'],r16['R_full'],'vs 6x',6*p1n['R_J'],6*p1n['R_full'],'sec',r16['seconds'],flush=True)
# p_outer uniform on H6=ker(1,2,3,1,2,3)
v=[1,2,3,1,2,3]; H6=[]
for idx in range(7**6):
    ds=[(idx//POW[j])%7 for j in range(6)]
    if sum(v[j]*ds[j] for j in range(6))%7==0: H6.append(idx)
H6=np.array(H6,dtype=int); pout=np.zeros(7**6); pout[H6]=1.0/len(H6)
out['p_outer']={'support':len(H6)}
t=time.time(); ro=eval6.fast_ec(pout,support=H6); ro['seconds']=round(time.time()-t,1); out['p_outer'].update(ro)
print('p_outer',ro['R_J'],ro['R_full'],ro['R2'],'sec',ro['seconds'],flush=True)
out['ray']={}
for t in [0.001,0.01,0.1,0.5,1.0]:
    p=(1-t)*p0+t*pout; p[p<1e-16]=0; sup=np.union1d(sup0,H6)
    tt=time.time(); rr=eval6.fast_ec(p,support=sup); rr['seconds']=round(time.time()-tt,1); out['ray'][str(t)]=rr
    print('t',t,'R_J',rr['R_J'],'R_full',rr['R_full'],'R2',rr['R2'],'cJ',rr['R_J']/6,'sec',rr['seconds'],flush=True)
    with open(OUT/'01_validate_ray.json','w') as f: json.dump(out,f,indent=2)
# slopes finite diff
RJ0=r0['R_J']; RF0=r0['R_full']
out['slopes']={}
for t in ['0.001','0.01','0.1']:
    tv=float(t); out['slopes'][t]={'dRJ_dt_secant':(out['ray'][t]['R_J']-RJ0)/tv,'dRfull_dt_secant':(out['ray'][t]['R_full']-RF0)/tv}
with open(OUT/'01_validate_ray.json','w') as f: json.dump(out,f,indent=2)
print('DONE total',round(time.time()-t0,1)); print('slopes',out['slopes'])
