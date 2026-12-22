#!/usr/bin/env python3
"""Phase-18: optimize R_J and R_full over n=1 P1 (dim2) and n=2 P2 (dim24)
u1 faces via SLSQP multistart; sample n=3 face; search below H .08125121."""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize, linprog
from entropy_lib import tensor_W, adj_count_matrix, OUT, U1, THETA, states
from fast_rj import fast_metrics

def build_face(n):
    N=7**n; W=tensor_W(U1,n); R=W-(THETA**(-n))*np.ones((N,N)); ev,evec=np.linalg.eigh(R)
    ker=[evec[:,i] for i in range(N) if abs(ev[i])<1e-8]; one=np.ones(N)/math.sqrt(N); B=[]
    for v in ker:
        v=v-one*(one@v)
        for b in B: v=v-b*(b@v)
        nv=np.linalg.norm(v)
        if nv>1e-7: B.append(v/nv)
    B=np.array(B).T; p0=np.ones(N)/N
    return N,W,adj_count_matrix(n).astype(float),B,p0

def optimize_face(n,label,starts_extra=None,ntrials=8,seed=1):
    N,W,A,B,p0=build_face(n); rng=np.random.default_rng(seed); dim=B.shape[1]
    Wt=W; At=A
    def obj(y,which):
        p=p0+B@y
        if p.min()<-1e-10: return 1e3+1e4*(-p.min())
        p=np.maximum(p,0); p=p/p.sum()
        fm=fast_metrics(p,U1,n,W=Wt,A=At)
        return fm[which]
    starts=[('uniform',p0)]
    if n==1:
        u=U1; den=5-u-u*u; pv=np.zeros(7); pv[0]=1/den; pv[1]=pv[2]=(1-u)/den; pv[3]=1/den; pv[5]=(1+u-u*u)/den
        starts.append(('p1vertex',pv))
    if n==2:
        with open(OUT/'n2_minimizers.json') as f: J=json.load(f)
        p2=np.array([o for o in J if abs(o['s']-U1)<1e-12][0]['p']); starts.append(('p2',p2))
        u=U1; den=5-u-u*u; p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-u)/den; p1[3]=1/den; p1[5]=(1+u-u*u)/den
        starts.append(('p1^2',np.kron(p1,p1)))
    if starts_extra:
        starts+=starts_extra
    for t in range(ntrials):
        y=rng.standard_normal(dim); y*=rng.random()*0.05/max(np.linalg.norm(y),1e-12); pv=p0+B@y
        if pv.min()>=0: starts.append(('randfeas%d'%t,pv))
    results={}
    for which in ['RJ','Rfull']:
        best=None; rows=[]
        for nm,pstart in starts:
            pinit=np.maximum(np.asarray(pstart,float),0); pinit=pinit/pinit.sum(); fmi=fast_metrics(pinit,U1,n,W=Wt,A=At)
            rec0=dict(start=nm+'_initial',value=float(fmi[which]),RJ=float(fmi['RJ']),Rfull=float(fmi['Rfull']),minp=float(pinit.min()),success=True,nfev=0)
            rows.append(rec0)
            if best is None or rec0['value']<best['value']: best=rec0; best_p=pinit
            y0=B.T@(np.asarray(pstart,float)-p0)
            cons=[{'type':'ineq','fun':lambda y: p0+B@y, 'jac':lambda y: B}]
            try:
                res=minimize(lambda y: obj(y,which),y0,method='SLSQP',constraints=cons,options={'maxiter':250,'ftol':1e-11,'disp':False})
            except Exception as e:
                continue
            p=p0+B@res.x
            if p.min()<-1e-7: continue
            p=np.maximum(p,0); p=p/p.sum(); fm=fast_metrics(p,U1,n,W=Wt,A=At)
            rec=dict(start=nm,value=float(fm[which]),RJ=float(fm['RJ']),Rfull=float(fm['Rfull']),minp=float(p.min()),success=bool(res.success),nfev=int(res.nfev))
            rows.append(rec)
            if best is None or rec['value']<best['value']: best=rec; best_p=p
        results[which]=dict(best=best,rows=rows,best_p=[float(x) for x in best_p] if best else None)
        print(label,which,'best',best,'nstarts',len(starts),flush=True)
    return results

def sample_n3():
    # known points and random convex mixtures/perturbations on P3; evaluate fast
    u=U1; den=5-u-u*u; p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-u)/den; p1[3]=1/den; p1[5]=(1+u-u*u)/den
    S=states(3); Hidx=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
    with open(OUT/'n2_minimizers.json') as f: J2=json.load(f)
    p2=np.array([o for o in J2 if abs(o['s']-u)<1e-12][0]['p'])
    W=tensor_W(u,3); A=adj_count_matrix(3).astype(float)
    pts={'H':pH,'p1^3':np.kron(p1,np.kron(p1,p1)),'p1xp2':np.kron(p1,p2),'uniform':np.ones(343)/343}
    for nm,p in pts.items():
        fm=fast_metrics(p,u,3,W=W,A=A); print(nm,'RJ',round(fm['RJ'],6),'Rfull',round(fm['Rfull'],6),flush=True)
    rng=np.random.default_rng(18); best={'RJ':(1e9,None),'Rfull':(1e9,None)}
    names=list(pts); arr=np.array([pts[n] for n in names])
    for t in range(500):
        w=rng.dirichlet(np.ones(len(names))*0.5); p=w@arr; fm=fast_metrics(p,u,3,W=W,A=A)
        for k in ('RJ','Rfull'):
            if fm[k]<best[k][0]: best[k]=(fm[k],dict(kind='mix',weights=[float(x) for x in w]))
    # mixtures H->uniform line
    for key,pv in pts.items():
        if key=='H': continue
        for t in np.linspace(0,1,101):
            p=(1-t)*pH+t*pv; fm=fast_metrics(p,u,3,W=W,A=A)
            for k in ('RJ','Rfull'):
                if fm[k]<best[k][0]: best[k]=(fm[k],dict(kind='line',to=key,t=float(t)))
    # directions from H inside kernel: p=H+eps*d (d=B3 y), keep nonnegative
    N=343; R=W-(THETA**(-3))*np.ones((N,N)); ev,evec=np.linalg.eigh(R); ker=[evec[:,i] for i in range(N) if abs(ev[i])<1e-8]; one=np.ones(N)/math.sqrt(N); B=[]
    for v in ker:
        v=v-one*(one@v)
        for b in B: v=v-b*(b@v)
        nv=np.linalg.norm(v)
        if nv>1e-7: B.append(v/nv)
    B=np.array(B).T
    for t in range(100):
        y=rng.standard_normal(B.shape[1]); d=B@y; neg=d<0; epsmax=np.min(-pH[neg]/d[neg]) if np.any(neg) else 1.0
        for frac in [0.01,0.1,0.5,0.9]:
            p=pH+frac*epsmax*d
            if p.min()<-1e-12: continue
            fm=fast_metrics(p,u,3,W=W,A=A)
            for k in ('RJ','Rfull'):
                if fm[k]<best[k][0]: best[k]=(fm[k],dict(kind='kerneldir',frac=frac,eps=float(frac*epsmax)))
    # SLSQP in 2D subspace H->uniform plus one random feasible direction not attempted full 218
    return dict(known={nm:{'RJ':fast_metrics(p,u,3,W=W,A=A)['RJ'],'Rfull':fast_metrics(p,u,3,W=W,A=A)['Rfull']} for nm,p in pts.items()},best=best,n_mixtures=500,n_directions=100)

def main():
    out={}
    out['n1']=optimize_face(1,'n1',ntrials=10,seed=101)
    out['n2']=optimize_face(2,'n2',ntrials=10,seed=202)
    out['n3_sample']=sample_n3()
    with open(OUT/'optimize_rj.json','w') as f: json.dump(out,f,indent=1)
    for k in ('n1','n2'):
        print(k,'RJ best',out[k]['RJ']['best']['value'],'Rfull best',out[k]['Rfull']['best']['value'])
    print('n3 sample best',out['n3_sample']['best'])
if __name__=='__main__': main()
