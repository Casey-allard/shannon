#!/usr/bin/env python3
"""Phase-24: exact/high-precision B1 evaluator on P2; recompute Phase23 1200
LP vertices; new random vertices/mixtures/kernel directions/SLSQP multistart
for B1<0 or below current min .17877708; B1<=B2<=R_J checks."""
import sys, os, json, math, time
from fractions import Fraction as F
from decimal import Decimal, getcontext
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import linprog, minimize
from entropy_lib import tensor_W, adj_count_matrix, OUT, U1, THETA, states
from fast_rj import fast_metrics
from optimize_rj import build_face

def b1_from_p(p,W,A,target=None):
    fm=fast_metrics(p,U1,2,W=W,A=A)
    z=[1-c for c in fm['EC']]
    b1=sum(z)-fm['target']; b2=sum(z)+0.5*sum(x*x for x in z)-fm['target']
    return dict(EC=[float(x) for x in fm['EC']],target=float(fm['target']),B1=float(b1),B2=float(b2),RJ=float(fm['RJ']),m=float(fm['m']))

def main():
    u=U1; out={}; W=tensor_W(u,2); A=adj_count_matrix(2).astype(float)
    # high precision p2 B1
    getcontext().prec=70
    a=Decimal(0.55); b=Decimal(0.56)
    def p(uu): return uu*uu*uu-2*uu*uu-uu+1
    for _ in range(250):
        mid=(a+b)/2
        if p(mid)>0: a=mid
        else: b=mid
    uD=(a+b)/2; EC0d=Decimal('-77739')/49+Decimal('174760')/49*uD+Decimal('-62372')/49*uD*uD; EC1d=Decimal('2799')/7-Decimal('6276')/7*uD+Decimal(320)*uD*uD
    # target from phase23 JSON
    with open(OUT/'p2_exact_search.json') as f: p23=json.load(f)
    targetd=Decimal(str(p23['p2_exact']['target_float']))
    # better exact target from Ea triple in JSON
    Ea=p23['p2_exact']['exact_Ea']; Ead=sum((Decimal(c.numerator)/Decimal(c.denominator))*uD**i for i,c in enumerate([F(Ea[0]),F(Ea[1]),F(Ea[2])]))
    targetd=Ead*(-uD.ln()); B1d=2-EC0d-EC1d-targetd; B2d=B1d+( (1-EC0d)**2+(1-EC1d)**2)/2
    out['p2_highprec']=dict(EC0=str(EC0d)[:55],EC1=str(EC1d)[:55],target=str(targetd)[:55],B1=str(B1d)[:55],B2=str(B2d)[:55],B1_float=float(B1d),B2_float=float(B2d))
    print('p2 highprec B1',B1d,'B2',B2d)
    # regenerate Phase23 1200 LP vertices exactly (seed2301) and evaluate B1
    N,W2,A2,B,p0=build_face(2); rng=np.random.default_rng(2301)
    verts=[]; vrows=[]; seen=set(); t0=time.time(); best=None
    def add_vertex(p,source,idx):
        nonlocal best
        p=np.maximum(p,0); p=p/p.sum(); rec=b1_from_p(p,W,A); rec.update(source=source,index=idx,support=int((p>1e-10).sum())); vrows.append(rec); verts.append(p.copy())
        if best is None or rec['B1']<best['B1']: best=rec.copy(); best['p']=p.copy()
    for t in range(1200):
        c=rng.standard_normal(49); res=linprog(B.T@c,A_ub=-B,b_ub=p0,bounds=[(None,None)]*B.shape[1],method='highs')
        if not res.success: continue
        p=np.maximum(p0+B@res.x,0); p=p/p.sum(); key=tuple(np.round(p,9))
        if key in seen: continue
        seen.add(key); add_vertex(p,'phase23_1200',t)
    out['phase23_vertices']=dict(n_unique=len(vrows),min_B1=float(best['B1']),min_info={k:v for k,v in best.items() if k!='p'},wall=round(time.time()-t0,1),
        sorted_top10=sorted([{k:v for k,v in r.items()} for r in vrows],key=lambda r:r['B1'])[:10],
        count_B1_negative=sum(1 for r in vrows if r['B1']<=0),count_B2_ge_B1=sum(1 for r in vrows if r['B2']>=r['B1']-1e-12),count_RJ_ge_B2=sum(1 for r in vrows if r['RJ']>=r['B2']-1e-12),
        support_of_min=best['support'])
    print('PHASE23 verts',len(vrows),'min B1',best['B1'],'idx',best['index'],'supp',best['support'],'wall',out['phase23_vertices']['wall'],flush=True)
    # new random LP vertices seed2401
    rng=np.random.default_rng(2401); newrows=[]; newbest=None; seen2=set(); t0=time.time()
    for t in range(900):
        c=rng.standard_normal(49); res=linprog(B.T@c,A_ub=-B,b_ub=p0,bounds=[(None,None)]*B.shape[1],method='highs')
        if not res.success: continue
        p=np.maximum(p0+B@res.x,0); p=p/p.sum(); key=tuple(np.round(p,9))
        if key in seen2: continue
        seen2.add(key); rec=b1_from_p(p,W,A); rec.update(index=t,support=int((p>1e-10).sum())); newrows.append(rec); verts.append(p.copy())
        if newbest is None or rec['B1']<newbest['B1']: newbest=rec.copy(); newbest['p']=p.copy()
    out['new_vertices_900']=dict(n_unique=len(newrows),min_B1=float(newbest['B1']),min_info={k:v for k,v in newbest.items() if k!='p'},best_p=[float(x) for x in newbest['p']],count_B1_negative=sum(1 for r in newrows if r['B1']<=0),support_min=newbest['support'],wall=round(time.time()-t0,1),
        top10=sorted(newrows,key=lambda r:r['B1'])[:10])
    print('NEW verts',len(newrows),'min B1',newbest['B1'],'supp',newbest['support'],flush=True)
    allverts=np.array(verts); B1all=np.array([r['B1'] for r in vrows+newrows]); order=np.argsort(B1all)
    # mixtures of low-B1 vertices + p2 + uniform
    rng=np.random.default_rng(2410); lowidx=np.argsort(B1all)[:30]; pool=np.vstack([allverts[lowidx],allverts[order[-20:]],p0[None,:]]); mixmin=None; negmix=0
    for t in range(1500):
        k=int(rng.integers(2,6)); idxs=rng.choice(len(pool),size=k,replace=False); w=rng.dirichlet(np.ones(k)*0.7); p=w@pool[idxs]; rec=b1_from_p(p,W,A); rec['t']=t
        if rec['B1']<=0: negmix+=1
        if mixmin is None or rec['B1']<mixmin['B1']: mixmin=rec.copy(); mixmin['p']=p
    out['mixtures_1500']=dict(min_B1=float(mixmin['B1']),min_info={k:v for k,v in mixmin.items() if k!='p'},negative_count=negmix)
    print('Mixtures min',mixmin['B1'],'neg',negmix,flush=True)
    # line segments between pairs of low-B1 vertices + p2; check concavity-like and interior min
    rng=np.random.default_rng(2411); line_min=None; n_concave=0; n_lines=0
    for t in range(100):
        i,j=rng.choice(len(lowidx),size=2,replace=False); pa=allverts[lowidx[i]]; pb=allverts[lowidx[j]]
        vals=[b1_from_p((1-q)*pa+q*pb,W,A)['B1'] for q in np.linspace(0,1,11)]
        if vals[5] >= 0.5*(vals[0]+vals[-1])-1e-10: n_concave+=1
        n_lines+=1
        v=min(vals)
        if line_min is None or v<line_min[0]: line_min=(v,float(np.linspace(0,1,11)[int(np.argmin(vals))]),t)
    out['lines_100']=dict(n_lines=n_lines,concave_like=n_concave,min_B1=float(line_min[0]),at_t=line_min[1],line_id=line_min[2])
    print('Lines min',line_min,'concave',n_concave,'/',n_lines,flush=True)
    # SLSQP multistart B1 over P2
    rng=np.random.default_rng(2420); starts=[p0,allverts[lowidx[0]],allverts[lowidx[1]],allverts[lowidx[2]]]
    for j in range(14):
        y=rng.standard_normal(B.shape[1]); y*=rng.random()*0.05/max(np.linalg.norm(y),1e-12); pv=p0+B@y
        if pv.min()>=0: starts.append(pv)
    def obj(y):
        p=p0+B@y
        if p.min()<-1e-9: return 1e2+1e4*(-p.min())
        p=np.maximum(p,0); p=p/p.sum(); fm=fast_metrics(p,U1,2,W=W,A=A); z=[1-c for c in fm['EC']]; return float(np.sum(z)-fm['target'])
    slsqp_min=None; srows=[]; t0=time.time()
    for si,pstart in enumerate(starts):
        y0=B.T@(np.asarray(pstart,float)-p0); init=obj(y0)
        rec={'start':si,'initial':float(init)}
        try:
            res=minimize(obj,y0,method='SLSQP',constraints=[{'type':'ineq','fun':lambda y:p0+B@y,'jac':lambda y:B}],options={'maxiter':250,'ftol':1e-12})
            praw=p0+B@res.x
            if praw.min()>=-1e-8:
                p=np.maximum(praw,0); p=p/p.sum(); rr=b1_from_p(p,W,A); rr.update(start=si,success=bool(res.success),nfev=int(res.nfev),minp=float(praw.min())); srows.append(rr)
                if slsqp_min is None or rr['B1']<slsqp_min['B1']: slsqp_min=rr.copy(); slsqp_min['p']=p.copy()
            else: rec['fail_minp']=float(praw.min()); srows.append(rec)
        except Exception as e: rec['error']=str(e); srows.append(rec)
    out['slsqp']=dict(n_starts=len(starts),min_B1=float(slsqp_min['B1']) if slsqp_min else None,min_info={k:v for k,v in slsqp_min.items() if k!='p'} if slsqp_min else None,rows=srows,wall=round(time.time()-t0,1))
    print('SLSQP min',out['slsqp']['min_B1'],out['slsqp']['min_info'],flush=True)
    # save best p if below min
    if slsqp_min: out['slsqp_best_p']=[float(x) for x in slsqp_min['p']]
    out['best_overall']=min([(r['B1'],'phase23v',r.get('index')) for r in vrows]+[(r['B1'],'newv',r.get('index')) for r in newrows]+[(mixmin['B1'],'mix',None)]+([(slsqp_min['B1'],'slsqp',None)] if slsqp_min else []))
    with open(OUT/'b1_p2_search.json','w') as f: json.dump(out,f,indent=1)
    print('wrote')
if __name__=='__main__': main()
