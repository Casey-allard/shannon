#!/usr/bin/env python3
"""Phase43/w4: all n5 hitting-line crystals (dim1) and coset-simplex local mixtures."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_p5_lines_cosets.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);TH=7/(1+2*u)
D5=np.array(list(itertools.product((0,1,6),repeat=5)),dtype=np.int16);a5=np.sum(D5!=0,axis=1);w5=(u**a5).astype(float)
phi_cache={}
def phi(C):
    if C<=1/7+1e-14:return math.log(7)
    kk=round(C,12)
    if kk in phi_cache:return phi_cache[kk]
    best=1e9
    for m in range(1,8):
        if abs(C-1/m)<1e-12:best=min(best,math.log(m))
        if m==1:continue
        for k in range(1,m):
            var=C/m-1/(m*m)
            if var<-1e-14:continue
            var=max(0,var);d=math.sqrt(var/(k/m*(1-k/m)));b=1/m+(1-k/m)*d;a=1/m-(k/m)*d
            if a<-1e-12 or b<-1e-12:continue
            a=max(0,a);b=max(0,b);H=0
            if b>0:H-=k*b*math.log(b)
            if a>0:H-=(m-k)*a*math.log(a)
            best=min(best,H)
    phi_cache[kk]=best;return best
def statsD(D,wt):
    n=5;Z=float(wt.sum());prob=wt/Z;aa=np.sum(D!=0,axis=1);E=float(np.sum(prob*aa));target=E*LN;Cfull=float(np.sum(prob*prob));EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);dl=[tuple(int(x) for x in r) for r in D];pl=prob.tolist()
    def rec(ids,lev):
        if not ids:return
        by={}
        for ii in ids:
            sy=dl[ii][lev];by[sy]=by.get(sy,0.0)+pl[ii]
        ts=sum(by.values())
        if ts<=0:return
        C=sum((v/ts)**2 for v in by.values());EC[lev]+=ts*C;El[lev]+=ts*(-math.log(C));Ep[lev]+=ts*phi(C)
        if lev+1<n:
            for sy in by:rec([ii for ii in ids if dl[ii][lev]==sy],lev+1)
    rec(list(range(len(dl))),0)
    return {'D_size':len(dl),'R2':float(np.sum(El)-target),'R_J':float(-np.sum(np.log(EC))-target),'R_phi':float(np.sum(Ep)-target),'R_full':-math.log(Cfull)-target,'E':E,'target':target,'C_full':Cfull}
# enumerate projective lines and hitting
lines=[];seen=set()
for k in itertools.product(range(7),repeat=5):
    if k==(0,0,0,0,0):continue
    # canonical first nonzero=1
    fn=next(x for x in k if x!=0);inv=pow(fn,-1,7);can=tuple((x*inv)%7 for x in k)
    if can in seen:continue
    seen.add(can)
    hit=True
    for t in range(1,7):
        if not any((t*k[i])%7 in (3,4) for i in range(5)):hit=False;break
    if hit:lines.append(k)
print('hitting lines',len(lines),flush=True);t0=time.time();rows=[];bestR2=None;bestPhi=None
for k in lines:
    kk=np.array(k,dtype=np.int16);mask=((D5@kk)%7==0);D=D5[mask];wt=w5[mask]
    if len(D)==0:continue
    r=statsD(D,wt);r['line']=list(k);rows.append(r)
    if bestR2 is None or r['R2']<bestR2['R2']:bestR2=r.copy()
    if bestPhi is None or r['R_phi']<bestPhi['R_phi']:bestPhi=r.copy()
print('line scan done',time.time()-t0,'minR2',bestR2,'minPhi',bestPhi,flush=True)
out={'hitting_line_count':len(lines),'line_crystals':rows,'best_R2':bestR2,'best_R_phi':bestPhi,'line_h3_ref':None}
for r in rows:
    if r['line']==[1,2,3,0,0]:out['line_h3_ref']=r;print('h3ref',r,flush=True)
# coset-simplex evaluator for a dim1 K line, 7 cosets
class Coset5:
    def __init__(self,K):
        self.K=np.asarray(K,dtype=np.int64)%P
        syn=((D5@self.K.T)%P).reshape(-1);self.gd={}
        for code,idx in zip(syn.tolist(),range(len(D5))):self.gd.setdefault(int(code),[]).append(idx)
        self.gd={c:(D5[np.array(idx)],w5[np.array(idx)]) for c,idx in self.gd.items()}
    def evaluate(self,q):
        Q=dict(q) if isinstance(q,dict) else {i:float(q[i]) for i in range(7) if q[i]>0}
        ss=sum(Q.values());Q={c:v/ss for c,v in Q.items() if v>0};support=list(Q);n=5;EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);Cfull=0.0;E=0.0
        for a in support:
            dl=[];wl=[]
            for b in support:
                res=self.gd.get((b-a)%7)
                if res is None:continue
                ds,ws=res
                for j in range(len(ds)):
                    dl.append(tuple(int(x) for x in ds[j]));wl.append(Q[b]*float(ws[j]))
            if not dl:continue
            tot=sum(wl);prob=[w/tot for w in wl];qa=Q[a];ec=np.zeros(n);el=np.zeros(n);ep=np.zeros(n)
            def rec(ids,lev):
                if not ids:return
                by={}
                for ii in ids:
                    sy=dl[ii][lev];by[sy]=by.get(sy,0.0)+prob[ii]
                ts=sum(by.values())
                if ts<=0:return
                C=sum((v/ts)**2 for v in by.values());ec[lev]+=ts*C;el[lev]+=ts*(-math.log(C));ep[lev]+=ts*phi(C)
                if lev+1<n:
                    for sy in by:rec([ii for ii in ids if dl[ii][lev]==sy],lev+1)
            rec(list(range(len(dl))),0)
            EC+=qa*ec;El+=qa*el;Ep+=qa*ep;Cfull+=qa*sum(p*p for p in prob);E+=qa*sum(prob[i]*sum(1 for z in dl[i] if z!=0) for i in range(len(dl)))
        target=E*LN
        return {'support':support,'weights':[Q[i] for i in support],'R2':float(np.sum(El)-target),'R_J':float(-np.sum(np.log(EC))-target),'R_phi':float(np.sum(Ep)-target),'R_full':-math.log(Cfull)-target,'E':E,'target':target,'C_full':Cfull}
# scan coset-simplex for h3 and best line
rng=np.random.default_rng(434343);cosets={}
for name,k in [('h3_line',[1,2,3,0,0]),('bestR2_line',bestR2['line']),('bestRphi_line',bestPhi['line'])]:
    ev=Coset5(np.array(k));base=ev.evaluate({0:1.0});bR2=base;bPhi=base;cnt=0
    for c in range(1,7):
        for eps in [1e-4,.001,.01,.05,.1,.25,.5]:
            r=ev.evaluate({0:1-eps,c:eps});cnt+=1
            if r['R2']<bR2['R2']:bR2=dict(r,c=c,eps=eps)
            if r['R_phi']<bPhi['R_phi']:bPhi=dict(r,c=c,eps=eps)
    for t in range(100):
        w=rng.dirichlet(np.ones(7)*rng.choice([.3,1,2]));r=ev.evaluate({i:float(w[i]) for i in range(7)});cnt+=1
        if r['R2']<bR2['R2']:bR2=r
        if r['R_phi']<bPhi['R_phi']:bPhi=r
    cosets[name]={'line':k,'base':base,'tested':cnt,'best_R2':bR2,'best_R_phi':bPhi};print('coset',name,'tested',cnt,'base R2',base['R2'],'basePhi',base['R_phi'],'bestR2',bR2['R2'],'bestPhi',bPhi['R_phi'],flush=True)
out['coset_mixtures']=cosets;out['wall']=time.time()-t0;OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT)
