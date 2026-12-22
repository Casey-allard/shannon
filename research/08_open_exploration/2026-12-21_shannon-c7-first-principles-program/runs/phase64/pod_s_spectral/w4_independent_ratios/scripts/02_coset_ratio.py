#!/usr/bin/env python3
"""Phase64/w4: general coset q Iq and Rphi ratio search on n9 C1."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'02_coset_ratio.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);rng=np.random.default_rng(646464)
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16);a9=np.sum(D9!=0,axis=1);w9=(u**a9).astype(float)
K1=np.array([[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
syn=((D9@K1.T)%P);codes=(syn[:,0]+7*syn[:,1]+49*syn[:,2]).astype(int);groups={}
for c,idx in zip(codes.tolist(),range(len(D9))):groups.setdefault(c,[]).append(idx)
gd={c:(D9[np.array(v)],w9[np.array(v)]) for c,v in groups.items()}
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
def codec(v):return int(v[0])+7*int(v[1])+49*int(v[2])
def dec(c):return (c%7,(c//7)%7,(c//49)%7)
def sub(a,b):
    aa=dec(a);bb=dec(b);return ((aa[0]-bb[0])%7)+7*((aa[1]-bb[1])%7)+49*((aa[2]-bb[2])%7)
def evaluate(Qin):
    Q={int(k):float(v) for k,v in Qin.items() if v>1e-16};s=sum(Q.values());Q={k:v/s for k,v in Q.items()};support=list(Q);n=9;EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);Hrows=0.0;IqM=math.log(7**6);Hq=-sum(q*math.log(q) for q in Q.values() if q>0)
    for a in support:
        dl=[];wl=[]
        for b in support:
            res=gd.get(sub(b,a))
            if res is None:continue
            ds,ws=res
            for j in range(len(ds)):
                dl.append(tuple(int(x) for x in ds[j]));wl.append(Q[b]*float(ws[j]))
        if not dl:continue
        tot=sum(wl);prob=[w/tot for w in wl];qa=Q[a];Hrow=-sum(p*math.log(p) for p in prob if p>0);Hrows+=qa*Hrow
        ec=np.zeros(n);el=np.zeros(n);ep=np.zeros(n)
        def rec(ids,lev):
            if not ids:return
            by={}
            for ii in ids:
                sy=int(dl[ii][lev]);by[sy]=by.get(sy,0.0)+prob[ii]
            ts=sum(by.values())
            if ts<=0:return
            C=sum((v/ts)**2 for v in by.values());ec[lev]+=ts*C;el[lev]+=ts*(-math.log(C));ep[lev]+=ts*phi(C)
            if lev+1<n:
                for sy in by:rec([ii for ii in ids if dl[ii][lev]==sy],lev+1)
        rec(list(range(len(dl))),0)
        EC+=qa*ec;El+=qa*el;Ep+=qa*ep
    # target/E needed? Rphi uses target; compute target via row E? target=E[a]ln1/u; get from stats formula E using D distribution? For coset q, global d distribution over rows weights q? We can compute E target by row expected wt sum prob_d*a? include E rows
    # recompute E simple from dlist? need store Erow while loop; above not tracked; add quick via global? We'll approximate target from known? Better recompute E in separate loop? do below using derivative not; modify to accumulate Erow
    target=0.0
    # target = E_a[d nonzero] LN; for row a, d distribution has q_{a+Kd}; global expectation over X coset q_a: sum_a q_a sum_d prob_d a(d)
    # compute Eglobal directly from Q pair formula: sum_{a,b} q_a q_b sum_{d in group(b-a)} wt_d/Z? row normalization const; skip complexity: target can be extracted by recomputing Erow in loop above if we had; patch via separate function below
    # Actually track Erow by summing prob*wt; redo inside loop is easy but omitted; do second direct pass:
    E=0.0
    for a in support:
        tot=0.0;num=0.0
        for b in support:
            res=gd.get(sub(b,a))
            if res is None:continue
            ds,ws=res
            for j in range(len(ds)):
                w=Q[b]*float(ws[j]);tot+=w;num+=w*int(a9[np.where((w9==w9))[0][0]]) if False else w*int(np.sum(ds[j]!=0))
        if tot>0:E+=Q[a]*(num/tot)
    target=E*LN
    Rphi=float(np.sum(Ep)-target);Iq=IqM+Hq-Hrows;return {'Rphi':Rphi,'Iq':Iq,'ratio':Iq/Rphi,'R2':float(np.sum(El)-target),'Hq':Hq,'Hrow':Hrows,'target':target}
t0=time.time();base=evaluate({0:1.0});print('base',base,flush=True);out={'base':base,'single_coset':[],'random_q':[],'wall':None}
# single-coset mixtures eps=1e-3 all342
for c in range(1,343):
    r=evaluate({0:1-1e-3,c:1e-3});out['single_coset'].append({'c':c,'ratio':r['ratio'],'Rphi':r['Rphi'],'Iq':r['Iq']})
print('single done',time.time()-t0,flush=True)
# random sparse q k2..8 20 each
for k in (2,3,4,5,6,8):
    for tr in range(20):
        supp=list(rng.choice(343,size=k,replace=False));w=rng.dirichlet(np.ones(k)*rng.choice([.3,1,2]));r=evaluate({int(c):float(v) for c,v in zip(supp,w)});r['k']=k;r['support']=[int(c) for c in supp];r['weights']=[float(x) for x in w];out['random_q'].append(r)
# compare
allq=out['single_coset']+out['random_q'];maxr=max(allq,key=lambda r:r['ratio']);minrp=min(allq,key=lambda r:r['Rphi']);out['max_ratio']=maxr;out['min_Rphi']=minrp;out['below_base_ratio']=maxr['ratio']>base['ratio'];out['below_base_Rphi']=minrp['Rphi']<base['Rphi']-1e-12;out['wall']=time.time()-t0
OUT.write_text(json.dumps(out,indent=2)+'\n');print('max ratio',maxr['ratio'],'at k',maxr.get('k'),'Rphi',maxr['Rphi'],'Iq',maxr['Iq'],'base ratio',base['ratio']);print('min Rphi',minrp['Rphi']);print('wrote',OUT,'wall',time.time()-t0)
