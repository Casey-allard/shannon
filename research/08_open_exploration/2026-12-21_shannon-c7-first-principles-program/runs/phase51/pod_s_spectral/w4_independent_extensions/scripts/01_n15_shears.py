#!/usr/bin/env python3
"""Phase51/w4: all2401 scalar shears s in F7^4 of D141+L3; Rphi/R2 eval."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_n15_shears.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
D12=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int8);a12=np.sum(D12!=0,axis=1);w12=(u**a12).astype(float)
D3=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int8);a3=np.sum(D3!=0,axis=1);w3=(u**a3).astype(float)
K12=np.array([[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,1,0,0,3,0,0,2,0],[2,2,4,1,2,2,1,2,4,0,3,6]],dtype=np.int64)
# note exact K12 from assignment rows below; fix row2/row3 carefully in final constants
K12=np.array([[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]],dtype=np.int64)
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
    n=D.shape[1];Z=float(wt.sum());prob=wt/Z;aa=np.sum(D!=0,axis=1);E=float(np.sum(prob*aa));target=E*LN;Cfull=float(np.sum(prob*prob));EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);dl=[tuple(int(x) for x in r) for r in D];pl=prob.tolist()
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
    return {'D_size':len(dl),'R2':float(np.sum(El)-target),'R_phi':float(np.sum(Ep)-target),'R_J':float(-np.sum(np.log(EC))-target),'R_full':-math.log(Cfull)-target,'E':E,'target':target,'C_full':Cfull}
t0=time.time()
# validate K12 D141 metrics
mask=np.all((D12.astype(np.int16)@K12.T.astype(np.int16))%P==0,axis=1);Dk12=D12[mask];wk12=w12[mask];print('K12 D',len(Dk12),flush=True)
# hitting lines3
lines3=[];seen=set()
for k in itertools.product(range(7),repeat=3):
    if k==(0,0,0):continue
    fn=next(x for x in k if x!=0);inv=pow(fn,-1,7);can=tuple((x*inv)%7 for x in k)
    if can in seen:continue
    seen.add(can)
    if all(any((t*k[i])%7 in (3,4) for i in range(3)) for t in range(1,7)):lines3.append(tuple(int(x) for x in k))
print('lines3',len(lines3),flush=True)
# syndrome groups for K12 over all D12 (F7^4 code)
syn=((D12.astype(np.int16)@K12.T.astype(np.int16))%P).astype(np.int32);codes=syn[:,0]+7*syn[:,1]+49*syn[:,2]+343*syn[:,3]
g={}
for c,idx in zip(codes.tolist(),range(len(D12))):g.setdefault(int(c),[]).append(idx)
g={c:np.array(v,dtype=np.int64) for c,v in g.items()};print('groups',len(g),'max',max(len(v) for v in g.values()),'time',round(time.time()-t0,2),flush=True)
# evaluate all2401 for h3 first
out={'K12':K12.tolist(),'K12_D':int(len(Dk12)),'lines3':lines3,'lines_all2401':{},'wall':None}
def eval_line(l,verbose=True):
    larr=np.array(l,dtype=np.int64);mask=((D3.astype(np.int16)@larr.astype(np.int16))%P==0);sol=D3[mask];nonzero=[tuple(int(x) for x in r) for r in sol if any(int(x)!=0 for x in r)];zero=[tuple(int(x) for x in r) for r in sol if all(int(x)==0 for x in r)]
    if len(nonzero)!=2 or len(zero)!=1:return None
    v=nonzero[0];a_v=sum(1 for x in v if x!=0);vweight=u**a_v;negv=tuple((-x)%7 for x in v);bestRphi=None;bestR2=None;cnt=0
    for s1 in range(7):
     for s2 in range(7):
      for s3 in range(7):
       for s4 in range(7):
        s=(s1,s2,s3,s4);allD=[];allW=[]
        for target,d3,wf in [((0,0,0,0),zero[0],1.0),(((-s1)%7,(-s2)%7,(-s3)%7,(-s4)%7),v,vweight),((s1,s2,s3,s4),negv,vweight)]:
            code=target[0]+7*target[1]+49*target[2]+343*target[3];idx=g.get(code)
            if idx is None:continue
            ds=D12[idx];d3arr=np.tile(np.array(d3,dtype=np.int8),(len(idx),1));allD.append(np.concatenate([ds,d3arr],axis=1));allW.append(w12[idx]*wf)
        D=np.concatenate(allD,axis=0);wt=np.concatenate(allW,axis=0);r=statsD(D,wt);r['s']=list(s);cnt+=1
        if bestRphi is None or r['R_phi']<bestRphi['R_phi']:bestRphi=dict(r,line=list(l),base='D141')
        if bestR2 is None or r['R2']<bestR2['R2']:bestR2=dict(r,line=list(l),base='D141')
    if verbose:print('line',l,'tested',cnt,'bestRphi',bestRphi['R_phi'],'s',bestRphi['s'],'D',bestRphi['D_size'],'bestR2',bestR2['R2'],'time',round(time.time()-t0,2),flush=True)
    return {'tested':cnt,'best_Rphi':bestRphi,'best_R2':bestR2}
# all2401 only for h3; other lines maybe sample subset if time
for l in [(1,2,3)]:
    res=eval_line(l);out['lines_all2401'][str(l)]=res
# other 7 lines: sample deterministic s grid step? all2401 each maybe time; sample 343 s (s4 in {0,1}?) Actually sample every7th s or s4=0 all343; do first 343 s with s4=0? we'll evaluate 343 per line (s4=0) as coarse, plus record
for l in lines3:
    if l==(1,2,3):continue
    larr=np.array(l,dtype=np.int64);mask=((D3.astype(np.int16)@larr.astype(np.int16))%P==0);sol=D3[mask];nonzero=[tuple(int(x) for x in r) for r in sol if any(int(x)!=0 for x in r)];v=nonzero[0];a_v=sum(1 for x in v if x!=0);vweight=u**a_v;negv=tuple((-x)%7 for x in v);bestRphi=None;cnt=0
    for s1 in range(7):
     for s2 in range(7):
      for s3 in range(7):
        s=(s1,s2,s3,0);allD=[];allW=[]
        for target,d3,wf in [((0,0,0,0),(0,0,0),1.0),(((-s1)%7,(-s2)%7,(-s3)%7,0),v,vweight),((s1,s2,s3,0),negv,vweight)]:
            code=target[0]+7*target[1]+49*target[2]+343*target[3];idx=g.get(code)
            if idx is None:continue
            ds=D12[idx];d3arr=np.tile(np.array(d3,dtype=np.int8),(len(idx),1));allD.append(np.concatenate([ds,d3arr],axis=1));allW.append(w12[idx]*wf)
        D=np.concatenate(allD,axis=0);wt=np.concatenate(allW,axis=0);r=statsD(D,wt);r['s']=list(s);cnt+=1
        if bestRphi is None or r['R_phi']<bestRphi['R_phi']:bestRphi=dict(r,line=list(l),base='D141')
    out['lines_all2401'][str(l)]={'sampled_s4_0':cnt,'best_Rphi':bestRphi};print('line',l,'sampled343 bestRphi',bestRphi['R_phi'],'s',bestRphi['s'],'time',round(time.time()-t0,2),flush=True)
best=None
for v in out['lines_all2401'].values():
    if v and v.get('best_Rphi') and (best is None or v['best_Rphi']['R_phi']<best['R_phi']):best=v['best_Rphi']
out['best_global']=best;out['below_record_0.569253308209']=best['R_phi']<0.5692533082091198;out['Rphi_le0']=best['R_phi']<=0;out['wall']=time.time()-t0;OUT.write_text(json.dumps(out,indent=2)+'\n');print('GLOBAL best Rphi',best['R_phi'],'line',best['line'],'s',best['s'],'wall',time.time()-t0);print('wrote',OUT)
