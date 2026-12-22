#!/usr/bin/env python3
"""Phase53/w4: sampled n21 18+3 shears from n18 n9phi^2 and D141+K6min."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_n21_shears.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
D12=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int8);w12=(u**np.sum(D12!=0,axis=1)).astype(float)
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int8);w9=(u**np.sum(D9!=0,axis=1)).astype(float)
D6=np.array(list(itertools.product((0,1,6),repeat=6)),dtype=np.int8);w6=(u**np.sum(D6!=0,axis=1)).astype(float)
D3=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int8);w3=(u**np.sum(D3!=0,axis=1)).astype(float)
K12=np.array([[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]],dtype=np.int64)
K9p=np.array([[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
K6m=np.array([[0,2,0,6,4,0],[2,2,6,0,2,4]],dtype=np.int64)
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
def make_groups(Dall,wt,K,m):
    syn=((Dall.astype(np.int16)@K.T.astype(np.int16))%P).astype(np.int32);codes=np.zeros(len(Dall),dtype=np.int32);mult=1
    for j in range(m):codes+=syn[:,j]*mult;mult*=7
    g={}
    for c,idx in zip(codes.tolist(),range(len(Dall))):g.setdefault(int(c),[]).append(idx)
    return {c:(Dall[np.array(v,dtype=np.int64)],wt[np.array(v,dtype=np.int64)],v) for c,v in g.items()}
t0=time.time();g12=make_groups(D12,w12,K12,4);g9=make_groups(D9,w9,K9p,3);g6=make_groups(D6,w6,K6m,2)
L=np.array([1,2,3],dtype=np.int64);vals=((D3.astype(np.int16)@L.astype(np.int16))%P).astype(int);g3={}
for c,idx in zip(vals.tolist(),range(len(D3))):g3.setdefault(int(c),[]).append(idx)
g3={c:(D3[np.array(v,dtype=np.int64)],w3[np.array(v,dtype=np.int64)]) for c,v in g3.items()}
# make line extension d3 groups with weights + vectors for t=0,+,-
print('groups built',len(g12),len(g9),len(g6),{k:len(v[0]) for k,v in g3.items()},'time',round(time.time()-t0,2),flush=True)
# blocks: (g,width,m,slice_start); g values tuple(D,wt,idx) for Kr groups; g3 tuple(D,wt)
blocks_n9phi2=[(g9,9,3,0),(g9,9,3,3)]
blocks_D141_K6=[(g12,12,4,0),(g6,6,2,4)]
blocks_D141_H3=[(g12,12,4,0),(g3,3,1,4),(g3,3,1,5)]
def get_block(group,s,y,width,m,is3=False):
    if is3:
        v=group.get(int(y[0]));
        if v is None:return None
        return v[0],v[1]
    code=0;mult=1
    for j in range(m):code+=int(s[y+j])*mult;mult*=7
    v=group.get(int(code));
    if v is None:return None
    return v[0],v[1]
def targetD(blocks,s):
    # combine block groups for syndrome s tuple length6; returns D,wt
    curD=None;curW=None;off=0
    for (g,width,m,y) in blocks:
        v=get_block(g,s,y,width,m,len(g)>0 and isinstance(next(iter(g.values())),tuple) and len(next(iter(g.values())))==2)
        is3=(m==1 and g is g3)
        if is3:v=get_block(g,s,y,width,m,True)
        if v is None:return None
        Db,Wb=v
        if curD is None:curD=Db;curW=Wb
        else:
            oldN=len(curD);newW=np.repeat(curW,len(Db))*np.tile(Wb,oldN);curD=np.concatenate([np.repeat(curD,len(Db),axis=0),np.tile(Db,(oldN,1))],axis=1);curW=newW
    return curD,curW
def eval_s(blocks,s):
    s=tuple(int(x)%7 for x in s);Dall=[];Wall=[]
    # t=0
    v=targetD(blocks,s)
    if v is None:return None
    D0,W0=v;Dall.append(np.concatenate([D0,np.zeros((len(D0),3),dtype=np.int8)],axis=1));Wall.append(W0)
    # t=+1 d3=v=(1,1,6), target K18d18=-s
    sm=tuple((-x)%7 for x in s);v=targetD(blocks,sm)
    if v is not None:
        D,W=v;Dall.append(np.concatenate([D,np.tile(np.array([1,1,6],dtype=np.int8),(len(D),1))],axis=1));Wall.append(W*(u**3))
    # t=-1 d3=-v, target +s
    v=targetD(blocks,s)
    if v is not None:
        D,W=v;Dall.append(np.concatenate([D,np.tile(np.array([6,6,1],dtype=np.int8),(len(D),1))],axis=1));Wall.append(W*(u**3))
    D=np.concatenate(Dall,axis=0);wt=np.concatenate(Wall,axis=0);r=statsD(D,wt);r['s']=list(s);return r
# test s0 per base
bases={'n18_n9phi2':blocks_n9phi2,'n18_D141_K6min':blocks_D141_K6,'n18_D141_H3sq':blocks_D141_H3}
rng=np.random.default_rng(535353);out={'bases':{},'wall':None}
for name,blocks in bases.items():
    r0=eval_s(blocks,(0,0,0,0,0,0));print('BASE',name,'s0',{k:r0[k] for k in ('D_size','R2','R_phi','R_J','R_full','E','target','C_full')},'time',round(time.time()-t0,2),flush=True)
    rec={'s0':r0,'sampled':[],'best_Rphi':r0,'best_R2':r0}
    if name!='n18_D141_H3sq':
        ss=set([(0,)*6])
        # all 1-sparse
        for i in range(6):
            for val in range(1,7):
                a=[0]*6;a[i]=val;ss.add(tuple(a))
        # random 2 and 3 sparse and uniform; total ~80
        for _ in range(25):
            a=[0]*6;idx=rng.choice(6,size=2,replace=False);vals=rng.integers(1,7,size=2);a[idx[0]]=int(vals[0]);a[idx[1]]=int(vals[1]);ss.add(tuple(a))
        for _ in range(25):
            a=[0]*6;idx=rng.choice(6,size=3,replace=False);vals=rng.integers(1,7,size=3)
            for ii,vv in zip(idx,vals):a[int(ii)]=int(vv)
            ss.add(tuple(a))
        for _ in range(25):ss.add(tuple(int(x) for x in rng.integers(0,7,size=6)))
        ss=list(ss);ss=[(0,)*6]+[x for x in ss if x!=(0,)*6][:9]
        for j,s in enumerate(ss):
            r=eval_s(blocks,s);rec['sampled'].append(r)
            if r['R_phi']<rec['best_Rphi']['R_phi']:rec['best_Rphi']=r;print(' improveRphi',name,r['R_phi'],'s',list(s),'D',r['D_size'],'time',round(time.time()-t0,2),flush=True)
            if r['R2']<rec['best_R2']['R2']:rec['best_R2']=r
            if j%30==0:print(' ',name,'tested',j+1,'/',len(ss),'bestRphi',rec['best_Rphi']['R_phi'],'time',round(time.time()-t0,2),flush=True)
    out['bases'][name]=rec
bestR=min((rec['best_Rphi'] for rec in out['bases'].values()),key=lambda r:r['R_phi']);out['best_global']=bestR;out['below_n12_record']=bestR['R_phi']<0.5692533082091198;out['below_n18_best']=bestR['R_phi']<0.859365582278;out['Rphi_le0']=bestR['R_phi']<=0;out['wall']=time.time()-t0;OUT.write_text(json.dumps(out,indent=2)+'\n');print('GLOBAL best Rphi',bestR['R_phi'],'wall',time.time()-t0);print('wrote',OUT)
