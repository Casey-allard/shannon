#!/usr/bin/env python3
"""Phase46/w4: revalidate D171, all343 shears at K9 bestgap, permutations/local edits."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_D171_search.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int8);a9=np.sum(D9!=0,axis=1);w9=(u**a9).astype(float)
D12=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int8);a12=np.sum(D12!=0,axis=1);w12=(u**a12).astype(float)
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
    n=12;Z=float(wt.sum());prob=wt/Z;aa=np.sum(D!=0,axis=1);E=float(np.sum(prob*aa));target=E*LN;Cfull=float(np.sum(prob*prob));EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);dl=[tuple(int(x) for x in r) for r in D];pl=prob.tolist()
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
def analyze(K):
    K=np.asarray(K,dtype=np.int64)%P;syn=(D12.astype(np.int16)@K.T.astype(np.int16))%P;mask=np.all(syn==0,axis=1);D=D12[mask];wt=w12[mask]
    if len(D)==0:return None
    r=statsD(D,wt);r['K']=K.tolist();return r
kco4=np.array([k for k in itertools.product(range(7),repeat=4) if k!=(0,)*4],dtype=np.int16);kco3=np.array([k for k in itertools.product(range(7),repeat=3) if k!=(0,)*3],dtype=np.int16)
def hitfull(K):kk=(kco4@np.asarray(K))%7;return bool(np.all(np.any((kk==3)|(kk==4),axis=1)))
def hit9(K):kk=(kco3@np.asarray(K))%7;return bool(np.all(np.any((kk==3)|(kk==4),axis=1)))
K0=np.array([[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]],dtype=np.int64)
t0=time.time();r0=analyze(K0);print('base',{k:r0[k] for k in ('D_size','R2','R_phi','R_J','R_full','E','target','C_full')},'rank',np.linalg.matrix_rank(K0),'hitfull',hitfull(K0),'hit9',hit9(K0[:3,:9]),flush=True)
out={'baseline':{'D':r0['D_size'],'R2':r0['R2'],'R_phi':r0['R_phi'],'R_J':r0['R_J'],'R_full':r0['R_full'],'E':r0['E'],'target':r0['target'],'C_full':r0['C_full'],'rank':int(np.linalg.matrix_rank(K0)),'hitfull':hitfull(K0),'hit9':hit9(K0[:3,:9]),'K':K0.tolist()},'shears_all343':None,'perm':{},'single_edits':{},'wall':None}
# ---------- all343 shears for base K9 via syndrome groups ----------
def groups_for_K9(K9):
    syn=((D9.astype(np.int16)@K9.T.astype(np.int16))%P);codes=syn[:,0].astype(np.int32)+7*syn[:,1].astype(np.int32)+49*syn[:,2].astype(np.int32);g={}
    for c,idx in zip(codes.tolist(),range(len(D9))):g.setdefault(int(c),[]).append(idx)
    return {c:np.array(v,dtype=np.int64) for c,v in g.items()}
def makeD12for(g,s):
    # s tuple3; t=0 group0, t=+1 target -s with d3=(1,1,6), t=-1 target +s d3=(6,6,1)
    allD=[];allW=[]
    for t,d3,target in [(0,(0,0,0),(0,0,0)),(1,(1,1,6),tuple(((-x)%7) for x in s)),(-1,(6,6,1),tuple(s))]:
        code=target[0]+7*target[1]+49*target[2];idx=g.get(code)
        if idx is None:continue
        ds9=D9[idx];d3arr=np.tile(np.array(d3,dtype=np.int8),(len(idx),1));allD.append(np.concatenate([ds9,d3arr],axis=1));allW.append(w9[idx]*(u**3 if t!=0 else 1.0))
    return np.concatenate(allD,axis=0),np.concatenate(allW)
K9base=K0[:3,:9].copy();gb=groups_for_K9(K9base);t1=time.time();shrows=[]
for s1 in range(7):
 for s2 in range(7):
  for s3 in range(7):
   s=(s1,s2,s3);D,wt=makeD12for(gb,s);r=statsD(D,wt);r['s']=list(s);shrows.append(r)
best_shR2=min(shrows,key=lambda r:r['R2']);best_shPhi=min(shrows,key=lambda r:r['R_phi']);basesh=[r for r in shrows if r['s']==[4,2,2]];print('all343 shears done',time.time()-t1,'minR2',best_shR2['R2'],best_shR2['s'],'minPhi',best_shPhi['R_phi'],best_shPhi['s'],'base s',basesh[0]['R2'] if basesh else None,flush=True)
out['shears_all343']={'tested':343,'best_R2':best_shR2,'best_R_phi':best_shPhi,'baseline_s422':basesh[0] if basesh else None,'seconds':time.time()-t1}
# ---------- permutations of D171 baseline ----------
D0=D12[np.all((D12.astype(np.int16)@K0.T.astype(np.int16))%P==0,axis=1)];wt0=w12[np.all((D12.astype(np.int16)@K0.T.astype(np.int16))%P==0,axis=1)]
def evalperm(perm):return statsD(D0[:,perm],wt0)
rng=np.random.default_rng(464646);bestR2={'R2':r0['R2'],'perm':list(range(12))};bestPhi={'R_phi':r0['R_phi'],'perm':list(range(12))}
for t in range(3000):
    perm=rng.permutation(12);r=evalperm(perm)
    if r['R2']<bestR2['R2']:bestR2=dict(r,perm=perm.tolist())
    if r['R_phi']<bestPhi['R_phi']:bestPhi=dict(r,perm=perm.tolist())
print('perm rand done',time.time()-t0,'bestR2',bestR2['R2'],'bestPhi',bestPhi['R_phi'],flush=True)
for target in ('R2','R_phi'):
    cur=bestR2.copy() if target=='R2' else bestPhi.copy();perm=list(cur['perm']);curval=cur[target]
    for it in range(2500):
        j1,j2=rng.choice(12,2,replace=False);p2=perm.copy();p2[j1],p2[j2]=p2[j2],p2[j1];r=evalperm(p2)
        if r[target]<curval-1e-12:
            curval=r[target];perm=p2;cur=dict(r,perm=p2)
            if target=='R2' and r['R2']<bestR2['R2']:bestR2=dict(r,perm=p2)
            if target=='R_phi' and r['R_phi']<bestPhi['R_phi']:bestPhi=dict(r,perm=p2)
    print('perm hill',target,curval,time.time()-t0,flush=True)
for nm,cand in [('best_R2',bestR2),('best_R_phi',bestPhi)]:
    Kp=K0[:,cand['perm']];cand['hitfull']=hitfull(Kp);cand['K']=Kp.tolist()
out['perm']={'random_count':3000,'best_R2':bestR2,'best_R_phi':bestPhi}
# ---------- single-entry edits from D171: all 4x12x6=288, recompute D; hitting/rank ----------
ed=[];t1=time.time();hitcount=0
for i in range(4):
 for j in range(12):
  for v in range(7):
   if v==K0[i,j]:continue
   K=K0.copy();K[i,j]=v
   if np.linalg.matrix_rank(K)<4:continue
   if not hitfull(K):continue
   hitcount+=1;r=analyze(K)
   if r is None:continue
   r['edit']=[i,j,int(v)];ed.append(r)
print('single edits hit/rank',hitcount,'eval',len(ed),'time',time.time()-t1,flush=True)
if ed:
    out['single_edits']={'tested_all':288,'hitting_rank_count':hitcount,'best_R2':min(ed,key=lambda r:r['R2']),'best_R_phi':min(ed,key=lambda r:r['R_phi'])};print('single best R2',out['single_edits']['best_R2']['R2'],'bestPhi',out['single_edits']['best_R_phi']['R_phi'],flush=True)
out['wall']=time.time()-t0;OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT,'wall',time.time()-t0)
