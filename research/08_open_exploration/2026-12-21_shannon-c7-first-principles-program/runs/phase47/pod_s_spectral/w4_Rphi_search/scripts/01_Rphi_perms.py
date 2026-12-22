#!/usr/bin/env python3
"""Phase47/w4: targeted R_phi permutation search on n12 seeds and tensors, n9 seed."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_Rphi_perms.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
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
    return {'D_size':int(len(dl)),'R2':float(np.sum(El)-target),'R_phi':float(np.sum(Ep)-target),'R_J':float(-np.sum(np.log(EC))-target),'R_full':-math.log(Cfull)-target,'E':E,'target':target,'C_full':Cfull}
Dcache={}
def getD12(K):
    if 12 not in Dcache:
        D=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int8);aa=np.sum(D!=0,axis=1);wt=(u**aa).astype(float);Dcache[12]=(D,aa,wt)
    D,aa,wtall=Dcache[12];K=np.asarray(K,dtype=np.int64)%P;mask=np.all((D.astype(np.int16)@K.T.astype(np.int16))%P==0,axis=1);return D[mask],wtall[mask],mask
def getD9(K):
    D=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int8);wt=(u**np.sum(D!=0,axis=1)).astype(float);mask=np.all((D.astype(np.int16)@np.asarray(K,dtype=np.int64).T.astype(np.int16))%P==0,axis=1);return D[mask],wt[mask]
t0=time.time();rng=np.random.default_rng(474747)
# seeds
bestRphiK=[[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]]
D149=[[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]]
D171=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]
K6r=[[0,2,0,6,4,0],[2,2,6,0,2,4]]
K6star=[[0,2,3,1,1,0],[1,5,3,2,0,2]]
def blockdiag(blocks):
    rows=[];n=sum(len(b[0]) for b in blocks)
    for B in blocks:
        m=len(B);w=len(B[0]);off=0
        # not generic offset; handled separately below
    return rows
def make_tensor(K6a,K6b):
    K=np.zeros((4,12),dtype=np.int64);K[:2,:6]=K6a;K[2:,6:]=K6b;return K
K12Rr=make_tensor(K6r,K6r);K12StarR=make_tensor(K6star,K6r);K12Rstar=make_tensor(K6r,K6star);K12Star2=make_tensor(K6star,K6star)
K9phi=[[1,0,5,0,4,0,1,2,5],[6,1,3,1,5,4,6,5,5],[1,2,0,3,0,0,0,0,0]] # Phase31 best Rphi .42968? Actually K in Phase30 best? use phase30 K
K9phi=[[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]]
out={'n12_seeds':{},'n9_seed':{},'wall':None};bestglobal=None
for name,K in [('best_Rphi_phase29',bestRphiK),('D149_witness',D149),('D171',D171),('tensor_Rphimin2',K12Rr),('tensor_Kstar_Rphimin',K12StarR),('tensor_Rphimin_Kstar',K12Rstar),('tensor_Kstar2',K12Star2)]:
    K=np.array(K,dtype=np.int64);D,wt,mask=getD12(K);D=np.asarray(D);wt=np.asarray(wt);r0=statsD(D,wt);print(name,'D',len(D),'Rphi',r0['R_phi'],'R2',r0['R2'],flush=True)
    best={'R_phi':r0['R_phi'],'R2':r0['R2'],'perm':list(range(12)),'base':r0};N=len(D)
    # random perms
    for t in range(500):
        perm=rng.permutation(12);r=statsD(D[:,perm],wt)
        if r['R_phi']<best['R_phi']:best=dict(r,perm=perm.tolist(),base=r0)
    # swap hillclimb Rphi
    perm=list(best['perm']);cur=r0['R_phi'] if best['perm']==list(range(12)) else best['R_phi'];cur=best['R_phi']
    for it in range(1200):
        j1,j2=rng.choice(12,2,replace=False);p2=perm.copy();p2[j1],p2[j2]=p2[j2],p2[j1];r=statsD(D[:,p2],wt)
        if r['R_phi']<cur-1e-12:
            cur=r['R_phi'];perm=p2;best=dict(r,perm=p2,base=r0)
    best['Kperm']=K[:,best['perm']].tolist();best['hitfull_known']=True;out['n12_seeds'][name]={'base':r0,'best':best,'D':N,'tested':500+1200};print(' best',name,'Rphi',best['R_phi'],'R2',best['R2'],'perm',best['perm'],'wall',round(time.time()-t0,2),flush=True)
    if bestglobal is None or best['R_phi']<bestglobal['R_phi']:bestglobal=best.copy();bestglobal['seed']=name
# n9 best Rphi seed permutation search
K9=np.array(K9phi,dtype=np.int64);D9,wt9=getD9(K9);r0=statsD(D9,wt9);best={'R_phi':r0['R_phi'],'R2':r0['R2'],'perm':list(range(9)),'base':r0}
print('n9 seed','D',len(D9),'Rphi',r0['R_phi'],'R2',r0['R2'],flush=True)
for t in range(1500):
    perm=rng.permutation(9);r=statsD(D9[:,perm],wt9)
    if r['R_phi']<best['R_phi']:best=dict(r,perm=perm.tolist(),base=r0)
perm=list(best['perm']);cur=best['R_phi']
for it in range(2000):
    j1,j2=rng.choice(9,2,replace=False);p2=perm.copy();p2[j1],p2[j2]=p2[j2],p2[j1];r=statsD(D9[:,p2],wt9)
    if r['R_phi']<cur-1e-12:cur=r['R_phi'];perm=p2;best=dict(r,perm=p2,base=r0)
best['Kperm']=K9[:,best['perm']].tolist();out['n9_seed']={'base':r0,'best':best,'D':len(D9),'tested':3500};print('n9 best Rphi',best['R_phi'],'R2',best['R2'],'perm',best['perm'],flush=True)
if best['R_phi']<bestglobal['R_phi']:bestglobal=best.copy();bestglobal['seed']='n9_seed'
out['best_global']=bestglobal;out['below_n9_0.429682791149']=bestglobal['R_phi']<0.429682791149;out['Rphi_le0']=bestglobal['R_phi']<=0;out['wall']=time.time()-t0;OUT.write_text(json.dumps(out,indent=2)+'\n');print('GLOBAL best Rphi',bestglobal['R_phi'],'R2',bestglobal['R2'],'seed',bestglobal.get('seed'),'wall',time.time()-t0);print('wrote',OUT)
