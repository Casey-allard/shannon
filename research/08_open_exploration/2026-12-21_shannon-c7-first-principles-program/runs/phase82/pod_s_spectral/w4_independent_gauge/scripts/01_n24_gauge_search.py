#!/usr/bin/env python3
"""Phase82/w4: full-kernel n24 random-gauge/order/structural mutation search from current D23163."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_n24_gauge_search.json';P=7;rng=np.random.default_rng(828282);t0=time.time()
DL=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int8);DR=DL;kco=np.array([k for k in itertools.product(range(7),repeat=8) if k!=(0,)*8],dtype=np.int16)
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64);L=np.array([1,2,3],dtype=np.int64)
Kbase=np.zeros((8,24),dtype=np.int64);Kbase[:7,:21]=K21;Kbase[7,21:]=L
def rref(K):
    A=np.array(K,dtype=np.int64)%P;m,n=A.shape;rows=0
    for col in range(n):
        piv=None
        for r in range(rows,m):
            if A[r,col]%P!=0:piv=r;break
        if piv is None:continue
        A[[rows,piv]]=A[[piv,rows]];inv=pow(int(A[rows,col]),-1,P);A[rows]=(A[rows]*inv)%P
        for r in range(m):
            if r!=rows and A[r,col]%P!=0:A[r]=(A[r]-A[r,col]*A[rows])%P
        rows+=1
        if rows==m:break
    return A[:rows]
def codes8(S):
    c=np.zeros(len(S),dtype=np.int32);m=1
    for j in range(8):c+=S[:,j].astype(np.int32)*m;m*=7
    return c
def fullD(K):
    K=np.asarray(K,dtype=np.int64)%P;SL=(DL.astype(np.int16)@K[:,:12].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,12:].T.astype(np.int16))%P;cL=codes8(SL);cR=codes8(((-SR)%P).astype(np.int16));uL,invL,cntL=np.unique(cL,return_inverse=True,return_counts=True);uR,invR,cntR=np.unique(cR,return_inverse=True,return_counts=True);common,iL,iR=np.intersect1d(uL,uR,return_indices=True);oL=np.argsort(invL,kind='stable');oR=np.argsort(invR,kind='stable');sL=np.concatenate([[0],np.cumsum(cntL)]);sR=np.concatenate([[0],np.cumsum(cntR)]);lip=[];rip=[]
    for k in range(len(common)):
        la=oL[sL[iL[k]]:sL[iL[k]+1]];ra=oR[sR[iR[k]]:sR[iR[k]+1]];lip.append(np.repeat(la,len(ra)));rip.append(np.tile(ra,len(la)))
    li=np.concatenate(lip);ri=np.concatenate(rip);D=np.concatenate([DL[li],DR[ri]],axis=1);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
def analyze(K):
    D,w=fullD(K);st=fs.stats_fast(D,w,24);return {'D':len(D),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':st['EC']}
def hit_early(K,chunk=5000,full=False):
    K16=np.asarray(K,dtype=np.int16);bad=0
    for st in range(0,len(kco),chunk):
        kk=(kco[st:st+chunk].astype(np.int16)@K16)%P;b=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)));bad+=b
        if b>0 and not full:return bad
    return bad
base=analyze(Kbase);badbase=hit_early(Kbase,50000,full=True);rankbase=int(np.linalg.matrix_rank(Kbase));print('base D',base['D'],'Rphi',base['R_phi'],'R2',base['R2'],'hitbad',badbase,'rank',rankbase,'time',round(time.time()-t0,2),flush=True)
best=dict(base,perm=list(range(24)),prov='current_baseline');archive=[dict(R_phi=base['R_phi'],R2=base['R2'],K=Kbase.tolist(),prov='baseline')];evalorder=0;evalmut=0;attempts=0;accepted=0;checkpoints=[]
# 1) random gauges/orders/signs
for tr in range(40):
    p=list(rng.permutation(24));sgn=rng.choice([1,6],size=24);K=Kbase[:,p]*sgn[None,:]%P
    # optional random row GL gauge (invariant subspace/metrics)
    if tr%3==0:
        R=np.eye(8,dtype=np.int64)
        for _ in range(3):
            i,j=rng.choice(8,2,replace=False);R[i]=(R[i]+int(rng.integers(1,7))*R[j])%P
        K=rref(R@K)
    r=analyze(K);evalorder+=1
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r,perm=p,sgn=sgn.tolist(),prov=f'gauge_{tr}');print('GAUGE IMPROVE',best['R_phi'],tr,flush=True)
    archive.append({'R_phi':r['R_phi'],'R2':r['R2'],'K':K.tolist(),'prov':f'gauge_{tr}'})
    if evalorder%10==0:print('gauge',evalorder,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
print('gauge done evals',evalorder,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
# 2) structural mutation attempts with early hitting filter
Kcur=Kbase.copy()
for it in range(150):
    attempts+=1;K2=Kcur.copy();typ=rng.random()
    if typ<0.35:
        i=int(rng.integers(0,8));j=int(rng.integers(0,24));K2[i,j]=int(rng.integers(0,7))
    elif typ<0.50:
        for _ in range(2):K2[int(rng.integers(0,8)),int(rng.integers(0,24))]=int(rng.integers(0,7))
    elif typ<0.65:
        i=int(rng.integers(0,8));j=int(rng.integers(0,24));K2[i,j]=(K2[i,j]+int(rng.integers(1,7)))%7;K2[i]=(K2[i]+K2[int(rng.integers(0,8))])%7
    elif typ<0.80:
        # column replacement random
        j=int(rng.integers(0,24));K2[:,j]=rng.integers(0,7,size=8)
    elif typ<0.90:
        # multi-column edits random
        for _ in range(3):K2[rng.integers(0,8),rng.integers(0,24)]=int(rng.integers(0,7))
    elif typ<0.95:
        # row replacement/crossover row from Kbase
        K2[int(rng.integers(0,8))]=Kbase[int(rng.integers(0,8))]
    else:
        # lower-left twist random couple entries
        for _ in range(2):K2[rng.integers(0,7),21+rng.integers(0,3)]=int(rng.integers(0,7))
    if np.linalg.matrix_rank(K2)<8:continue
    b=hit_early(K2)
    if b>0:continue
    accepted+=1;r=analyze(K2);evalmut+=1;archive.append({'R_phi':r['R_phi'],'R2':r['R2'],'K':K2.tolist(),'prov':f'mut_{it}'})
    if r['R_phi']<best['R_phi']-1e-12:
        best=dict(r,prov=f'mut_{it}',K=K2.tolist());print('MUT IMPROVE',best['R_phi'],'it',it,'time',round(time.time()-t0,2),flush=True);archive.append({'R_phi':r['R_phi'],'R2':r['R2'],'K':K2.tolist(),'prov':f'best_mut_{it}'})
    if it%25==0:checkpoints.append({'it':it,'attempts':attempts,'accepted':accepted,'evalmut':evalmut,'wall':time.time()-t0,'best':best['R_phi']});print('mut',it,'accepted',accepted,'evalmut',evalmut,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
print('mut done attempts',attempts,'accepted',accepted,'evalmut',evalmut,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
# validate best
if 'K' in best:Kb=np.array(best['K'],dtype=np.int64);badb=hit_early(Kb,20000,full=True);rankb=int(np.linalg.matrix_rank(Kb));bstd=fs.stats_fast(fullD(Kb)[0],fullD(Kb)[1],24) if False else None
else:Kb=Kbase[:,best.get('perm',list(range(24)))];badb=hit_early(Kb,50000,full=True);rankb=int(np.linalg.matrix_rank(Kb))
out={'baseline':base,'baseline_hitbad':badbase,'baseline_rank':rankbase,'best_Rphi':best,'best_K':Kb.tolist(),'best_rank':rankb,'best_hitbad_5764800':badb,'genuine_below_baseline':best['R_phi']<base['R_phi']-1e-12,'delta_vs_baseline':best['R_phi']-base['R_phi'],'eval_order':evalorder,'eval_mutations_accepted':evalmut,'mutation_attempts':attempts,'accepted':accepted,'archive_top20':sorted(archive,key=lambda r:r['R_phi'])[:20],'checkpoints':checkpoints,'wall':time.time()-t0,'note':'FULL-KERNEL MITM split12+12 D rebuild + full D/hitting/rank; random rowGL/column perm/sign gauge and structural mutation attempts with early full hitting filter; no D-slicing.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST',best['R_phi'],'prov',best['prov'],'rank',rankb,'bad',badb,'evals',evalorder+evalmut,'wall',time.time()-t0);print('wrote',OUT)
