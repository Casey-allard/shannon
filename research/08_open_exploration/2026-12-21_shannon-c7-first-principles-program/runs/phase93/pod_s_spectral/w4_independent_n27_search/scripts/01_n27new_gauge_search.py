#!/usr/bin/env python3
"""Phase93/w4: fresh full-kernel MITM13+14 n27 gauge/order + structural mutation search around n18D2069+n9KoptD47."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_n27new_gauge_search.json';P=7;rng=np.random.default_rng(939393);t0=time.time()
K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
K9=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)
Kbase=np.zeros((9,27),dtype=np.int64);Kbase[:6,:18]=K18;Kbase[6:,18:]=K9
DL=np.array(list(itertools.product((0,1,6),repeat=13)),dtype=np.float32);DR=np.array(list(itertools.product((0,1,6),repeat=14)),dtype=np.float32);print('halves',len(DL),len(DR),round(time.time()-t0,2),flush=True)
def codes9(S):
    c=np.zeros(len(S),dtype=np.int32);m=1
    for j in range(9):c+=S[:,j].astype(np.int32)*m;m*=7
    return c
def fullD(K):
    K=np.asarray(K,dtype=np.int64)%P;Kf=K.astype(np.float32);SL=(DL@Kf[:,:13].T).astype(np.int16)%P;SR=(DR@Kf[:,13:].T).astype(np.int16)%P
    cL=codes9(SL);cR=codes9(((-SR).astype(np.int16)%P));uL,invL,cntL=np.unique(cL,return_inverse=True,return_counts=True);uR,invR,cntR=np.unique(cR,return_inverse=True,return_counts=True);common,iL,iR=np.intersect1d(uL,uR,return_indices=True);oL=np.argsort(invL,kind='stable');oR=np.argsort(invR,kind='stable');sL=np.concatenate([[0],np.cumsum(cntL)]);sR=np.concatenate([[0],np.cumsum(cntR)]);lip=[];rip=[]
    for k in range(len(common)):
        la=oL[sL[iL[k]]:sL[iL[k]+1]];ra=oR[sR[iR[k]]:sR[iR[k]+1]];lip.append(np.repeat(la,len(ra)));rip.append(np.tile(ra,len(la)))
    li=np.concatenate(lip);ri=np.concatenate(rip);D=np.concatenate([DL[li],DR[ri]],axis=1).astype(np.int8);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
def analyze(K):
    D,w=fullD(K);st=fs.stats_fast(D,w,27);return {'D':len(D),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':st['EC']}
def hit_chunks(K,chunk=1000000,full=False):
    Kf=np.asarray(K,dtype=np.float32);bad=0;total=7**9;start=1
    while start<total:
        end=min(total,start+chunk);idx=np.arange(start,end,dtype=np.int64);digits=np.empty((len(idx),9),dtype=np.float32);x=idx.copy()
        for j in range(8,-1,-1):digits[:,j]=(x%7).astype(np.float32);x//=7
        kk=(digits@Kf)%7;b=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)));bad+=b
        if b>0 and not full:return bad
        start=end
    return bad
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
base=analyze(Kbase);rankbase=int(np.linalg.matrix_rank(Kbase));print('BASELINE D',base['D'],'Rphi',base['R_phi'],'R2',base['R2'],'rank',rankbase,'time',round(time.time()-t0,2),flush=True)
best=dict(base,prov='baseline',K=Kbase.tolist());archive=[dict(R_phi=base['R_phi'],R2=base['R2'],K=Kbase.tolist(),prov='baseline')];counts={'gauge':0,'mutation_attempts':0,'mutation_hitting_full':0};checkpoints=[]
def save(partial=True):
    out={'partial':partial,'baseline':base,'baseline_rank':rankbase,'best':best,'best_K':np.asarray(best.get('K',Kbase.tolist())).tolist(),'counts':counts,'archive_top10':sorted(archive,key=lambda r:r['R_phi'])[:10],'checkpoints':checkpoints,'wall':time.time()-t0,'note':'FULL-KERNEL MITM split13+14 D rebuild; full hitting early/full; no D-slicing; Phase92 exact_dp bug NOT used.'};OUT.write_text(json.dumps(out,indent=1)+'\n')
def report(partial=True):save(partial)
report(True)
# gauge/order candidates: random rowGL9/permutation/signs; order/column permutations preserve rank/hitting/D size
for tr in range(12):
    p=list(rng.permutation(27));sgn=rng.choice([1,6],size=27);K=Kbase[:,p]*sgn[None,:]%P
    if tr%2==0:
        R=np.eye(9,dtype=np.int64)
        for _ in range(3):
            i,j=rng.choice(9,2,replace=False);R[i]=(R[i]+int(rng.integers(1,7))*R[j])%P
        K=rref(R@K)
    r=analyze(K);counts['gauge']+=1;archive.append({'R_phi':r['R_phi'],'R2':r['R2'],'K':K.tolist(),'prov':f'gauge_{tr}'})
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r,prov=f'gauge_{tr}',K=K.tolist());print('GAUGE IMPROVE',best['R_phi'],tr,flush=True)
    print('gauge',counts['gauge'],'Rphi',r['R_phi'],'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True);report(True)
# structural mutations attempts50; early chunks; accepted full hitting check40M + fullD/stats
for it in range(50):
    counts['mutation_attempts']+=1;K2=Kbase.copy();typ=rng.random()
    if typ<0.30:
        i=int(rng.integers(0,9));j=int(rng.integers(0,27));K2[i,j]=int(rng.integers(0,7))
    elif typ<0.48:
        for _ in range(2):K2[int(rng.integers(0,9)),int(rng.integers(0,27))]=int(rng.integers(0,7))
    elif typ<0.62:
        j=int(rng.integers(0,27));K2[:,j]=rng.integers(0,7,size=9)
    elif typ<0.74:
        i=int(rng.integers(0,9));K2[i]=rng.integers(0,7,size=27)
    elif typ<0.84:
        K2[int(rng.integers(0,9))]=Kbase[int(rng.integers(0,9))]
    elif typ<0.92:
        for _ in range(2):K2[int(rng.integers(0,9)),int(rng.integers(18,27))]=(K2[int(rng.integers(0,9)),int(rng.integers(18,27))]+int(rng.integers(1,7)))%P
    else:
        i,j=rng.choice(9,2,replace=False);K2[i]=(K2[i]+int(rng.integers(1,7))*K2[j])%P
    K2=rref(K2)
    if len(K2)<9 or np.linalg.matrix_rank(K2)<9:continue
    b=hit_chunks(K2,chunk=100000,full=False)
    if b>0:continue
    counts['mutation_hitting_full']+=1
    # full hitting verify all40,353,606 nonzero tuples
    bf=hit_chunks(K2,chunk=1000000,full=True)
    if bf>0:continue
    r=analyze(K2);archive.append({'R_phi':r['R_phi'],'R2':r['R2'],'K':K2.tolist(),'prov':f'mut_{it}'})
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r,prov=f'mut_{it}',K=K2.tolist());print('MUT IMPROVE',best['R_phi'],'it',it,flush=True)
    print('mut',it,'full_hit',bf,'Rphi',r['R_phi'],'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True);checkpoints.append({'it':it,'full_hit':bf,'Rphi':r['R_phi'],'best':best['R_phi'],'wall':time.time()-t0});report(True)
    if counts['mutation_hitting_full']>=3:break
print('search done counts',counts,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
Kb=np.asarray(best.get('K',Kbase.tolist()),dtype=np.int64);rb=analyze(Kb);rankb=int(np.linalg.matrix_rank(Kb));print('final full hit baseline start',flush=True);badbase=hit_chunks(Kbase,chunk=1000000,full=True);print('baseline full hitbad',badbase,'time',round(time.time()-t0,2),flush=True);print('best full hit start',flush=True);badb=hit_chunks(Kb,chunk=1000000,full=True);print('best hitbad',badb,'rank',rankb,'time',round(time.time()-t0,2),flush=True)
out={'baseline':base,'baseline_rank':rankbase,'baseline_hitbad_full':badbase,'best':dict(rb,K=Kb.tolist(),rank=rankb,hitbad_full=badb,prov=best.get('prov','baseline')),'counts':counts,'genuine_below_baseline':rb['R_phi']<1.2391139908767391443-1e-12,'delta_vs_baseline':rb['R_phi']-1.2391139908767391443,'Rphi_le0':rb['R_phi']<=0,'archive_top10':sorted(archive,key=lambda r:r['R_phi'])[:10],'checkpoints':checkpoints,'wall':time.time()-t0,'partial':False,'note':'FULL-KERNEL MITM split13+14 D rebuild; full hitting all7^9-1=40353606 on accepted/baseline/best; gauge/order and structural search; no D-slicing; Phase92 exact_dp bug not used.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST',rb['R_phi'],'rank',rankb,'bad',badb,'wall',time.time()-t0);print('wrote',OUT)
