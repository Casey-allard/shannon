#!/usr/bin/env python3
"""Phase90/w4: full-kernel MITM4+5 deep fresh multi-strategy search around n9 Kopt A and tie B."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_n9AB_deep_search.json';P=7;rng=np.random.default_rng(909090);t0=time.time()
KA=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)
KB=np.array([[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]],dtype=np.int64)
seeds={'A':KA,'B':KB}
DL=np.array(list(itertools.product((0,1,6),repeat=4)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=5)),dtype=np.int8);kco=np.array([k for k in itertools.product(range(7),repeat=3) if k!=(0,)*3],dtype=np.int16)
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
def hit(K):
    kk=(kco@np.asarray(K,dtype=np.int16))%P;return int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
def fullD(K):
    K=np.asarray(K,dtype=np.int64)%P;SL=(DL.astype(np.int16)@K[:,:4].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,4:].T.astype(np.int16))%P
    def codes(S):
        c=np.zeros(len(S),dtype=np.int32);m=1
        for j in range(3):c+=S[:,j].astype(np.int32)*m;m*=7
        return c
    cL=codes(SL);cR=codes(((-SR)%P).astype(np.int16));uL,invL,cntL=np.unique(cL,return_inverse=True,return_counts=True);uR,invR,cntR=np.unique(cR,return_inverse=True,return_counts=True);common,iL,iR=np.intersect1d(uL,uR,return_indices=True);oL=np.argsort(invL,kind='stable');oR=np.argsort(invR,kind='stable');sL=np.concatenate([[0],np.cumsum(cntL)]);sR=np.concatenate([[0],np.cumsum(cntR)]);lip=[];rip=[]
    for k in range(len(common)):
        la=oL[sL[iL[k]]:sL[iL[k]+1]];ra=oR[sR[iR[k]]:sR[iR[k]+1]];lip.append(np.repeat(la,len(ra)));rip.append(np.tile(ra,len(la)))
    li=np.concatenate(lip);ri=np.concatenate(rip);D=np.concatenate([DL[li],DR[ri]],axis=1);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
def analyze(K):
    D,w=fullD(K);st=fs.stats_fast(D,w,9);return {'D':len(D),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':st['EC']}
baseA=analyze(KA);hA=hit(KA);rkA=int(np.linalg.matrix_rank(KA));baseB=analyze(KB);hB=hit(KB);rkB=int(np.linalg.matrix_rank(KB));print('baseA D',baseA['D'],'Rphi',baseA['R_phi'],'R2',baseA['R2'],'hitbad',hA,'rank',rkA,flush=True);print('baseB D',baseB['D'],'Rphi',baseB['R_phi'],'R2',baseB['R2'],'hitbad',hB,'rank',rkB,flush=True)
best=dict(baseA,prov='baseline_A',K=KA.tolist());archive=[dict(R_phi=baseA['R_phi'],R2=baseA['R2'],K=KA.tolist(),prov='baseline_A'),dict(R_phi=baseB['R_phi'],R2=baseB['R2'],K=KB.tolist(),prov='baseline_B')];checkpoints=[];counts={'order':0,'gauge':0,'single_edits':0,'sa':0};attempts=0;accepted=0
def save():
    out={'partial':True,'baseline_A':baseA,'baseline_B':baseB,'best':best,'counts':counts,'sa_attempts':attempts,'sa_accepted':accepted,'archive_top12':sorted(archive,key=lambda x:x['R_phi'])[:12],'checkpoints':checkpoints,'wall':time.time()-t0};OUT.write_text(json.dumps(out,indent=1)+'\n')
# orders both seeds: adjacent8+random swaps20 each
for sn,K0 in seeds.items():
    orders=[]
    for i in range(8):
        p=list(range(9));p[i],p[i+1]=p[i+1],p[i];orders.append((f'adj{i}',p))
    for tr in range(20):
        p=list(range(9));i,j=rng.choice(9,2,replace=False);p[i],p[j]=p[j],p[i];orders.append((f'rsw{tr}',p))
    for nm,p in orders:
        r=analyze(K0[:,p]);counts['order']+=1;archive.append({'R_phi':r['R_phi'],'R2':r['R2'],'K':K0[:,p].tolist(),'prov':f'order_{sn}_{nm}'})
        if r['R_phi']<best['R_phi']-1e-12:best=dict(r,prov=f'order_{sn}_{nm}',K=K0[:,p].tolist());print('ORDER IMPROVE',best['R_phi'],sn,nm,flush=True)
print('orders done',counts['order'],'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True);save()
# gauges both:6 each
for sn,K0 in seeds.items():
 for tr in range(6):
    p=list(rng.permutation(9));sgn=rng.choice([1,6],size=9);K=K0[:,p]*sgn[None,:]%P
    if tr%2==0:
        R=np.eye(3,dtype=np.int64)
        for _ in range(3):
            i,j=rng.choice(3,2,replace=False);R[i]=(R[i]+int(rng.integers(1,7))*R[j])%P
        K=rref(R@K)
    r=analyze(K);counts['gauge']+=1;archive.append({'R_phi':r['R_phi'],'R2':r['R2'],'K':K.tolist(),'prov':f'gauge_{sn}_{tr}'})
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r,prov=f'gauge_{sn}_{tr}',K=K.tolist());print('GAUGE IMPROVE',best['R_phi'],sn,tr,flush=True)
print('gauge done',counts['gauge'],'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True);save()
# exhaustive single-entry edits both A,B (324)
for sn,K0 in seeds.items():
 for i in range(3):
  for j in range(9):
   for v in range(7):
    if v==K0[i,j]:continue
    K2=K0.copy();K2[i,j]=v;K2=rref(K2)
    if len(K2)<3 or hit(K2)>0:continue
    r=analyze(K2);counts['single_edits']+=1;archive.append({'R_phi':r['R_phi'],'R2':r['R2'],'K':K2.tolist(),'prov':f'single_{sn}_{i}_{j}_{v}'})
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r,prov=f'single_{sn}_{i}_{j}_{v}',K=K2.tolist());print('SINGLE IMPROVE',best['R_phi'],sn,i,j,v,flush=True)
print('single edits accepted/eval',counts['single_edits'],'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True);save()
# deep SA/ILS 12000 attempts alternating seeds A/B restart every500
Kcur=KA.copy();cur=baseA['R_phi'];seednames=['A','B'];si=0
for it in range(12000):
    if it>0 and it%500==0:
        si=(si+1)%2;Kcur=seeds[seednames[si]].copy();cur=analyze(Kcur)['R_phi']
    attempts+=1;K2=Kcur.copy();typ=rng.random()
    if typ<0.24:
        i=int(rng.integers(0,3));j=int(rng.integers(0,9));K2[i,j]=int(rng.integers(0,7))
    elif typ<0.42:
        for _ in range(2):K2[int(rng.integers(0,3)),int(rng.integers(0,9))]=int(rng.integers(0,7))
    elif typ<0.54:
        for _ in range(3):K2[int(rng.integers(0,3)),int(rng.integers(0,9))]=int(rng.integers(0,7))
    elif typ<0.66:
        j=int(rng.integers(0,9));K2[:,j]=rng.integers(0,7,size=3)
    elif typ<0.76:
        i=int(rng.integers(0,3));K2[i]=rng.integers(0,7,size=9)
    elif typ<0.84:
        K2[int(rng.integers(0,3))]=seeds[rng.choice(seednames)][int(rng.integers(0,3))]
    elif typ<0.90:
        j=int(rng.integers(0,9));K2[:,j]=(K2[:,j]+K2[:,int(rng.integers(0,9))])%P
    elif typ<0.95:
        i,j=rng.choice(3,2,replace=False);K2[i]=(K2[i]+int(rng.integers(1,7))*K2[j])%P
    else:
        j1,j2=rng.choice(9,2,replace=False);K2[:,[j1,j2]]=K2[:,[j2,j1]]
    K2=rref(K2)
    if len(K2)<3 or hit(K2)>0:continue
    accepted+=1;r=analyze(K2);counts['sa']+=1;archive.append({'R_phi':r['R_phi'],'R2':r['R2'],'K':K2.tolist(),'prov':f'sa_{it}'})
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r,prov=f'sa_{it}',K=K2.tolist());print('SA IMPROVE',best['R_phi'],'it',it,'time',round(time.time()-t0,2),flush=True)
    T=0.0006*(1-(it%500)/500)+1e-5;delta=r['R_phi']-cur
    if delta<0 or rng.random()<math.exp(-delta/T):Kcur=K2;cur=r['R_phi']
    if accepted%300==0:
        checkpoints.append({'attempts':attempts,'accepted':accepted,'sa_eval':counts['sa'],'wall':time.time()-t0,'best':best['R_phi']});save();print('SA attempts',attempts,'accepted',accepted,'Rphi',r['R_phi'],'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
print('search done',counts,'attempts',attempts,'accepted',accepted,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
Kb=np.asarray(best['K'],dtype=np.int64);rb=analyze(Kb);badb=hit(Kb);rankb=int(np.linalg.matrix_rank(Kb));print('BEST final',rb['R_phi'],'R2',rb['R2'],'D',rb['D'],'rank',rankb,'hitbad',badb,'wall',time.time()-t0,flush=True)
out={'baseline_A':baseA,'baseline_B':baseB,'baseline_hitbad_A':hA,'baseline_hitbad_B':hB,'baseline_ranks':[rkA,rkB],'best':dict(rb,K=Kb.tolist(),rank=rankb,hitbad=badb,prov=best.get('prov','baseline_A')),'counts':counts,'sa_attempts':attempts,'sa_accepted':accepted,'genuine_below_baseline':rb['R_phi']<0.4189652872167109784-1e-12,'delta_vs_baseline':rb['R_phi']-0.4189652872167109784,'Rphi_le0':rb['R_phi']<=0,'archive_top12':sorted(archive,key=lambda x:x['R_phi'])[:12],'checkpoints':checkpoints,'wall':time.time()-t0,'partial':False,'note':'FULL-KERNEL MITM4+5 D rebuild/stats; full hitting342; seeds A,B; orders/gauges/exhaustive single edits both;12000 SA attempts larger neighborhoods; no D-slicing.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT)
