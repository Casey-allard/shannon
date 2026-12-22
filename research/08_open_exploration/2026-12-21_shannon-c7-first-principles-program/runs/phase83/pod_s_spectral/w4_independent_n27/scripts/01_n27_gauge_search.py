#!/usr/bin/env python3
"""Phase83/w4: full-kernel MITM split13+14 n27 random-gauge/order/structural mutation search from D84931."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_n27_gauge_search.json';P=7;rng=np.random.default_rng(838383);t0=time.time()
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64);Kbase=np.zeros((9,27),dtype=np.int64);Kbase[:7,:21]=K21;Kbase[7:,21:]=K6
# precompute D13,D14 float32 for fast matmul
DL=np.array(list(itertools.product((0,1,6),repeat=13)),dtype=np.float32);DR=np.array(list(itertools.product((0,1,6),repeat=14)),dtype=np.float32);print('precompute D halves',len(DL),len(DR),'memMB',round((DL.nbytes+DR.nbytes)/1e6,1),'time',round(time.time()-t0,2),flush=True)
def codes9(S):
    c=np.zeros(len(S),dtype=np.int32);m=1
    for j in range(9):c+=S[:,j].astype(np.int32)*m;m*=7
    return c
def fullD(K):
    K=np.asarray(K,dtype=np.int64)%P;Kf=K.astype(np.float32);SL=(DL@Kf[:,:13].T).astype(np.int16)%P;SR=(DR@Kf[:,13:].T).astype(np.int16)%P
    cL=codes9(SL);cR=codes9(((-SR).astype(np.int16)%P));oL=np.argsort(cL,kind='stable');cLs=cL[oL];uL,starts,cntL=np.unique(cLs,return_index=True,return_counts=True)
    pos=np.searchsorted(uL,cR);valid=pos<len(uL);valid &= (uL[np.minimum(pos,len(uL)-1)]==cR) if len(uL)>0 else False
    matched=np.nonzero(valid)[0];ps=pos[matched];counts=cntL[ps];li_base=starts[ps];ri=np.repeat(matched,counts);cum=np.cumsum(counts);offs=np.arange(len(ri),dtype=np.int64)-np.repeat(cum-counts,counts);li=np.repeat(li_base,counts)+offs
    D=np.concatenate([DL[oL[li]],DR[ri]],axis=1).astype(np.int8);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
def analyze(K):
    D,w=fullD(K);st=fs.stats_fast(D,w,27);return {'D':len(D),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':st['EC']}
def hit_chunks(K,chunk=200000,full=False):
    Kf=np.asarray(K,dtype=np.float32);bad=0;total=7**9;start=1
    while start<total:
        end=min(total,start+chunk);idx=np.arange(start,end,dtype=np.int64);digits=np.empty((len(idx),9),dtype=np.float32)
        x=idx.copy()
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
best=dict(base,perm=list(range(27)),prov='current_baseline');archive=[dict(R_phi=base['R_phi'],R2=base['R2'],K=Kbase.tolist(),prov='baseline')];evalorder=0;evalmut=0;attempts=0;accepted=0;checkpoints=[]
def save():
    out={'baseline':base,'baseline_rank':rankbase,'best_Rphi':best,'best_K':np.asarray(best.get('K',Kbase[:,best['perm']].tolist())).tolist(),'archive_top15':sorted(archive,key=lambda r:r['R_phi'])[:15],'eval_order':evalorder,'eval_mutations_accepted':evalmut,'mutation_attempts':attempts,'accepted':accepted,'checkpoints':checkpoints,'partial':True,'wall':time.time()-t0,'note':'FULL-KERNEL MITM split13+14 D rebuild each accepted candidate; rowGL/order gauge and structural mutation attempts; full hitting verification on baseline/accepted best; no D-slicing.'}
    OUT.write_text(json.dumps(out,indent=1)+'\n')
# gauge/order candidates
for tr in range(10):
    p=list(rng.permutation(27));sgn=rng.choice([1,6],size=27);K=Kbase[:,p]*sgn[None,:]%P
    if tr%2==0:
        R=np.eye(9,dtype=np.int64)
        for _ in range(3):
            i,j=rng.choice(9,2,replace=False);R[i]=(R[i]+int(rng.integers(1,7))*R[j])%P
        K=rref(R@K)
    r=analyze(K);evalorder+=1;archive.append({'R_phi':r['R_phi'],'R2':r['R2'],'K':K.tolist(),'prov':f'gauge_{tr}'})
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r,prov=f'gauge_{tr}',K=K.tolist());print('GAUGE IMPROVE',best['R_phi'],tr,flush=True)
    print('gauge',evalorder,'Rphi',r['R_phi'],'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True);save()
# structural mutations with early hitting filter
for it in range(80):
    attempts+=1;K2=Kbase.copy();typ=rng.random()
    if typ<0.35:
        i=int(rng.integers(0,9));j=int(rng.integers(0,27));K2[i,j]=int(rng.integers(0,7))
    elif typ<0.52:
        for _ in range(2):K2[int(rng.integers(0,9)),int(rng.integers(0,27))]=int(rng.integers(0,7))
    elif typ<0.68:
        j=int(rng.integers(0,27));K2[:,j]=rng.integers(0,7,size=9)
    elif typ<0.82:
        i=int(rng.integers(0,9));K2[i]=rng.integers(0,7,size=27)
    elif typ<0.92:
        K2[int(rng.integers(0,9))]=Kbase[int(rng.integers(0,9))]
    else:
        for _ in range(2):K2[int(rng.integers(0,9)),int(rng.integers(0,27))]=(K2[int(rng.integers(0,9)),int(rng.integers(0,27))]+1)%7
    if np.linalg.matrix_rank(K2)<9:continue
    b=hit_chunks(K2,chunk=100000)
    if b>0:continue
    accepted+=1;r=analyze(K2);evalmut+=1;archive.append({'R_phi':r['R_phi'],'R2':r['R2'],'K':K2.tolist(),'prov':f'mut_{it}'})
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r,prov=f'mut_{it}',K=K2.tolist());print('MUT IMPROVE',best['R_phi'],'it',it,flush=True)
    print('mut accepted',it,'evalmut',evalmut,'Rphi',r['R_phi'],'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True);save()
    if evalorder+evalmut>=28:break
print('search done evalorder',evalorder,'evalmut',evalmut,'attempts',attempts,'accepted',accepted,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
# final full hitting baseline & best (baseline known theorem; running full check baseline to satisfy exact full count if feasible)
print('full hitting baseline start',flush=True);badbase=hit_chunks(Kbase,chunk=1000000,full=True);print('baseline full hitbad',badbase,'time',round(time.time()-t0,2),flush=True)
Kb=np.array(best.get('K',Kbase[:,best['perm']].tolist()),dtype=np.int64);rankb=int(np.linalg.matrix_rank(Kb));print('best full hitting start',flush=True);badb=hit_chunks(Kb,chunk=1000000,full=True);print('best hitbad',badb,'rank',rankb,'time',round(time.time()-t0,2),flush=True)
out={'baseline':base,'baseline_rank':rankbase,'baseline_hitbad_full':badbase,'best_Rphi':best,'best_K':Kb.tolist(),'best_rank':rankb,'best_hitbad_full':badb,'genuine_below_baseline':best['R_phi']<1.2437452145094772-1e-12,'delta_vs_lead_baseline':best['R_phi']-1.2437452145094772,'eval_order':evalorder,'eval_mutations_accepted':evalmut,'mutation_attempts':attempts,'accepted':accepted,'archive_top15':sorted(archive,key=lambda r:r['R_phi'])[:15],'checkpoints':checkpoints,'wall':time.time()-t0,'partial':False,'note':'FULL-KERNEL MITM split13+14 D rebuild each accepted candidate; full hitting checks over all7^9-1=40,353,606 tuples baseline+best; no D-slicing.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST',best['R_phi'],'prov',best['prov'],'rank',rankb,'bad',badb,'wall',time.time()-t0);print('wrote',OUT)
