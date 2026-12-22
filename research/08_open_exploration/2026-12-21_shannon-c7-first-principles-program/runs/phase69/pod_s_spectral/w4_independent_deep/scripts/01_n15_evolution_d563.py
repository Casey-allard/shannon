#!/usr/bin/env python3
"""Phase65/w4: independent n15 global anneal/evolution and order search."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py'
spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_n15_evolution_d563.json';P=7;rng=np.random.default_rng(696969)
DL=np.array(list(itertools.product((0,1,6),repeat=7)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=8)),dtype=np.int8)
kco5=np.array([k for k in itertools.product(range(7),repeat=5) if k!=(0,)*5],dtype=np.int16)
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
    K=np.asarray(K,dtype=np.int64);kk=(kco5@K)%P;return bool(np.all(np.any((kk==3)|(kk==4),axis=1)))
def analyze(K):
    K=np.array(K,dtype=np.int64)%P
    SL=(DL.astype(np.int16)@K[:,:7].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,7:].T.astype(np.int16))%P
    # encode left syndromes base7
    codesL=np.zeros(len(SL),dtype=np.int32);mult=1
    for j in range(5):codesL+=SL[:,j].astype(np.int32)*mult;mult*=7
    codesR=np.zeros(len(SR),dtype=np.int32);mult=1
    for j in range(5):codesR+=SR[:,j].astype(np.int32)*mult;mult*=7
    d={}
    for idx,c in enumerate(codesL.tolist()):d.setdefault(c,[]).append(idx)
    li=[];ri=[]
    for j,c in enumerate(codesR.tolist()):
        need=(16807-c-1)%16807 if False else None
        # negative code digitwise: compute from SR digits directly
        t=(-SR[j])%P;nc=0;mult=1
        for x in t:nc+=int(x)*mult;mult*=7
        arr=d.get(nc)
        if arr:
            for i in arr:li.append(i);ri.append(j)
    if not li:return None
    D=np.concatenate([DL[np.array(li,dtype=np.int64)],DR[np.array(ri,dtype=np.int64)]],axis=1);wt=np.sum(D!=0,axis=1);w=np.array([u**int(x) for x in wt]);st=fs.stats_fast(D,w,15)
    return {'D_size':len(D),'R2':float(st['R2']),'R_phi':float(st['R_phi']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':st['EC']}
# seeds
Knew=np.array([[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]],dtype=np.int64)
Kprev=np.array([[1,0,0,0,2,2,0,0,0,3,0,0,0,0,0],[0,1,0,0,0,0,2,5,4,0,0,4,0,0,0],[0,0,1,0,0,0,4,0,5,0,0,0,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]],dtype=np.int64)
KoldD141=np.array([[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0],[6,6,1,0,0,0,2,4,4,2,0,3,0,0,0],[0,0,0,0,0,1,0,0,3,0,0,2,0,0,0],[2,2,4,1,2,2,1,2,4,0,3,6,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]],dtype=np.int64)
D153old=np.array([[1,0,0,0,4,0,3,2,3,0,0,1,0,0,0],[0,1,0,0,2,0,3,1,6,2,0,4,0,0,0],[0,0,1,0,0,2,0,2,0,0,3,0,0,0,0],[0,0,0,1,0,0,5,0,3,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]],dtype=np.int64)
D149=np.array([[4,5,0,2,5,1,1,3,4,4,0,0,0,0,0],[5,3,4,5,5,6,5,3,1,2,0,0,0,0,0],[0,0,0,0,0,0,1,2,3,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,1,2,3,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]],dtype=np.int64)
D171=np.array([[4,5,0,5,2,1,1,3,4,4,0,0,0,0,0],[5,3,4,5,5,6,5,3,1,2,0,0,0,0,0],[0,0,0,0,0,0,1,2,3,2,0,0,0,0,0],[0,0,0,0,0,0,5,0,0,1,2,3,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]],dtype=np.int64)
K6r=np.array([[0,2,0,6,4,0],[2,2,6,0,2,4]],dtype=np.int64);Kstar=np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]],dtype=np.int64)
def plusline(M):
    K=np.zeros((M.shape[0]+1,15),dtype=np.int64);K[:M.shape[0],:12]=M;K[-1,12:]=[1,2,3];return K
K6r2=plusline(np.block([[K6r,np.zeros((2,6),dtype=np.int64)],[np.zeros((2,6),dtype=np.int64),K6r]]));Kstarsq=plusline(np.block([[Kstar,np.zeros((2,6),dtype=np.int64)],[np.zeros((2,6),dtype=np.int64),Kstar]]))
seeds={'n15_NEW_D563':Knew,'n15_D539':Kprev,'n15_D451':KoldD141,'n15_D153old':D153old,'n15_D149':D149,'n15_D171':D171,'n15_K6r2':K6r2,'n15_Kstarsq':Kstarsq}
for pj in [3,5,7]:
    pp=rng.permutation(15);seeds['n15_NEW_D563_perm'+str(pj)]=Knew[:,pp]
t0=time.time();records=[];tested=0;valid=0;unique=set();best=None;bestR2=None;seed_info={}
for sname,K0 in seeds.items():
    r0=analyze(K0);print('seed',sname,'D',r0['D_size'],'Rphi',r0['R_phi'],'R2',r0['R2'],'hit',hit(K0),flush=True);seed_info[sname]=r0
    for restart in range(2):
        K=rref(K0);cur=analyze(K);cur['K']=K.tolist();tested+=1;valid+=1;unique.add(tuple(K.flatten()))
        T0=0.0025;steps=90
        for it in range(steps):
            K2=K.copy();typ=rng.random()
            if typ<0.55:
                i=int(rng.integers(0,5));j=int(rng.integers(0,15));v=int(rng.integers(0,7))
                if v==K2[i,j]:continue
                K2[i,j]=v
            elif typ<0.70:
                for _ in range(2):
                    i=int(rng.integers(0,5));j=int(rng.integers(0,15));K2[i,j]=int(rng.integers(0,7))
            elif typ<0.86:
                j1,j2=rng.choice(15,2,replace=False);K2[:,[j1,j2]]=K2[:,[j2,j1]]
            elif typ<0.91:
                j=int(rng.integers(0,15));K2[:,j]=(6*K2[:,j])%7
            elif typ<0.96:
                i=int(rng.integers(0,5));K2[i]=rng.integers(0,7,size=15)
            else:
                other=seeds[rng.choice(list(seeds.keys()))];K2[rng.integers(0,5)]=other[rng.integers(0,5)]
            K2=rref(K2)
            if len(K2)<5:continue
            if not hit(K2):continue
            valid+=1;r=analyze(K2);tested+=1;key=tuple(K2.flatten())
            if key not in unique:unique.add(key);records.append(dict(r,K=K2.tolist(),meta='mutation',seed=sname))
            if best is None or r['R_phi']<best['R_phi']-1e-13:best=dict(r,K=K2.tolist(),meta='best',seed=sname);print('IMPROVE Rphi',r['R_phi'],'R2',r['R2'],'D',r['D_size'],'it',it,'wall',round(time.time()-t0,2),flush=True)
            if bestR2 is None or r['R2']<bestR2['R2']:bestR2=dict(r,K=K2.tolist(),seed=sname)
            temp=T0*(1-it/steps)+1e-5;delta=r['R_phi']-cur['R_phi']
            if delta<0 or rng.random()<math.exp(-delta/temp):K=K2;cur=dict(r,K=K.tolist())
        print(' restart done',sname,'tested',tested,'valid',valid,'wall',round(time.time()-t0,2),flush=True)
# validate best
Kb=np.array(best['K'],dtype=np.int64);kk=(kco5@Kb)%P;best['rank']=int(np.linalg.matrix_rank(Kb));best['hitting_bad_16806']=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)));best['hitfull']=best['hitting_bad_16806']==0
Kbr=np.array(bestR2['K'],dtype=np.int64);kkb=(kco5@Kbr)%P;bestR2['rank']=int(np.linalg.matrix_rank(Kbr));bestR2['hitting_bad_16806']=int(np.sum(~np.any((kkb==3)|(kkb==4),axis=1)));bestR2['hitfull']=bestR2['hitting_bad_16806']==0
out={'seeds':seed_info,'tested_total':tested,'valid_hitting_candidates':valid,'unique_subspaces_orders':len(unique),'best_Rphi':best,'best_R2':bestR2,'below_baseline_0.6874849560509868':best['R_phi']<0.6874849560509868-1e-12,'Rphi_delta_vs_baseline':best['R_phi']-0.6874849560509868,'Rphi_le0':best['R_phi']<=0,'wall':time.time()-t0,'note':'evolutionary n15 search MITM evaluator; single/two-entry, swaps, signs, row repl, crossover; RREF; annealing; only hitting rank5 valid.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST Rphi',best['R_phi'],'R2',best['R2'],'D',best['D_size'],'rank',best['rank'],'badtotal',best['hitting_bad_16806'],'tested',tested,'unique',len(unique),'wall',time.time()-t0);print('wrote',OUT)
