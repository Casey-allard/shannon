#!/usr/bin/env python3
"""Phase73/w4: full-kernel MITM n21 evolution/order from current D7317 record."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_n21_D7317_evolution.json';P=7;rng=np.random.default_rng(737373)
DL=np.array(list(itertools.product((0,1,6),repeat=10)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=11)),dtype=np.int8)
kco=np.array([k for k in itertools.product(range(7),repeat=7) if k!=(0,)*7],dtype=np.int8)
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
    K=np.asarray(K,dtype=np.int16);bad=0
    for st in range(0,len(kco),50000):
        kk=(kco[st:st+50000].astype(np.int16)@K)%P
        bad+=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
        if bad>0:return False
    return True
def codes7(S):
    c=np.zeros(len(S),dtype=np.int32);m=1
    for j in range(7):c+=S[:,j].astype(np.int32)*m;m*=7
    return c
def fullD(K):
    K=np.asarray(K,dtype=np.int64)%P
    SL=(DL.astype(np.int16)@K[:,:10].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,10:].T.astype(np.int16))%P
    cL=codes7(SL);cR=codes7(((-SR)%P).astype(np.int16))
    uL,invL,cntL=np.unique(cL,return_inverse=True,return_counts=True);uR,invR,cntR=np.unique(cR,return_inverse=True,return_counts=True)
    common,iL,iR=np.intersect1d(uL,uR,return_indices=True)
    if len(common)==0:return None
    orderL=np.argsort(invL,kind='stable');orderR=np.argsort(invR,kind='stable');startsL=np.concatenate([[0],np.cumsum(cntL)]);startsR=np.concatenate([[0],np.cumsum(cntR)])
    lip=[];rip=[]
    for k in range(len(common)):
        la=orderL[startsL[iL[k]]:startsL[iL[k]+1]];ra=orderR[startsR[iR[k]]:startsR[iR[k]+1]]
        lip.append(np.repeat(la,len(ra)));rip.append(np.tile(ra,len(la)))
    li=np.concatenate(lip);ri=np.concatenate(rip)
    D=np.concatenate([DL[li],DR[ri]],axis=1);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
def analyze(K):
    res=fullD(K)
    if res is None:return None
    D,w=res;st=fs.stats_fast(D,w,21);return {'D_size':len(D),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':st['EC']}
# seeds
Knew=np.array([[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],[0,1,0,0,0,2,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],[0,0,1,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],[0,0,0,1,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]],dtype=np.int64)
p70=json.loads((ROOT.parents[2]/'phase70/pod_s_spectral/w4_product_audit/outputs/01_n21_n24_D2069.json').read_text());K6207=np.array(p70['K21'],dtype=np.int64)
p68=json.loads((ROOT.parents[2]/'phase68/pod_s_spectral/w4_product_audit/outputs/02_final_D563_verify.json').read_text());K6193=np.array(p68['K21'],dtype=np.int64)
p63=json.loads((ROOT.parents[2]/'phase63/pod_s_spectral/w4_independent_products/outputs/01_products.json').read_text());K6273=np.array(p63['products']['n21']['K'],dtype=np.int64)
seeds={'n21_D7317_CURRENT':Knew,'n21_D6207_oldproduct':K6207,'n21_D6193_D563K6':K6193,'n21_D6273_D141n9phi':K6273}
# add random column perm seeds of current
for idx in [1,2]:seeds['D7317_permseed'+str(idx)]=Knew[:,rng.permutation(21)]
t0=time.time();seed_info={};best=None;bestR2=None;tested=0;valid=0;unique=set();attempts=0;top=[];checkpoint=[]
for sname,K0 in seeds.items():
    r0=analyze(K0);print('seed',sname,'D',r0['D_size'],'Rphi',r0['R_phi'],'R2',r0['R2'],'hit',hit(K0),'time',round(time.time()-t0,2),flush=True);seed_info[sname]=r0
    K=rref(K0);cur=analyze(K);tested+=1;valid+=1;unique.add(tuple(K.flatten()));top.append({'R_phi':cur['R_phi'],'K':K.tolist(),'provenance':sname})
    if best is None or cur['R_phi']<best['R_phi']-1e-12:best=dict(cur,K=K.tolist(),provenance=sname);print('BEST init',best['R_phi'],flush=True)
    if bestR2 is None or cur['R2']<bestR2['R2']:bestR2=dict(cur,K=K.tolist(),provenance=sname)
    T0=0.0025;steps=35
    for it in range(steps):
        attempts+=1;K2=K.copy();typ=rng.random()
        if typ<0.52:
            i=int(rng.integers(0,7));j=int(rng.integers(0,21));v=int(rng.integers(0,7))
            if v==K2[i,j]:continue
            K2[i,j]=v
        elif typ<0.67:
            for _ in range(2):
                i=int(rng.integers(0,7));j=int(rng.integers(0,21));K2[i,j]=int(rng.integers(0,7))
        elif typ<0.83:
            j1,j2=rng.choice(21,2,replace=False);K2[:,[j1,j2]]=K2[:,[j2,j1]]
        elif typ<0.88:
            j=int(rng.integers(0,21));K2[:,j]=(6*K2[:,j])%7
        elif typ<0.94:
            i=int(rng.integers(0,7));K2[i]=rng.integers(0,7,size=21)
        else:
            other=seeds[rng.choice(list(seeds.keys()))];K2[rng.integers(0,7)]=other[rng.integers(0,7)]
        K2=rref(K2)
        if len(K2)<7:continue
        if not hit(K2):continue
        valid+=1;r=analyze(K2);tested+=1;key=tuple(K2.flatten())
        if key not in unique:unique.add(key);top.append({'R_phi':r['R_phi'],'K':K2.tolist(),'provenance':sname})
        if r['R_phi']<best['R_phi']-1e-12:best=dict(r,K=K2.tolist(),provenance=sname+' mutation');print('IMPROVE Rphi',r['R_phi'],'R2',r['R2'],'D',r['D_size'],'seed',sname,'it',it,'wall',round(time.time()-t0,2),flush=True)
        if bestR2 is None or r['R2']<bestR2['R2']:bestR2=dict(r,K=K2.tolist(),provenance=sname)
        temp=T0*(1-it/steps)+1e-5;delta=r['R_phi']-cur['R_phi']
        if delta<0 or rng.random()<math.exp(-delta/temp):K=K2;cur=dict(r,K=K.tolist())
        # checkpoint every valid10
        if valid%10==0:
            checkpoint.append({'valid':valid,'tested':tested,'wall':time.time()-t0,'best_Rphi':best['R_phi'],'best_D':best['D_size']});OUT.write_text(json.dumps({'partial':True,'checkpoint':checkpoint[-1],'best_Rphi':best,'tested':tested,'valid':valid,'attempts':attempts,'unique':len(unique),'wall':time.time()-t0},indent=1)+'\n')
    print(' done seed',sname,'tested',tested,'valid',valid,'wall',round(time.time()-t0,2),flush=True)
# final validate best/bestR2
for obj in (best,bestR2):
    K=np.array(obj['K'],dtype=np.int64);obj['rank']=int(np.linalg.matrix_rank(K));obj['hitting_bad_823542']=0 if hit(K) else -1;obj['hitfull']=obj['hitting_bad_823542']==0
out={'seeds':seed_info,'attempts':attempts,'tested_total':tested,'valid_hitting_candidates':valid,'unique_subspaces_orders':len(unique),'best_Rphi':best,'best_R2':bestR2,'below_baseline_0.9694505041325705':best['R_phi']<0.9694505041325705-1e-12,'Rphi_delta_vs_baseline':best['R_phi']-0.9694505041325705,'Rphi_le0':best['R_phi']<=0,'checkpoints':checkpoint,'top_archive':sorted(top,key=lambda r:r['R_phi'])[:10],'wall':time.time()-t0,'note':'FULL-KERNEL MITM split10+11 D rebuild per candidate; never D-slice shortcut; only full hitting rank7 valid; single/two-entry, swaps, signs, row replacements,crossover;RREF;anneal.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST Rphi',best['R_phi'],'R2',best['R2'],'D',best['D_size'],'rank',best['rank'],'hitbad',best['hitting_bad_823542'],'tested',tested,'valid',valid,'attempts',attempts,'unique',len(unique),'wall',time.time()-t0);print('wrote',OUT)
