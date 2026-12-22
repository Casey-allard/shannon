#!/usr/bin/env python3
"""Phase44/w4: n21 block-triangular twist K12bestR2 -> K9bestR2; general MITM evaluator."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P36=ROOT.parents[2]/'phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36);p36=importlib.util.module_from_spec(spec);spec.loader.exec_module(p36)
OUT=ROOT/'outputs'/'02_n21_twist.json';P=7;U1=p36.U1
K6star=np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]],dtype=np.int64)
order=[6,9,7,0,8,3,4,5,2,11,10,1]
K12=np.zeros((4,12),dtype=np.int64);K12[:2,:6]=K6star;K12[2:,6:]=K6star;K12=K12[:,order]
K9=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
def makeK(phi):
    K=np.zeros((7,21),dtype=np.int64);K[:4,:12]=K12;K[:4,12:]=phi;K[4:,12:]=K9;return K
def getD(K):
    DL=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8);DR=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8)
    SL=(DL.astype(np.int16)@K[:,:10].T)%P;SR=(DR.astype(np.int16)@K[:,10:].T)%P
    SD={}
    for i,row in enumerate(SL):SD.setdefault(tuple(int(x) for x in row),[]).append(i)
    pairs=[]
    for j,row in enumerate(SR):
        need=tuple(int(x) for x in ((-row)%P))
        if need in SD:
            for i in SD[need]:pairs.append((i,j))
    D=np.empty((len(pairs),21),dtype=np.int8)
    for q,(i,j) in enumerate(pairs):D[q,:10]=DL[i];D[q,10:]=DR[j]
    return D
def ev(K):
    D=getD(K);wt=np.sum(D!=0,axis=1);w=np.array([U1**int(x) for x in wt]);st=p36.stats(D,w,range(21),21);return len(D),st
rng=np.random.default_rng(444440);records=[];t0=time.time()
# baseline
K0=makeK(np.zeros((4,9),dtype=np.int64));t1=time.time();D,st=ev(K0);print('baseline D',D,'R2',st['R2'],'Rphi',st['R_phi'],'sec',time.time()-t1,flush=True);records.append({'phi':[[0]*9]*4,'meta':'baseline','D':D,**st})
# random sparse/dense twists few
for t in range(4):
    phi=rng.integers(0,7,size=(4,9))
    K=makeK(phi);t1=time.time();D,st=ev(K);rec={'phi':phi.tolist(),'meta':'random','D':D,**st};records.append(rec);print('rand',t,'D',D,'R2',st['R2'],'Rphi',st['R_phi'],'sec',round(time.time()-t1,2),flush=True)
best=min(records,key=lambda r:r['R2']);bestphi=min(records,key=lambda r:r['R_phi'])
out={'tested':len(records),'wall':time.time()-t0,'records':records,'best_R2':best,'best_R_phi':bestphi,'lower_direct_n21':best['R2']<0.050201623218,'negative':best['R2']<=0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST R2',best['R2'],'Rphi',best['R_phi'],'D',best['D'],'wall',time.time()-t0);print('wrote',OUT)
