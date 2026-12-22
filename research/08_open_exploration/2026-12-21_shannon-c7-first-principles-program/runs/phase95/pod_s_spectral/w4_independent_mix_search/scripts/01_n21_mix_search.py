#!/usr/bin/env python3
"""Phase95/w4: independent F2 coset-mixing search for n21=n12(K12) x n9(K9) B-first."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_n21_mix_search.json';P=7;rng=np.random.default_rng(959595);t0=time.time()
K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
K9=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)
# ternary table n12 and syndrome grouping
T=np.array(list(itertools.product((-1,0,1),repeat=12)),dtype=np.int8);wt=np.count_nonzero(T,axis=1).astype(np.int16);keys=np.zeros(len(T),dtype=np.int64);m=1
for j in range(4):keys+=((T.astype(np.int16)@K12.T.astype(np.int16))[:,j]%P).astype(np.int64)*m;m*=7
order=np.argsort(keys,kind='stable');keys_s=keys[order];uL,starts,cnts=np.unique(keys_s,return_index=True,return_counts=True);pows=np.array([u**int(w) for w in wt]);print('T12',len(T),'cosets',len(uL),'time',round(time.time()-t0,2),flush=True)
Rcos=np.full(7**4,np.nan);Zcos=np.zeros(7**4);sizes=np.zeros(7**4,dtype=np.int64)
for ki,st,c in zip(uL.tolist(),starts.tolist(),cnts.tolist()):
    idx=order[st:st+c];D=np.where(T[idx]==-1,6,T[idx]).astype(np.int8);w=pows[idx];stt=fs.stats_fast(D,w,12);Rcos[ki]=stt['R_phi'];Zcos[ki]=w.sum();sizes[ki]=c
R0=Rcos[0];print('Rcos min',Rcos.min(),'argmin',int(np.argmin(Rcos)),'R0',R0,'time',round(time.time()-t0,2),'Zspread',float((Zcos.max()-Zcos.min())/Zcos.max()),flush=True)
print('Rcos symmetry',float(np.max(np.abs(Rcos-Rcos[::-1]))),flush=True)
# D9 kernel rows and weights probabilities
T9=np.array(list(itertools.product((-1,0,1),repeat=9)),dtype=np.int8);mask=np.all((T9.astype(np.int16)@K9.T.astype(np.int16))%P==0,axis=1);D9=T9[mask];w9=np.array([u**int(np.sum(x!=0)) for x in D9]);Z9=w9.sum();p9=w9/Z9;R9base=float(fs.stats_fast(np.where(D9==-1,6,D9).astype(np.int8),w9,9)['R_phi']);print('D9',len(D9),'R9base',R9base,'time',round(time.time()-t0,2),flush=True)
def enc(V):
    key=np.zeros(V.shape[:-1],dtype=np.int64);m=1
    for j in range(V.shape[-1]):key+=(V[...,j]%P)*m;m*=7
    return key
def evalU(U):
    U=np.asarray(U,dtype=np.int64)%P;tg=(-(D9.astype(np.int64)@U.T))%P;key=enc(tg);return float(R9base+np.dot(p9,Rcos[key])),key
print('U=0 Rphi',evalU(np.zeros((4,9),dtype=np.int64))[0],'baseline additive',R9base+R0,flush=True)
best={'Rphi':evalU(np.zeros((4,9),dtype=np.int64))[0],'U':np.zeros((4,9),dtype=np.int64).tolist(),'prov':'baseline_U0'};single_summary={}
for c in range(9):
    bc=None
    # y_c values -1,0,1 weights
    for tv in range(1,7):
        U=np.zeros((4,9),dtype=np.int64);U[:,c]=tv
        r,_=evalU(U)
        if bc is None or r<bc[0]:bc=(r,tv)
        if r<best['Rphi']-1e-12:best={'Rphi':r,'U':U.tolist(),'prov':f'single_col{c}_val{tv}'}
    single_summary[str(c)]=bc
print('single-col exhaustive best',best['Rphi'],'prov',best['prov'],'time',round(time.time()-t0,2),flush=True)
# random multi-column SA/ILS: sample 30000 U with sparse/random; accept improvements
for tr in range(30000):
    mode=rng.random();U=np.zeros((4,9),dtype=np.int64)
    if mode<0.5:
        kk=int(rng.integers(1,5));cols=rng.choice(9,kk,replace=False)
        for c in cols:U[:,c]=rng.integers(1,7,size=4)
    elif mode<0.8:
        kk=int(rng.integers(1,4));cols=rng.choice(9,kk,replace=False)
        for c in cols:U[int(rng.integers(4)),c]=int(rng.integers(1,7))
    else:
        U=rng.integers(0,7,size=(4,9))
    r,_=evalU(U)
    if r<best['Rphi']-1e-12:best={'Rphi':r,'U':U.tolist(),'prov':f'random_{tr}'};print('RAND IMPROVE',best['Rphi'],best['prov'],'time',round(time.time()-t0,2),flush=True)
print('random done best',best['Rphi'],'prov',best['prov'],'time',round(time.time()-t0,2),flush=True)
# full validation of best K21=[[U,K12],[K9,0]] B-first order y9 then x12
U=np.array(best['U'],dtype=np.int64);Knew=np.zeros((7,21),dtype=np.int64);Knew[:4,:9]=U;Knew[:4,9:]=K12;Knew[4:,:9]=K9
# build full D' rows: for each y in D9, x ternary^12 with K12 x = -U y
parts=[];wparts=[]
for yi in range(len(D9)):
    t=(-(D9[yi].astype(np.int64)@U.T))%P;tk=int(enc(t[None,:])[0]);st=starts[np.searchsorted(uL,tk)] if False else None
    # retrieve coset rows from table by mask on keys
    idx=np.nonzero(keys==tk)[0]
    parts.append(np.hstack([np.tile(D9[yi],(len(idx),1)),T[idx]]));wparts.append(np.array([u**int(np.sum(x!=0)) for x in np.hstack([np.tile(D9[yi],(len(idx),1)),T[idx]])]))
Dfull=np.vstack(parts);wfull=np.concatenate(wparts);stfull=fs.stats_fast(np.where(Dfull==-1,6,Dfull).astype(np.int8),wfull,21)
print('full D size',len(Dfull),'stats Rphi',stfull['R_phi'],'R2',stfull['R2'],'time',round(time.time()-t0,2),flush=True)
# full hitting/rank
ks=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int8);ks=ks[np.any(ks!=0,axis=1)];bad=0
for st in range(0,len(ks),100000):
    kk=(ks[st:st+100000].astype(np.int16)@Knew.astype(np.int16))%P;bad+=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
rank=int(np.linalg.matrix_rank(Knew));print('Knew rank',rank,'hitbad',bad,'nonzero',len(ks),'time',round(time.time()-t0,2),flush=True)
out={'baseline_R12':float(R0),'baseline_R9':R9base,'baseline_sum':R9base+R0,'current_n21_record':0.9468978101681191,'single_col_best':single_summary,'formula_best':best,'formula_runs':{'single_col_exhaustive':9*6,'random_U':30000},'validated_best':{'K':Knew.tolist(),'D':len(Dfull),'rank':rank,'hitbad':bad,'nonzero':len(ks),'R_phi':float(stfull['R_phi']),'R2':float(stfull['R2']),'RJ':float(stfull['R_J']),'Rfull':float(stfull['R_full']),'E':float(stfull['E_a']),'target':float(stfull['target']),'Cfull':float(stfull['C_full']),'EC':stfull['EC'],'order':'B9(y) first then A12(x)'},'genuine_below_current_n21':float(stfull['R_phi'])<0.9468978101681191-1e-12,'time':time.time()-t0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST formula',best['Rphi'],'validated full',stfull['R_phi'],'delta',float(stfull['R_phi'])-0.9468978101681191);print('wrote',OUT)
