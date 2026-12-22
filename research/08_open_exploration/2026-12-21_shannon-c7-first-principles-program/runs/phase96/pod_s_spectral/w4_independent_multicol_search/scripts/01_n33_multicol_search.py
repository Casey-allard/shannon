#!/usr/bin/env python3
"""Phase96/w4: independent multi-column U F2 coset-mixing search for n33=U(K12,K21) B-first."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_n33_multicol_search.json';P=7;rng=np.random.default_rng(969696);t0=time.time()
K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,3,0,0,0,6,3,0,2,0] if False else [0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
# ternary table12 coset spectra
T=np.array(list(itertools.product((-1,0,1),repeat=12)),dtype=np.int8);wt=np.count_nonzero(T,axis=1).astype(np.int16);keys=np.zeros(len(T),dtype=np.int64);m=1
for j in range(4):keys+=((T.astype(np.int16)@K12.T.astype(np.int16))[:,j]%P).astype(np.int64)*m;m*=7
order=np.argsort(keys,kind='stable');uL,starts,cnts=np.unique(keys[order],return_index=True,return_counts=True);pows=np.array([u**int(w) for w in wt]);Rcos=np.zeros(2401)
for ki,st,c in zip(uL.tolist(),starts.tolist(),cnts.tolist()):
    idx=order[st:st+c];Dstats=np.where(T[idx]==-1,6,T[idx]).astype(np.int8);Rcos[ki]=fs.stats_fast(Dstats,pows[idx],12)['R_phi']
print('Rcos done min',Rcos.min(),'R0',Rcos[0],'time',round(time.time()-t0,2),flush=True)
# D21 full kernel via MITM
DL=np.array(list(itertools.product((0,1,6),repeat=10)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=11)),dtype=np.int8);SL=(DL.astype(np.int16)@K21[:,:10].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K21[:,10:].T.astype(np.int16))%P
def codes7(S):
    c=np.zeros(len(S),dtype=np.int32);mul=1
    for j in range(7):c+=S[:,j].astype(np.int32)*mul;mul*=7
    return c
cL=codes7(SL);cR=codes7(((-SR)%P).astype(np.int16));uL21,invL,cntL=np.unique(cL,return_inverse=True,return_counts=True);uR,invR,cntR=np.unique(cR,return_inverse=True,return_counts=True);common,iL,iR=np.intersect1d(uL21,uR,return_indices=True);oL=np.argsort(invL,kind='stable');oR=np.argsort(invR,kind='stable');sL=np.concatenate([[0],np.cumsum(cntL)]);sR=np.concatenate([[0],np.cumsum(cntR)]);lip=[];rip=[]
for k in range(len(common)):
    la=oL[sL[iL[k]]:sL[iL[k]+1]];ra=oR[sR[iR[k]]:sR[iR[k]+1]];lip.append(np.repeat(la,len(ra)));rip.append(np.tile(ra,len(la)))
li=np.concatenate(lip);ri=np.concatenate(rip);D21=np.concatenate([DL[li],DR[ri]],axis=1);wt21=np.count_nonzero(D21,axis=1);w21=np.array([u**int(w) for w in wt21]);Z21=w21.sum();p21=w21/Z21;st21=fs.stats_fast(D21,w21,21);R21base=float(st21['R_phi']);Y=D21.astype(np.int16)%P;pw7=(7**np.arange(4,dtype=np.int64));print('D21',len(D21),'R21base',R21base,'time',round(time.time()-t0,2),flush=True)
def evalU(U):
    U=np.asarray(U,dtype=np.int16)%P;tg=(-(Y@U.T))%P;key=(tg*pw7[None,:]).sum(axis=1);return float(R21base+np.dot(p21,Rcos[key]))
# verify single-column best from Phase95
U0=np.zeros((4,21),dtype=np.int16);U0[3,10]=2
r0=evalU(U0);print('singlecol U col10=[0,0,0,2] Rphi',r0,'Phase95 target1.5042213188829896 diff',r0-1.5042213188829896,'time',round(time.time()-t0,2),flush=True)
best={'Rphi':r0,'U':U0.tolist(),'prov':'singlecol_init'};archive=[dict(best)]
# SA/hillclimb multi-column from init and random sparse/dense restarts
def consider(U,prov):
    global best
    r=evalU(U)
    if r<best['Rphi']-1e-12:
        best={'Rphi':r,'U':np.asarray(U,dtype=np.int64).tolist(),'prov':prov};archive.append(dict(best));print('IMPROVE',best['Rphi'],prov,'time',round(time.time()-t0,2),flush=True)
    return r
# random sparse multi-column samples 3000
for tr in range(3000):
    mode=rng.random()
    if mode<0.5:
        U=np.zeros((4,21),dtype=np.int16);k=int(rng.integers(1,5));cols=rng.choice(21,k,replace=False)
        for c in cols:U[:,c]=rng.integers(1,7,size=4)
    elif mode<0.8:
        U=np.zeros((4,21),dtype=np.int16);k=int(rng.integers(1,4));cols=rng.choice(21,k,replace=False)
        for c in cols:U[int(rng.integers(4)),c]=int(rng.integers(1,7))
    else:U=rng.integers(0,7,size=(4,21),dtype=np.int16)
    consider(U,f'random_{tr}')
print('random done best',best['Rphi'],'prov',best['prov'],'time',round(time.time()-t0,2),flush=True)
# SA/hillclimb 6000 steps from best/restarts
U=np.array(best['U'],dtype=np.int16);cur=best['Rphi']
for it in range(6000):
    if it>0 and it%1000==0:
        U=np.array(archive[0]['U'],dtype=np.int16);cur=evalU(U)
    V=U.copy();typ=rng.random()
    if typ<0.45:
        i=int(rng.integers(4));j=int(rng.integers(21));V[i,j]=int(rng.integers(0,7))
    elif typ<0.65:
        for _ in range(2):V[int(rng.integers(4)),int(rng.integers(21))]=int(rng.integers(0,7))
    elif typ<0.82:
        j=int(rng.integers(21));V[:,j]=rng.integers(0,7,size=4)
    else:
        i=int(rng.integers(4));j1,j2=rng.choice(21,2,replace=False);V[i,j1],V[i,j2]=V[i,j2],V[i,j1]
    r=evalU(V);delta=r-cur;Temp=0.001*(1-(it%1000)/1000)+1e-6
    if delta<0 or rng.random()<math.exp(-delta/Temp):U=V;cur=r
    if r<best['Rphi']-1e-12:best={'Rphi':r,'U':np.asarray(V,dtype=np.int64).tolist(),'prov':f'sa_{it}'};archive.append(dict(best));print('SA IMPROVE',best['Rphi'],f'sa_{it}','time',round(time.time()-t0,2),flush=True)
print('SA done best',best['Rphi'],'prov',best['prov'],'time',round(time.time()-t0,2),flush=True)
# full validate best K33=[[U,K12],[K21,0]] B-first order: coords y21 first then x12
U=np.array(best['U'],dtype=np.int64);Knew=np.zeros((11,33),dtype=np.int64);Knew[:4,:21]=U;Knew[:4,21:]=K12;Knew[4:,:21]=K21
# build full D' rows; T12 rows already available; group indices by key via keys array
parts=[]
for yi in range(len(D21)):
    t=(-(D21[yi].astype(np.int64)@U.T))%P;tk=int(enc7(t[None,:])[0]) if False else int(sum(int(t[j])*(7**j) for j in range(4)))
    idx=np.nonzero(keys==tk)[0]
    # rows y first then x, mapped -1->6 for stats? keep original F7 values 6 for -1
    yy=np.tile(np.where(D21[yi]==6,6,D21[yi]),(len(idx),1)).astype(np.int8);xx=np.where(T[idx]==-1,6,T[idx]).astype(np.int8);parts.append(np.hstack([yy,xx]))
Dfull=np.vstack(parts);wtf=np.count_nonzero(Dfull,axis=1);wf=np.array([u**int(w) for w in wtf]);print('validating full D',len(Dfull),'Rphi formula',best['Rphi'],'time',round(time.time()-t0,2),flush=True)
stf=fs.stats_fast(Dfull,wf,33);print('full stats Rphi',stf['R_phi'],'R2',stf['R2'],'RJ',stf['R_J'],'Rfull',stf['R_full'],'time',round(time.time()-t0,2),flush=True)
rank=int(np.linalg.matrix_rank(Knew));print('Knew rank',rank,'nonzero theorem',7**11-1,'time',round(time.time()-t0,2),flush=True)
out={'baseline_singlecol':{'U':U0.tolist(),'Rphi':r0,'Phase95_target':1.5042213188829896},'best_formula':best,'archive_top10':sorted(archive,key=lambda x:x['Rphi'])[:10],'counts':{'random':3000,'sa_steps':6000},'validated_best':{'K':Knew.tolist(),'D':len(Dfull),'rank':rank,'hitting_theorem_nonzero':7**11-1,'hitting_theorem':'triangular factor theorem K12+K21 both hitting; rank11; no direct 2B enumeration','R_phi':float(stf['R_phi']),'R2':float(stf['R2']),'RJ':float(stf['R_J']),'Rfull':float(stf['R_full']),'E':float(stf['E_a']),'target':float(stf['target']),'Cfull':float(stf['C_full']),'EC':stf['EC'],'order':'B21(y) first then A12(x)'},'genuine_below_current_n33':best['Rphi']<1.5042213188829896-1e-12,'delta_vs_current':best['Rphi']-1.5042213188829896,'time':time.time()-t0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST',best['Rphi'],'delta',out['delta_vs_current'],'full',stf['R_phi'],'wrote',OUT)
