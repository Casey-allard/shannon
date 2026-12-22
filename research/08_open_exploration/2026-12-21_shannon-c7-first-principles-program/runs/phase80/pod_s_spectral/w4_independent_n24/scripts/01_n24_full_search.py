#!/usr/bin/env python3
"""Phase80/w4: full-kernel MITM split12+12 n24 order + lower-left twist search from current D23163."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_n24_full_search.json';P=7;rng=np.random.default_rng(808080);t0=time.time()
DL=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int8);DR=DL
kco=np.array([k for k in itertools.product(range(7),repeat=8) if k!=(0,)*8],dtype=np.int8)
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
L=np.array([1,2,3],dtype=np.int64)
def makeK(phi=None,order=None):
    K=np.zeros((8,24),dtype=np.int64);K[:7,:21]=K21;K[7,21:]=L
    if phi is not None:K[:7,21:]=(K21[:,:]*0+phi)%P
    if order is not None:K=K[:,order]
    return K%P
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
def hit(K):
    K=np.asarray(K,dtype=np.int16);bad=0
    for st in range(0,len(kco),20000):
        kk=(kco[st:st+20000].astype(np.int16)@K)%P;bad+=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
    return bad
Kbase=makeK();base=analyze(Kbase);print('base D',base['D'],'Rphi',base['R_phi'],'R2',base['R2'],'time',round(time.time()-t0,2),flush=True);best=dict(base,order=list(range(24)),provenance='current_baseline');records=[{'R_phi':base['R_phi'],'R2':base['R2'],'D':base['D'],'K':Kbase.tolist(),'prov':'baseline'}];evals=1
# order candidates: adjacent swaps all23 + swap9,11 + random swaps30
orders=[('swap9_11',[i if i not in (9,11) else (11 if i==9 else 9) for i in range(24)])]
for i in range(23):
    p=list(range(24));p[i],p[i+1]=p[i+1],p[i];orders.append((f'adj_{i}_{i+1}',p))
# plus exact swap9,11 already; random swaps
for tr in range(30):
    p=list(range(24));j1,j2=rng.choice(24,2,replace=False);p[j1],p[j2]=p[j2],p[j1];orders.append((f'randswap_{j1}_{j2}',p))
for nm,p in orders:
    if p==list(range(24)):continue
    r=analyze(Kbase[:,p]);evals+=1
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r,order=p,provenance='order_'+nm);print('ORDER IMPROVE',nm,r['R_phi'],'time',round(time.time()-t0,2),flush=True)
    records.append({'R_phi':r['R_phi'],'R2':r['R2'],'D':r['D'],'order':p,'prov':nm})
    if evals%10==0:print('order evals',evals,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
print('orders done evals',evals,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
# lower-left twists phi 7x3 random/sparse: first7 rows K21 | phi_i ; row8 [0|line]
twists=[]
twists.append(np.zeros((7,3),dtype=np.int64))
for tr in range(14):
    if tr<7:
        ph=np.zeros((7,3),dtype=np.int64);ph[int(rng.integers(0,7)),int(rng.integers(0,3))]=int(rng.integers(1,7));twists.append(ph)
    else:
        tw=1 if tr<11 else 2
        ph=np.zeros((7,3),dtype=np.int64)
        for _ in range(tw):ph[int(rng.integers(0,7)),int(rng.integers(0,3))]=int(rng.integers(1,7))
        twists.append(ph)
# also structured all-ones / diagonal etc
twists.append(np.ones((7,3),dtype=np.int64));twists.append(np.array([[1,2,3]]*7,dtype=np.int64))
for ti,ph in enumerate(twists):
    if ti==0:r=base;evals=evals # baseline already
    else:
        K=Kbase.copy();K[:7,21:]=(ph%P);r=analyze(K);evals+=1
        records.append({'R_phi':r['R_phi'],'R2':r['R2'],'D':r['D'],'prov':f'twist_{ti}','phi':ph.tolist()})
        if r['R_phi']<best['R_phi']-1e-12:best=dict(r,order=list(range(24)),provenance=f'twist_{ti}',phi=ph.tolist());print('TWIST IMPROVE',ti,r['R_phi'],'time',round(time.time()-t0,2),flush=True)
    if ti%5==0:print('twist',ti,'Rphi',r['R_phi'],'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
print('twists done evals',evals,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
# construct best K and validate hitting/rank
if 'phi' in best:
    Kb=Kbase.copy();Kb[:7,21:]=(np.array(best['phi'])%P)
else:
    Kb=Kbase[:,best['order']]
bad=hit(Kb);rank=int(np.linalg.matrix_rank(Kb));print('best final K rank',rank,'hitbad',bad,'Rphi',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
out={'baseline':base,'best_Rphi':dict(best,K=Kb.tolist(),rank=rank,hitting_bad_5764800=bad),'genuine_below_baseline':best['R_phi']<base['R_phi']-1e-12,'delta_vs_baseline':best['R_phi']-base['R_phi'],'evals':evals,'wall':time.time()-t0,'orders_tested':len(orders),'twists_tested':len(twists),'records':sorted(records,key=lambda r:r['R_phi'])[:20],'note':'FULL-KERNEL MITM split12+12 D rebuild every candidate; hitting/rank validation on best; order & lower-left twist search; no D-slicing.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST',best['R_phi'],'prov',best['provenance'],'rank',rank,'bad',bad,'evals',evals,'wall',time.time()-t0);print('wrote',OUT)
