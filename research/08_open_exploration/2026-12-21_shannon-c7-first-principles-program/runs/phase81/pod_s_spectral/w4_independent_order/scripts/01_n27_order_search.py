#!/usr/bin/env python3
"""Phase81/w4: independent deep order search on n27=n21(D7721)+n6(K6min); exact product-projected evaluation + full D27 validation."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_n27_order_search.json';P=7;rng=np.random.default_rng(818181);t0=time.time()
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64)
K27=np.zeros((9,27),dtype=np.int64);K27[:7,:21]=K21;K27[7:,21:]=K6
def boxD(n):
    D=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int8);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
def mitm21(K):
    DL=np.array(list(itertools.product((0,1,6),repeat=10)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=11)),dtype=np.int8);m=7
    SL=(DL.astype(np.int16)@K[:,:10].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,10:].T.astype(np.int16))%P
    def codes(S):
        c=np.zeros(len(S),dtype=np.int32);mul=1
        for j in range(m):c+=S[:,j].astype(np.int32)*mul;mul*=7
        return c
    cL=codes(SL);cR=codes(((-SR)%P).astype(np.int16));uL,invL,cntL=np.unique(cL,return_inverse=True,return_counts=True);uR,invR,cntR=np.unique(cR,return_inverse=True,return_counts=True);common,iL,iR=np.intersect1d(uL,uR,return_indices=True);oL=np.argsort(invL,kind='stable');oR=np.argsort(invR,kind='stable');sL=np.concatenate([[0],np.cumsum(cntL)]);sR=np.concatenate([[0],np.cumsum(cntR)]);lip=[];rip=[]
    for k in range(len(common)):
        la=oL[sL[iL[k]]:sL[iL[k]+1]];ra=oR[sR[iR[k]]:sR[iR[k]+1]];lip.append(np.repeat(la,len(ra)));rip.append(np.tile(ra,len(la)))
    li=np.concatenate(lip);ri=np.concatenate(rip);D=np.concatenate([DL[li],DR[ri]],axis=1);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
D21,w21=mitm21(K21);D6all,w6all=boxD(6);mask=np.all((D6all.astype(np.int16)@K6.T.astype(np.int16))%P==0,axis=1);D6=D6all[mask];w6=w6all[mask];print('D21',len(D21),'D6',len(D6),'buildtime',round(time.time()-t0,2),flush=True)
# r6 all perms
r6map={}
for p in itertools.permutations(range(6)):
    st=fs.stats_fast(D6[:,p],w6,6);r6map[p]=float(st['R_phi'])
print('r6 perms done',len(r6map),'min',min(r6map.values()),'time',round(time.time()-t0,2),flush=True)
cache21={};evalcount=0
def eval_perm(perm):
    global evalcount
    p21=tuple(x for x in perm if x<21);p6=tuple(x-21 for x in perm if x>=21)
    if p21 in cache21:r21=cache21[p21]
    else:
        r21=float(fs.stats_fast(D21[:,list(p21)],w21,21)['R_phi']);cache21[p21]=r21;evalcount+=1
    return r21+r6map[p6],r21,r6map[p6]
baseperm=list(range(27));base=eval_perm(baseperm);print('base projected Rphi',base,'p21 identity Rphi',cache21[(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20)],'time',round(time.time()-t0,2),flush=True)
best={'R_phi':base[0],'perm':baseperm,'r21':base[1],'r6':base[2]};top=[dict(best)];tested=0
def consider(perm):
    global best,top,tested
    r=eval_perm(perm);tested+=1
    if r[0]<best['R_phi']-1e-12:
        best={'R_phi':r[0],'perm':list(perm),'r21':r[1],'r6':r[2]};print('IMPROVE',best['R_phi'],'perm',perm,'time',round(time.time()-t0,2),flush=True)
        top=sorted(top+[dict(best)],key=lambda x:x['R_phi'])[:15]
    return r[0]
# adjacent swaps all26
for i in range(26):
    p=list(range(27));p[i],p[i+1]=p[i+1],p[i];consider(p)
print('adj done tested',tested,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
# 100 random permutations
for tr in range(100):
    p=list(rng.permutation(27));consider(p)
print('random done tested',tested,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
# SA/hillclimb 500 steps from best with swap/insertion/reversal/block moves
perm=list(best['perm']);cur=best['R_phi'];T0=0.002
for it in range(500):
    p=perm.copy();typ=rng.random();L=len(p)
    if typ<0.45:
        i,j=rng.choice(L,2,replace=False);p[i],p[j]=p[j],p[i]
    elif typ<0.68:
        i,j=sorted(rng.choice(L,2,replace=False));x=p.pop(j);p.insert(i,x)
    elif typ<0.86:
        i,j=sorted(rng.choice(L,2,replace=False));p[i:j]=reversed(p[i:j])
    else:
        i,j=sorted(rng.choice(L,2,replace=False));blk=p[i:j];p[i:j]=[];k=int(rng.integers(0,len(p)+1));p[k:k]=blk
    r=eval_perm(p);tested+=1
    if r[0]<best['R_phi']-1e-12:best={'R_phi':r[0],'perm':p,'r21':r[1],'r6':r[2]};top=sorted(top+[dict(best)],key=lambda x:x['R_phi'])[:15];print('IMPROVE',best['R_phi'],'it',it,'time',round(time.time()-t0,2),flush=True)
    temp=T0*(1-it/500)+1e-5;delta=r[0]-cur
    if delta<0 or rng.random()<math.exp(-delta/temp):perm=p;cur=r[0]
print('SA done tested',tested,'cache21',len(cache21),'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
# full D27 validation baseline and best
D27=np.concatenate([np.repeat(D21,len(D6),axis=0),np.tile(D6,(len(D21),1))],axis=1);w27=np.repeat(w21,len(D6))*np.tile(w6,len(D21));print('D27',len(D27),'time',round(time.time()-t0,2),flush=True)
# baseline full stats
t1=time.time();stbase=fs.stats_fast(D27,w27,27);print('full baseline Rphi',stbase['R_phi'],'R2',stbase['R2'],'time',round(time.time()-t1,2),flush=True)
Kbest=K27[:,best['perm']];D27best=D27[:,best['perm']];t1=time.time();stbest=fs.stats_fast(D27best,w27,27);print('full best Rphi',stbest['R_phi'],'R2',stbest['R2'],'time',round(time.time()-t1,2),flush=True)
# rank/hitting theorem check: product factors hitting/rank
rank=int(np.linalg.matrix_rank(Kbest));hitcount=7**27-1;print('Kbest rank',rank,'hitcount',hitcount,'D',len(D27best),flush=True)
out={'baseline_Rphi':float(stbase['R_phi']),'baseline_R2':float(stbase['R2']),'baseline_RJ':float(stbase['R_J']),'baseline_Rfull':float(stbase['R_full']),'baseline_E':float(stbase['E_a']),'baseline_target':float(stbase['target']),'baseline_Cfull':float(stbase['C_full']),'best_Rphi':best,'best_full_stats':{'R_phi':float(stbest['R_phi']),'R2':float(stbest['R2']),'R_J':float(stbest['R_J']),'R_full':float(stbest['R_full']),'E':float(stbest['E_a']),'target':float(stbest['target']),'C_full':float(stbest['C_full']),'EC':stbest['EC']},'best_K':Kbest.tolist(),'best_rank':rank,'hitcount_theorem':hitcount,'D':len(D27best),'tested':tested,'distinct_p21_orders_evaluated':len(cache21),'top15':top,'genuine_below_baseline':float(stbest['R_phi'])<1.2437452145094772-1e-12,'Rphi_le0':float(stbest['R_phi'])<=0,'wall':time.time()-t0,'note':'exact product projection: interleaving independent factors does not change Rphi/R2/RJ; n6 orders precomputed all720; full D27 rebuilt/materialized for final validation; no D-slicing.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST final Rphi',stbest['R_phi'],'baseline',stbase['R_phi'],'delta',float(stbest['R_phi'])-1.2437452145094772,'perm',best['perm'],'rank',rank,'wall',time.time()-t0);print('wrote',OUT)
