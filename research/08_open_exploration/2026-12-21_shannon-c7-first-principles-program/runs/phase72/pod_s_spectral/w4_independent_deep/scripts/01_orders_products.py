#!/usr/bin/env python3
"""Phase72/w4: factor order optimization K6min/n18 and n21/n24 product validation."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_orders_products.json';P=7;rng=np.random.default_rng(727272);t0=time.time()
K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64);L=np.array([1,2,3],dtype=np.int64)
# D18 MITM
DL=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int8);DR=DL
SL=(DL.astype(np.int16)@K18[:,:9].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K18[:,9:].T.astype(np.int16))%P
def codes(S):
    c=np.zeros(len(S),dtype=np.int32);m=1
    for j in range(6):c+=S[:,j].astype(np.int32)*m;m*=7
    return c
d={}
for i,c in enumerate(codes(SL).tolist()):d.setdefault(c,[]).append(i)
li=[];ri=[]
for j,row in enumerate(SR):
    t=(-row)%P;c=0;m=1
    for x in t:c+=int(x)*m;m*=7
    arr=d.get(c)
    if arr:
        for i in arr:li.append(i);ri.append(j)
D18=np.concatenate([DL[np.array(li,dtype=np.int64)],DR[np.array(ri,dtype=np.int64)]],axis=1);w18=np.array([u**int(np.sum(d!=0)) for d in D18]);print('D18',len(D18),'baseRphi',fs.stats_fast(D18,w18,18)['R_phi'],flush=True)
# K6min all720 perms
D6all=np.array(list(itertools.product((0,1,6),repeat=6)),dtype=np.int8);mask=np.all((D6all.astype(np.int16)@K6.T.astype(np.int16))%P==0,axis=1);D6=D6all[mask];w6=np.array([u**int(np.sum(d!=0)) for d in D6]);print('D6',len(D6),'base',fs.stats_fast(D6,w6,6)['R_phi'],flush=True)
best6=None;perm6=None
for perm in itertools.permutations(range(6)):
    st=fs.stats_fast(D6[:,perm],w6,6)
    if best6 is None or st['R_phi']<best6['R_phi']-1e-13:best6={'R_phi':float(st['R_phi']),'R2':float(st['R2']),'perm':list(perm)}
print('K6 best order Rphi',best6['R_phi'],'delta',best6['R_phi']-fs.stats_fast(D6,w6,6)['R_phi'],'perm',best6['perm'],'time',round(time.time()-t0,2),flush=True)
# n18 order search from identity: random300 + swaps600 using fixed D18
best18={'R_phi':float(fs.stats_fast(D18,w18,18)['R_phi']),'perm':list(range(18))};base18=best18['R_phi']
for tr in range(300):
    perm=list(rng.permutation(18));st=fs.stats_fast(D18[:,perm],w18,18)
    if st['R_phi']<best18['R_phi']-1e-12:best18={'R_phi':float(st['R_phi']),'perm':perm};print('rand n18 improve',best18['R_phi'],perm,flush=True)
perm=list(best18['perm']);cur=best18['R_phi']
for it in range(600):
    j1,j2=rng.choice(18,2,replace=False);p2=perm.copy();p2[j1],p2[j2]=p2[j2],p2[j1];st=fs.stats_fast(D18[:,p2],w18,18)
    if st['R_phi']<cur-1e-12:cur=float(st['R_phi']);perm=p2;best18={'R_phi':cur,'perm':p2,'R2':float(st['R2'])}
print('n18 order best',best18['R_phi'],'delta',best18['R_phi']-base18,'perm',best18['perm'],'time',round(time.time()-t0,2),flush=True)
# products with best orders
K18o=K18[:,best18['perm']];K6o=K6[:,best6['perm']];D6o=D6[:,best6['perm']]
K21=np.zeros((7,21),dtype=np.int64);K21[:6,:18]=K18o;K21[6,18:]=L
K24=np.zeros((8,24),dtype=np.int64);K24[:6,:18]=K18o;K24[6:,18:]=K6o
D18o=D18[:,best18['perm']];w18o=w18
D3=np.array([x for x in itertools.product((0,1,6),repeat=3) if sum(int(L[i])*x[i] for i in range(3))%P==0],dtype=np.int8);w3=np.array([u**int(np.sum(d!=0)) for d in D3])
D21=np.concatenate([np.repeat(D18o,len(D3),axis=0),np.tile(D3,(len(D18o),1))],axis=1);w21=np.repeat(w18o,len(D3))*np.tile(w3,len(D18o))
D24=np.concatenate([np.repeat(D18o,len(D6o),axis=0),np.tile(D6o,(len(D18o),1))],axis=1);w24=np.repeat(w18o,len(D6o))*np.tile(w6,len(D18o))
st21=fs.stats_fast(D21,w21,21);st24=fs.stats_fast(D24,w24,24);print('n21',st21['R_phi'],'n24',st24['R_phi'],'time',round(time.time()-t0,2),flush=True)
def hitcheck(K):
    m,n=K.shape;ks=np.array(list(itertools.product(range(7),repeat=m)),dtype=np.int8);ks=ks[np.any(ks!=0,axis=1)];bad=0
    for st in range(0,len(ks),30000):
        kk=(ks[st:st+30000].astype(np.int16)@K.astype(np.int16))%P;bad+=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
    return {'nonzero':int(len(ks)),'bad':bad,'rank':int(np.linalg.matrix_rank(K))}
h21=hitcheck(K21);h24=hitcheck(K24);print('hit',h21,h24,flush=True)
out={'baseline':{'n18_Rphi':base18,'K6min_Rphi':float(fs.stats_fast(D6,w6,6)['R_phi']),'n21_record':0.9726393666136804,'n24_record':1.1169961080013877},'K6min_best_order':best6,'n18_best_order':{'R_phi':best18['R_phi'],'perm':best18['perm'],'delta':best18['R_phi']-base18},'n21_final':{'K':K21.tolist(),'rank':h21['rank'],'hitting_nonzero':h21['nonzero'],'hitting_bad':h21['bad'],'D':len(D21),'metrics':{k:float(v) if not isinstance(v,list) else v for k,v in st21.items() if k in ('R_phi','R2','R_J','R_full','E_a','target','C_full')}},'n24_final':{'K':K24.tolist(),'rank':h24['rank'],'hitting_nonzero':h24['nonzero'],'hitting_bad':h24['bad'],'D':len(D24),'metrics':{k:float(v) if not isinstance(v,list) else v for k,v in st24.items() if k in ('R_phi','R2','R_J','R_full','E_a','target','C_full')}},'new_n21_record':float(st21['R_phi'])<0.9726393666136804-1e-12,'new_n24_record':float(st24['R_phi'])<1.1169961080013877-1e-12,'wall':time.time()-t0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('new n21?',out['new_n21_record'],'new n24?',out['new_n24_record'],'deltas',float(st21['R_phi'])-0.9726393666136804,float(st24['R_phi'])-1.1169961080013877);print('wrote',OUT,'wall',time.time()-t0)
