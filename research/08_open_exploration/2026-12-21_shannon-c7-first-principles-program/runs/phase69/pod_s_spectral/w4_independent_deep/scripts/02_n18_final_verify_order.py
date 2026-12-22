#!/usr/bin/env python3
"""Phase69/w4: verify final n18=n15D563+L3 (D1689) and order search."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'02_n18_final_verify_order.json';P=7;rng=np.random.default_rng(696970)
K15=np.array([[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]],dtype=np.int64)
L=np.array([1,2,3],dtype=np.int64);K18=np.zeros((6,18),dtype=np.int64);K18[:5,:15]=K15;K18[5,15:]=L
DL=np.array(list(itertools.product((0,1,6),repeat=7)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=8)),dtype=np.int8)
SL=(DL.astype(np.int16)@K15[:,:7].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K15[:,7:].T.astype(np.int16))%P
def codes(S):
    c=np.zeros(len(S),dtype=np.int32);m=1
    for j in range(5):c+=S[:,j].astype(np.int32)*m;m*=7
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
D15=np.concatenate([DL[np.array(li,dtype=np.int64)],DR[np.array(ri,dtype=np.int64)]],axis=1);w15=np.array([u**int(np.sum(d!=0)) for d in D15])
D3=np.array([d for d in itertools.product((0,1,6),repeat=3) if sum(int(L[i])*d[i] for i in range(3))%P==0],dtype=np.int8);w3=np.array([u**int(np.sum(d!=0)) for d in D3])
D18=np.concatenate([np.repeat(D15,len(D3),axis=0),np.tile(D3,(len(D15),1))],axis=1);w18=np.repeat(w15,len(D3))*np.tile(w3,len(D15))
def evaluate(perm):
    st=fs.stats_fast(D18[:,perm],w18,18);return {'perm':list(perm),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full'])}
t0=time.time();base=evaluate(list(range(18)));print('n18 base D',len(D18),'Rphi',base['R_phi'],'R2',base['R2'],'RJ',base['R_J'],'Rfull',base['R_full'],'E',base['E'],'target',base['target'],'Cfull',base['C_full'],'Z',float(w18.sum()),flush=True)
best=dict(base);best['perm']=list(range(18))
for tr in range(500):
    perm=list(rng.permutation(18));r=evaluate(perm)
    if r['R_phi']<best['R_phi']-1e-12:best=r;print('rand improve',best['R_phi'],'perm',perm,'time',round(time.time()-t0,2),flush=True)
print('rand done',time.time()-t0,'best',best['R_phi'],flush=True)
perm=list(best['perm']);cur=best['R_phi']
for it in range(1200):
    j1,j2=rng.choice(18,2,replace=False);p2=perm.copy();p2[j1],p2[j2]=p2[j2],p2[j1];r=evaluate(p2)
    if r['R_phi']<cur-1e-12:cur=r['R_phi'];perm=p2;best=r
    if it%300==0:print('hill',it,'cur',cur,'time',round(time.time()-t0,2),flush=True)
best['perm']=perm;best['K']=K18[:,perm].tolist();best['rank']=int(np.linalg.matrix_rank(K18[:,perm]));kco=np.array([k for k in itertools.product(range(7),repeat=6) if k!=(0,)*6],dtype=np.int16);kk=(kco@K18[:,perm])%P;best['hitting_bad_117648']=int(np.sum(~np.any(((kk==3)|(kk==4)),axis=1)));best['hitfull']=best['hitting_bad_117648']==0
kco5=np.array([k for k in itertools.product(range(7),repeat=5) if k!=(0,)*5],dtype=np.int16);kb=(kco5@K15)%P;hv={'rank':int(np.linalg.matrix_rank(K15)),'bad_16806':int(np.sum(~np.any(((kb==3)|(kb==4)),axis=1)))}
out={'K15':K15.tolist(),'K15_verify':hv,'K18_identity':K18.tolist(),'baseline':base,'best_Rphi':best,'genuine_below_baseline':best['R_phi']<base['R_phi']-1e-12,'delta':best['R_phi']-base['R_phi'],'tested':1700,'wall':time.time()-t0};OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST n18 Rphi',best['R_phi'],'delta',out['delta'],'perm',perm,'rank',best['rank'],'bad',best['hitting_bad_117648'],'wall',time.time()-t0);print('wrote',OUT)
