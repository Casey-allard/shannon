#!/usr/bin/env python3
"""Phase67/w4: independent validation of w1 new n15 candidate + n18 product + local/order search."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
P=7;LN=math.log(1/u);OUT=ROOT/'outputs'/'03_verify_newcandidate.json';rng=np.random.default_rng(676769)
K15=np.array([[1,0,0,0,0,2,0,0,0,0,0,4,2,0,0],[0,1,0,0,0,0,3,5,6,2,0,0,0,1,0],[0,0,1,0,0,0,0,0,2,0,0,0,0,3,0],[0,0,0,1,0,0,0,5,0,0,4,0,0,0,0],[0,0,0,0,1,0,0,0,2,5,0,0,3,2,2]],dtype=np.int64)
L=np.array([1,2,3],dtype=np.int64);K18=np.zeros((6,18),dtype=np.int64);K18[:5,:15]=K15;K18[5,15:]=L
# MITM D15
DL=np.array(list(itertools.product((0,1,6),repeat=7)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=8)),dtype=np.int8)
def getD15(K):
    SL=(DL.astype(np.int16)@K[:,:7].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,7:].T.astype(np.int16))%P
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
    D=np.concatenate([DL[np.array(li,dtype=np.int64)],DR[np.array(ri,dtype=np.int64)]],axis=1);w=np.array([u**int(np.sum(d!=0)) for d in D]);return D,w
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
kco5=np.array([k for k in itertools.product(range(7),repeat=5) if k!=(0,)*5],dtype=np.int16);kco6=np.array([k for k in itertools.product(range(7),repeat=6) if k!=(0,)*6],dtype=np.int16)
def hit5(K):kk=(kco5@K)%P;return bool(np.all(np.any((kk==3)|(kk==4),axis=1)))
def hit6(K):kk=(kco6@K)%P;return bool(np.all(np.any((kk==3)|(kk==4),axis=1)))
t0=time.time();D15,w15=getD15(K15);st=fs.stats_fast(D15,w15,15);print('K15 D',len(D15),'Rphi',st['R_phi'],'R2',st['R2'],'RJ',st['R_J'],'Rfull',st['R_full'],'E',st['E_a'],'target',st['target'],'Cfull',st['C_full'],'rank',np.linalg.matrix_rank(K15),'hit',hit5(K15),flush=True)
# line D3
D3=np.array([d for d in itertools.product((0,1,6),repeat=3) if sum(int(L[i])*d[i] for i in range(3))%P==0],dtype=np.int8);w3=np.array([u**int(np.sum(d!=0)) for d in D3])
D18=np.concatenate([np.repeat(D15,len(D3),axis=0),np.tile(D3,(len(D15),1))],axis=1);w18=np.repeat(w15,len(D3))*np.tile(w3,len(D15));st18=fs.stats_fast(D18,w18,18);print('K18 D',len(D18),'Rphi',st18['R_phi'],'R2',st18['R2'],'RJ',st18['R_J'],'Rfull',st18['R_full'],'E',st18['E_a'],'target',st18['target'],'Cfull',st18['C_full'],'rank',np.linalg.matrix_rank(K18),'hit',hit6(K18),'Z',float(w18.sum()),flush=True)
out={'K15':K15.tolist(),'K15_metrics':{'D':len(D15),'Z':float(w15.sum()),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':st['EC'],'rank':int(np.linalg.matrix_rank(K15)),'hitting_bad_16806':int(np.sum(~np.any((kco5@K15)%P==3)|False,axis=1)) if False else int(np.sum(~np.any(((kco5@K15)%P==3)|((kco5@K15)%P==4),axis=1)))},'K18':K18.tolist(),'K18_metrics':{'D':len(D18),'Z':float(w18.sum()),'R_phi':float(st18['R_phi']),'R2':float(st18['R2']),'R_J':float(st18['R_J']),'R_full':float(st18['R_full']),'E':float(st18['E_a']),'target':float(st18['target']),'C_full':float(st18['C_full']),'EC':st18['EC'],'rank':int(np.linalg.matrix_rank(K18)),'hitting_bad_117648':int(np.sum(~np.any(((kco6@K18)%P==3)|((kco6@K18)%P==4),axis=1)))},'comparisons':{'n15_prev_record_Rphi':0.7019461729036869,'n15_predicted_w1':0.7000072712166232,'n18_prev_record_Rphi':0.8544368358573374,'n18_predicted':0.8524979341702737},'local_search':{}}
# local single-entry mutations K15 hitting -> evaluate Rphi
bestL={'R_phi':float(st['R_phi']),'R2':float(st['R2']),'K':K15.tolist()};evals=0;hits=0
for i in range(5):
 for j in range(15):
  for v in range(7):
   if v==K15[i,j]:continue
   K2=K15.copy();K2[i,j]=v
   if not hit5(K2):continue
   hits+=1;K2=rref(K2);D,w=getD15(K2);st2=fs.stats_fast(D,w,15);evals+=1
   if st2['R_phi']<bestL['R_phi']-1e-12:bestL={'R_phi':float(st2['R_phi']),'R2':float(st2['R2']),'K':K2.tolist(),'D':len(D)};print('local n15 improve',bestL['R_phi'],'time',round(time.time()-t0,2),flush=True)
print('local n15 done hits',hits,'evals',evals,'best',bestL['R_phi'],'time',round(time.time()-t0,2),flush=True)
out['local_search']['n15_single_edits']={'tested':450,'hitting_valid':hits,'evals':evals,'best':bestL,'improved':bestL['R_phi']<float(st['R_phi'])-1e-12}
# order permutations on n18 baseline D18
bestO={'R_phi':float(st18['R_phi']),'perm':list(range(18))}
for tr in range(300):
    perm=list(rng.permutation(18));ss=fs.stats_fast(D18[:,perm],w18,18)
    if ss['R_phi']<bestO['R_phi']-1e-12:bestO={'R_phi':float(ss['R_phi']),'perm':perm,'R2':float(ss['R2'])};print('n18 order improve',bestO['R_phi'],flush=True)
perm=list(bestO['perm']);cur=bestO['R_phi']
for it in range(700):
    j1,j2=rng.choice(18,2,replace=False);p2=perm.copy();p2[j1],p2[j2]=p2[j2],p2[j1];ss=fs.stats_fast(D18[:,p2],w18,18)
    if ss['R_phi']<cur-1e-12:cur=float(ss['R_phi']);perm=p2;bestO={'R_phi':cur,'perm':p2,'R2':float(ss['R2'])}
print('n18 order search best Rphi',bestO['R_phi'],'delta',bestO['R_phi']-float(st18['R_phi']),'time',round(time.time()-t0,2),flush=True)
out['local_search']['n18_order']={'random':300,'swaps':700,'best':bestO,'improved':bestO['R_phi']<float(st18['R_phi'])-1e-12};out['wall']=time.time()-t0;OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT,'wall',time.time()-t0)
