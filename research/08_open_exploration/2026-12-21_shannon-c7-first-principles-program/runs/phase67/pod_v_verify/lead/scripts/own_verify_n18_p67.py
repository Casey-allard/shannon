#!/usr/bin/env python3
# Own lead audit Phase66: n18new=n15new+line via independent rank, brute hitting, full MITM box D enumeration, prior verified stats; additive combos.
import importlib.util,itertools,json,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[5]
P52=ROOT/'runs/phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py'
spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=pathlib.Path(__file__).resolve().parent.parent/'outputs'/'own_n18_p67_pode_recheck.json';P=7
K15=np.array([[1,0,3,0,4,0,1,0,2,1,0,0,0,0,0],[0,1,2,0,0,0,3,0,0,1,0,0,0,0,6],[0,0,0,1,0,0,0,0,0,0,2,0,5,3,0],[0,0,0,0,0,1,0,0,0,4,0,0,0,0,5],[0,0,0,0,0,0,0,1,5,0,0,5,3,0,0]],dtype=np.int64)[:,[0,1,3,2,4,7,10,6,11,14,8,12,9,13,5]]
# n18new: pad K15 with 3 zeros, append line row
K18=np.hstack([K15,np.zeros((5,3),dtype=np.int64)]);K18=np.vstack([K18,np.array([[0]*15+[1,2,3]],dtype=np.int64)])
K6=np.array([[1,0,3,4,6,2],[0,1,0,3,2,0]],dtype=np.int64)
K9=np.array([[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
Kline=np.array([[1,2,3]],dtype=np.int64);K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
def rank_rref(K):
 A=np.array(K,dtype=np.int64)%P;m,n=A.shape;rr=0
 for c in range(n):
  piv=None
  for r in range(rr,m):
   if int(A[r,c])%P: piv=r;break
  if piv is None: continue
  A[[rr,piv]]=A[[piv,rr]];inv=pow(int(A[rr,c]),-1,P);A[rr]=(A[rr]*inv)%P
  for r in range(m):
   if r!=rr and A[r,c]%P: A[r]=(A[r]-int(A[r,c])*A[rr])%P
  rr+=1
  if rr==m: break
 return rr,A
def hit_check(K):
 rk,_=rank_rref(K);bad=0;tot=0
 for co in itertools.product(range(7),repeat=rk):
  if co==(0,)*rk: continue
  tot+=1;v=np.array(co,dtype=np.int64)@K%P
  if not np.any((v==3)|(v==4)): bad+=1
 return tot,bad
def D_mitm_box(K):
 n=K.shape[1];nL=n//2;nR=n-nL
 DL=np.array(list(itertools.product((0,1,6),repeat=nL)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=nR)),dtype=np.int8)
 SL=(DL.astype(np.int16)@K[:,:nL].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,nL:].T.astype(np.int16))%P
 ld={}
 for i,row in enumerate(SL.tolist()): ld.setdefault(tuple(row),[]).append(i)
 li=[];ri=[]
 for j,row in enumerate(SR.tolist()):
  need=tuple((-x)%P for x in row)
  if need in ld:
   for i in ld[need]: li.append(i);ri.append(j)
 D=np.concatenate([DL[np.array(li,dtype=np.int64)],DR[np.array(ri,dtype=np.int64)]],axis=1);wt=np.sum(D!=0,axis=1)
 return D,wt
def stats(K):
 D,wt=D_mitm_box(K);w=np.array([u**int(x) for x in wt]);st=fs.stats_fast(D,w,K.shape[1]);return D,wt,st
def met(st):
 return {k:float(st[k]) for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full']}|{'EC':[float(x) for x in st['EC']]}
out={'method':'own independent Gaussian rank, brute all nonzero codewords hitting, full MITM box D split floor(n/2)+ceil over {0,±1}^n, prior verified fast_stats; additive combos via theorem','n18new_K':K18.tolist(),'candidates':{}}
for nm,K in [('n15new',K15),('line',Kline),('K6min',K6),('K9C1',K9),('n18new',K18)]:
 t0=time.time();rk,R=rank_rref(K);tot,bad=hit_check(R)
 if nm in ('K9C1',):
  # 7^3 codewords tiny, D full box; stats via box
  D,wt,st=stats(K)
 else: D,wt,st=stats(K)
 rec={'n':K.shape[1],'rank':rk,'RREF':R.tolist(),'nonzero_checked':tot,'hitting_bad':bad,'D':len(D),'weight_hist':{str(k):int(np.sum(wt==k)) for k in sorted(set(wt.tolist()))},'seconds':round(time.time()-t0,2)}|met(st)
 out['candidates'][nm]=rec;print(nm,'rank',rk,'hit',tot,bad,'D',len(D),'Rphi',rec['R_phi'],'R2',rec['R2'],'RJ',rec['R_J'],'Rfull',rec['R_full'],'sec',rec['seconds'],flush=True)
F=out['candidates']
def add(names):
 keys=['R_phi','R2','R_J','R_full','E_a','target'];z={k:sum(F[n][k] for n in names) for k in keys};cf=1
 for n in names: cf*=F[n]['C_full']
 z['C_full']=cf;return z
out['additive']={'n18new_own_from_n15_line':add(['n15new','line']),'n21_n15new_K6':add(['n15new','K6min']),'n21_n18new_line':add(['n18new','line']),'n24_n15new_n9':add(['n15new','K9C1']),'n24_n18new_K6':add(['n18new','K6min']),'n36_n18new_sq_rank12_NOT_n24':add(['n18new','n18new']),'n24_D153_sq_old_best':add(['n12','n12']) if 'n12' in F else None}
print('additive',json.dumps(out['additive'],indent=1));
OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT)
