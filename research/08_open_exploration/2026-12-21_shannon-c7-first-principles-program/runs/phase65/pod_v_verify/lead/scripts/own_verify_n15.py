#!/usr/bin/env python3
# Own lead audit: rank, brute nonzero hitting, independent MITM D enumeration, exact prior stats_fast evaluation.
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[5]
P52=ROOT/'runs/phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py'
spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=pathlib.Path(__file__).resolve().parent.parent/'outputs'/'own_n15_candidate_recheck.json'
P=7
DL=np.array(list(itertools.product((0,1,6),repeat=7)),dtype=np.int8)
DR=np.array(list(itertools.product((0,1,6),repeat=8)),dtype=np.int8)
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
 bad=0;tot=0
 for co in itertools.product(range(7),repeat=5):
  if co==(0,)*5: continue
  tot+=1;v=np.array(co,dtype=np.int64)@K%P
  if not np.any((v==3)|(v==4)): bad+=1
 return tot,bad
def D_mitm(K):
 # synd = d K^T; require syndL+syndR=0 mod7
 SL=(DL.astype(np.int16)@K[:,:7].T.astype(np.int16))%P
 SR=(DR.astype(np.int16)@K[:,7:].T.astype(np.int16))%P
 # dictionary of left rings
 ld={}
 for i,row in enumerate(SL.tolist()): ld.setdefault(tuple(row),[]).append(i)
 li=[];ri=[]
 for j,row in enumerate(SR.tolist()):
  need=tuple((-x)%P for x in row)
  if need in ld:
   for i in ld[need]: li.append(i);ri.append(j)
 D=np.concatenate([DL[np.array(li,dtype=np.int64)],DR[np.array(ri,dtype=np.int64)]],axis=1)
 wt=np.sum(D!=0,axis=1)
 return D,wt
def main():
 Knew=np.array([[1,0,0,0,0,2,0,5,0,0,0,4,2,0,0],[0,1,0,0,0,0,3,5,0,2,0,0,0,2,0],[0,0,1,0,0,0,0,0,2,0,0,0,0,3,0],[0,0,0,1,0,0,0,0,2,5,0,0,3,2,2],[0,0,0,0,1,0,0,5,0,0,4,0,0,0,0]],dtype=np.int64)
 Kbase=np.array([[1,0,0,0,2,2,0,0,0,3,0,0,0,0,0],[0,1,0,0,0,0,2,5,4,0,0,4,0,0,0],[0,0,1,0,0,0,4,0,5,0,0,0,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]],dtype=np.int64)
 Kb=np.array([[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]],dtype=np.int64)
 Kc=np.array([[1,0,0,0,0,2,2,0,0,4,0,0,0,3,3],[0,1,0,0,0,0,0,0,5,0,0,5,3,6,6],[0,0,1,0,0,0,0,0,0,0,4,2,0,3,5],[0,0,0,1,0,0,4,2,0,0,5,0,5,0,0],[0,0,0,0,1,0,0,0,0,0,0,0,0,5,4]],dtype=np.int64)
 Kprev=np.array([[1,0,0,0,0,5,0,0,3,0,0,0,0,2,0],[0,1,0,0,0,0,4,5,0,5,0,0,4,0,1],[0,0,1,0,0,0,0,0,0,5,0,4,0,0,0],[0,0,0,1,0,0,0,5,0,6,2,6,0,4,0],[0,0,0,0,1,0,5,0,0,0,0,0,0,0,3]],dtype=np.int64)
 out={'method':'own independent Gaussian rank, brute all 7^5-1 nonzero codewords hitting, independent syndrome-dictionary MITM D enumeration, prior verified phase52 fast_stats exact stats_fast; lead own audit','candidates':{}}
 for name,K in [('baseline_n15',Kbase),('new_listed_chain6_step392',Knew),('prior_improved_chain6_step112',Kprev),('new_lower_state_c_chain5_step450',Kc),('new_lowest_state_b',Kb)]:
  t0=time.time();rk,R=rank_rref(K);tot,bad=hit_check(R);D,wt=D_mitm(R);w=np.array([u**int(x) for x in wt]);st=fs.stats_fast(D,w,15)
  rec={'input_K':K.tolist(),'rank':rk,'RREF':R.tolist(),'rank_expected5':rk==5,'nonzero_codewords_checked':tot,'hitting_bad':bad,'D_direct_independent':len(D),'weight_hist':{str(k):int(np.sum(wt==k)) for k in sorted(set(wt.tolist()))},'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E_a':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':[float(x) for x in st['EC']],'seconds':round(time.time()-t0,2)}
  if name=='baseline_n15': rec['sumEH_HminusL_target']=float(st.get('E_a')) # filled below if keys available
  out['candidates'][name]=rec; print(name,'rank',rk,'bad',bad,'D',len(D),'Rphi',rec['R_phi'],'R2',rec['R2'],'RJ',rec['R_J'],'Rfull',rec['R_full'],'sec',rec['seconds'],flush=True)
 print('stats keys',sorted(st.keys()))
 out['baseline_notes']={'u1':u,'hitting_expected_nonzero':16806,'expected_baseline_D':459,'previous_improved_D':451,'new_D':445}
 OUT.parent.mkdir(parents=True,exist_ok=True); OUT.write_text(json.dumps(out,indent=2)+'\n'); print('wrote',OUT)
if __name__=='__main__': main()
