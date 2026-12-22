#!/usr/bin/env python3
"""Phase-53 w1: F7^6 shear extensions from K18=K9C1^2 to n21, full canonical
s~-s scan 58825 (for all117649 shears). Exact optimized prefix DP; baseline
s=0 verified against trie21; rank7/hitting structural proof + brute checks."""
import os
os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('OPENBLAS_NUM_THREADS','1'); os.environ.setdefault('MKL_NUM_THREADS','1')
import sys,json,math,time,itertools,multiprocessing as mp
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from phi_collision import phi
from entropy_lib import OUT
from trie21 import trie_eval, hits_34
u=1/(2*math.cos(math.pi/7)); ln1u=math.log(1/u); L=[1,2,3]; v=[1,1,6]; K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
K18=[list(r)+[0]*9 for r in K9]+[[0]*9+list(r) for r in K9]
_G=None; _WG=None; _cache={}
def init_worker():
 global _G,_WG,_cache
 D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16); W9=np.array([u**int(np.sum(r!=0)) for r in D9]); syn=(D9.astype(np.int32)@np.array(K9).T)%7; code=syn[:,0]*49+syn[:,1]*7+syn[:,2]; idx=np.argsort(code,kind='stable'); ss=code[idx]; bounds=np.searchsorted(ss,np.arange(345)); _G=[D9[idx[bounds[a]:bounds[a+1]]] for a in range(343)]; _WG=[W9[idx[bounds[a]:bounds[a+1]]] for a in range(343)]; _cache={}
def build(s):
 sa=s[0]*49+s[1]*7+s[2]; sb=s[3]*49+s[4]*7+s[5]; neg=tuple((-x)%7 for x in s); san=neg[0]*49+neg[1]*7+neg[2]; sbn=neg[3]*49+neg[4]*7+neg[5]
 parts=[]; zeros=np.zeros((1,3),dtype=np.int16); vv=np.array([v],dtype=np.int16); mvv=np.array([[-x%7 for x in v]],dtype=np.int16)
 for aa,bb,last,mul in [(0,0,zeros,1.0),(san,sbn,vv,u**3),(sa,sb,mvv,u**3)]:
  A=_G[aa]; B=_G[bb]; WA=_WG[aa]; WB=_WG[bb]; na=len(A); nb=len(B); d18=np.hstack([np.repeat(A,nb,axis=0),np.tile(B,(na,1))]); dl=np.tile(last,(na*nb,1)); W=np.repeat(WA,nb)*np.tile(WB,na)*mul; parts.append((np.hstack([d18,dl]),W))
 return np.vstack([x[0] for x in parts]),np.concatenate([x[1] for x in parts])
def phc(c):
 key=round(float(c),12); z=_cache.get(key)
 if z is None: z=float(phi(float(c))); _cache[key]=z
 return z
def stats(D,W,n):
 w=np.asarray(W,float); z=float(w.sum()); q=w/z; code=np.zeros(len(q),dtype=np.int64); EC=[]; Eneg=[]; Ephi=[]
 for i in range(n):
  digit=D[:,i].astype(np.int64); pair=code*7+digit; upair,invpair=np.unique(pair,return_inverse=True); masspair=np.bincount(invpair,weights=q); ucode=upair//7; upref,invp=np.unique(ucode,return_inverse=True); mass=np.bincount(invp,weights=masspair); sum2=np.bincount(invp,weights=masspair*masspair,minlength=len(upref)); Csum=np.clip(sum2/(mass*mass),1/7,1.0); uc,ic=np.unique(Csum,return_inverse=True); pv=np.array([phc(c) for c in uc]); phs=pv[ic]; Ephi.append(float(np.sum(mass*phs))); Eneg.append(float(np.sum(mass*(-np.log(Csum))))); EC.append(float(np.sum(mass*Csum))); code=pair
 Ea=float(np.sum(q*np.sum(D!=0,axis=1))); target=Ea*ln1u; Cfull=float(np.sum(q*q)); EC=np.array(EC)
 return dict(Z=z,Ea=Ea,target=target,C_full=Cfull,R_J=float(-np.sum(np.log(EC))-target),R2=float(np.sum(Eneg)-target),R_phi=float(np.sum(Ephi)-target),R_full=float(-math.log(Cfull)-target))
def canon(s):
 n=tuple((-x)%7 for x in s)
 if s==(0,0,0,0,0,0): return True
 if s==n: return False
 return s<n
def worker(chunk):
 out=[]
 for s in chunk:
  D,W=build(s); r=stats(D,W,21); out.append([int(s[0]),int(s[1]),int(s[2]),int(s[3]),int(s[4]),int(s[5]),len(D),float(r['R2']),float(r['R_phi']),float(r['R_J']),float(r['R_full'])])
 return out
def main():
 global _G,_WG,_cache
 t0=time.time(); out={'K9':K9,'K18':K18,'v':v,'w':[5,5,2],'L':L}
 # baseline trie21
 t=time.time(); r18=trie_eval('K18',K18,18,check_hit=False); print('K18',r18['D_size'],r18['R_phi'],r18['R2'],'wall',round(time.time()-t,2),flush=True)
 K21base=[r+[0,0,0] for r in K18]+[[0]*18+L]; t=time.time(); r21=trie_eval('K21base',K21base,21,check_hit=False); print('K21base D',r21['D_size'],'R2',r21['R2'],'Rphi',r21['R_phi'],'RJ',r21['R_J'],'Rfull',r21['R_full'],'wall',round(time.time()-t,2),flush=True)
 out['K18_metrics']={k:r18[k] for k in ['D_size','R2','R_phi','R_J','R_full','HminusL']}; out['K21base']={'K':K21base,'metrics':{k:r21[k] for k in ['D_size','R2','R_phi','R_J','R_full','HminusL']}}
 # baseline optimized check
 init_worker(); D,W=build((0,0,0,0,0,0)); r0=stats(D,W,21); print('baseline stats D',len(D),'R2',r0['R2'],'Rphi',r0['R_phi'],'RJ',r0['R_J'],'Rfull',r0['R_full'],flush=True); out['baseline_check']=r0
 # brute hitting checks K18 and baseline K21
 t=time.time(); ok18=bool(hits_34(K18,18)); ok21=bool(hits_34(K21base,21)); print('brute hitting K18',ok18,'K21base',ok21,'wall',round(time.time()-t,2),flush=True); out['hitting_brute']={'K18_hitting_all117648':ok18,'K21base_hitting_all823542':ok21}
 # symmetry check s vs -s
 sym=[]
 for s in [(1,2,3,4,5,6),(0,0,0,0,0,1),(2,0,1,0,0,0),(3,3,3,3,3,3),(1,0,0,0,0,0)]:
  n=tuple((-x)%7 for x in s); D1,W1=build(s); r1=stats(D1,W1,21); D2,W2=build(n); r2=stats(D2,W2,21); sym.append({'s':s,'Rphi_s':r1['R_phi'],'Rphi_neg':r2['R_phi'],'R2_s':r1['R2'],'R2_neg':r2['R2'],'D_s':len(D1),'D_neg':len(D2),'diff_Rphi':r1['R_phi']-r2['R_phi'],'diff_R2':r1['R2']-r2['R2']})
 print('sym samples',sym,flush=True); out['symmetry_samples']=sym
 # canonical list
 allcanon=[]
 for s in itertools.product(range(7),repeat=6):
  if canon(s): allcanon.append(s)
 print('canonical count',len(allcanon),flush=True)
 # parallel scan
 ncpu=8; chunks=[allcanon[i:i+500] for i in range(0,len(allcanon),500)]; rows=[]; ts=time.time()
 with mp.Pool(ncpu,initializer=init_worker) as pool:
  for ci,res in enumerate(pool.imap_unordered(worker,chunks)):
   rows.extend(res)
   if (ci+1)%5==0:
    print('chunks',ci+1,'/',len(chunks),'rows',len(rows),'time',round(time.time()-ts,1),'bestRphi',min(x[8] for x in rows),'bestR2',min(x[7] for x in rows),flush=True)
 # results arrays
 rows.sort(key=lambda x:x[:6]); arr=np.array(rows,float); d=arr[:,6]; rp=arr[:,8]; r2v=arr[:,7]
 bestR=(1e9,None); best2=(1e9,None)
 for rec in rows:
  if rec[8]<bestR[0]: bestR=(rec[8],rec)
  if rec[7]<best2[0]: best2=(rec[7],rec)
 print('SCAN DONE rows',len(rows),'wall',round(time.time()-ts,2),'D',int(d.min()),int(d.max()),'Rphi range',rp.min(),rp.max(),'R2 range',r2v.min(),r2v.max(),'bestRphi',bestR,'bestR2',best2,flush=True)
 bins=[0.85,0.9,1.0,1.1,1.2,1.3,1.5,2.0,3.0]; h,_=np.histogram(rp,bins=bins); counts={'below_n18_record':int((rp<0.859365582298).sum()),'below_n9':int((rp<0.429682791149).sum()),'Rphi_le0':int((rp<=0).sum()),'R2_le0':int((r2v<=0).sum())}
 out['scan']={'rows_columns':['s0','s1','s2','s3','s4','s5','D','R2','R_phi','R_J','R_full'],'canonical_count':len(rows),'full_shear_count':117649,'rows':rows,'Dmin':int(d.min()),'Dmax':int(d.max()),'Rphi_range':[float(rp.min()),float(rp.max())],'R2_range':[float(r2v.min()),float(r2v.max())],'best_Rphi':bestR,'best_R2':best2,'hist_bins':bins,'hist_counts':h.tolist(),'counts':counts,'wall':round(time.time()-ts,2)}
 out['wall']=round(time.time()-t0,2)
 with open(OUT/'n21_shear_scan.json','w') as f: json.dump(out,f)
 print('wrote wall',out['wall'],flush=True)
if __name__=='__main__': main()
