#!/usr/bin/env python3
"""Phase-52 w1: F7^5=16807 rank-1 shears from K15(D141+line) to n18.
Exact D-trie Rphi/R2/RJ/Rfull; rank6/hitting structural proof + brute samples.
Optimized prefix DP; groups built from K12p (first12 of K15brief)."""
import sys,os,json,math,time,itertools
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from phi_collision import phi
from entropy_lib import OUT
from trie21 import trie_eval, hits_34
u=1/(2*math.cos(math.pi/7)); ln1u=math.log(1/u); L=[1,2,3]; v=[1,1,6]
K15=[[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0],[6,6,1,0,0,0,2,4,4,2,0,3,0,0,0],[0,0,0,0,0,1,0,0,3,0,0,2,0,0,0],[2,2,4,6,2,2,1,2,4,0,3,6,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
K12p=[r[:12] for r in K15[:4]]
t0=time.time()
D12box=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int16); WT12=np.array([u**int(np.sum(r!=0)) for r in D12box]); syn=(D12box.astype(np.int32)@np.array(K12p).T)%7; code=syn[:,0]*343+syn[:,1]*49+syn[:,2]*7+syn[:,3]; idx=np.argsort(code,kind='stable'); ss=code[idx]; bounds=np.searchsorted(ss,np.arange(2402)); S12=[D12box[idx[bounds[a]:bounds[a+1]]] for a in range(2401)]; W12=[WT12[idx[bounds[a]:bounds[a+1]]] for a in range(2401)]
d3box=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int16); ls=(d3box.astype(np.int32)@np.array(L))%7; wt3=np.array([u**int(np.sum(r!=0)) for r in d3box]); fib=[(d3box[ls==b],wt3[ls==b]) for b in range(7)]; D3vals=[np.zeros(3,dtype=np.int16),np.array(v,dtype=np.int16),np.array([6,6,1],dtype=np.int16)]
def code4(a): return ((a[0]%7)*343+(a[1]%7)*49+(a[2]%7)*7+(a[3]%7))
def build(s):
 s4=code4(s[:4]); neg4=code4([(-x)%7 for x in s[:4]]); s5=s[4]%7; neg5=(-s5)%7; parts=[]
 for a12,b5,d3p,mul in [(0,0,D3vals[0],1.0),(neg4,neg5,D3vals[1],u**3),(s4,s5,D3vals[2],u**3)]:
  A=S12[a12]; WA=W12[a12]; B,WB=fib[b5]; na=len(A); nb=len(B)
  if na==0 or nb==0: continue
  d12=np.repeat(A,nb,axis=0); d3=np.tile(B,(na,1)); d3p_arr=np.tile(d3p,(na*nb,1)); W=np.repeat(WA,nb)*np.tile(WB,na)*mul; parts.append((np.hstack([d12,d3,d3p_arr]),W))
 return np.vstack([x[0] for x in parts]),np.concatenate([x[1] for x in parts])
phi_cache={}
def phc(c):
 key=round(float(c),12); z=phi_cache.get(key)
 if z is None: z=float(phi(float(c))); phi_cache[key]=z
 return z
def stats(D,W,n):
 w=np.asarray(W,float); z=float(w.sum()); q=w/z; code=np.zeros(len(q),dtype=np.int64); EC=[]; Eneg=[]; Ephi=[]
 for i in range(n):
  digit=D[:,i].astype(np.int64); pair=code*7+digit
  upair, invpair=np.unique(pair, return_inverse=True); masspair=np.bincount(invpair,weights=q)
  ucode=upair//7; upref, invp=np.unique(ucode,return_inverse=True); mass=np.bincount(invp,weights=masspair)
  sum2=np.bincount(invp,weights=masspair*masspair,minlength=len(upref)); Csum=np.clip(sum2/(mass*mass),1/7,1.0)
  uc,ic=np.unique(Csum,return_inverse=True); pv=np.array([phc(c) for c in uc]); phs=pv[ic]
  Ephi.append(float(np.sum(mass*phs))); Eneg.append(float(np.sum(mass*(-np.log(Csum))))); EC.append(float(np.sum(mass*Csum))); code=pair
 Ea=float(np.sum(q*np.sum(D!=0,axis=1))); target=Ea*ln1u; Cfull=float(np.sum(q*q)); EC=np.array(EC)
 return dict(Z=z,Ea=Ea,target=target,C_full=Cfull,R_J=float(-np.sum(np.log(EC))-target),R2=float(np.sum(Eneg)-target),R_phi=float(np.sum(Ephi)-target),R_full=float(-math.log(Cfull)-target))
def main():
 out={'K15':K15,'K12p':K12p,'v':v,'w':[5,5,2],'L':L,'D12_build_wall':round(time.time()-t0,2),'scan':{}}
 # baseline verification via trie21 and optimized
 r15=trie_eval('K15',K15,15,check_hit=False); K18_0=[r+[0,0,0] for r in K15]+[[0]*15+L]; r18=trie_eval('K18prod',K18_0,18,check_hit=False)
 print('K15',r15['D_size'],r15['R_phi'],'K18prod',r18['D_size'],r18['R2'],r18['R_phi'],r18['R_J'],r18['R_full'],flush=True)
 out['K15_metrics']={k:r15[k] for k in ['D_size','R2','R_phi','R_J','R_full']}; out['K18prod']={'K':K18_0,'D_size':r18['D_size'],'R2':r18['R2'],'R_phi':r18['R_phi'],'R_J':r18['R_J'],'R_full':r18['R_full'],'HminusL':r18['HminusL']}
 D0,W0=build([0,0,0,0,0]); rr0=stats(D0,W0,18); print('baseline stats check',len(D0),rr0['R2'],rr0['R_phi'],rr0['R_J'],rr0['R_full'],flush=True); out['baseline_stats_check']=rr0
 # brute hitting check on baseline and 8 random shears using hits_34
 rng=np.random.default_rng(5201); samples=[[0,0,0,0,0]]+[list(map(int,rng.integers(0,7,size=5))) for _ in range(8)]; hitchecks=[]
 for ss in samples:
  K=[list(K15[i])+[int(ss[i])*5*j%7 for j in range(3)] for i in range(5)]; K.append([0]*15+L)
  ok=hits_34(K,18); hitchecks.append({'s':ss,'hitting_all117648_nonzero':bool(ok)})
 print('hitting samples all?',all(x['hitting_all117648_nonzero'] for x in hitchecks),flush=True); out['hitting_brute_samples']=hitchecks
 # full scan
 rows=[]; bestR=(1e9,None); bestR2=(1e9,None); Dmin=10**9; Dmax=0; ts=time.time(); hist={}
 for idx,s in enumerate(itertools.product(range(7),repeat=5)):
  D,W=build(s); r=stats(D,W,18); Ds=len(D); Dmin=min(Dmin,Ds); Dmax=max(Dmax,Ds)
  rec=[int(s[0]),int(s[1]),int(s[2]),int(s[3]),int(s[4]),Ds,float(r['R2']),float(r['R_phi']),float(r['R_J']),float(r['R_full'])]; rows.append(rec)
  if r['R_phi']<bestR[0]: bestR=(r['R_phi'],rec); print('NEW best Rphi',bestR,'idx',idx,'time',round(time.time()-ts,1),flush=True)
  if r['R2']<bestR2[0]: bestR2=(r['R2'],rec)
  if (idx+1)%1000==0:
   print('progress',idx+1,'time',round(time.time()-ts,1),'D',Dmin,Dmax,'bestRphi',bestR[0],'bestR2',bestR2[0],flush=True)
   with open(OUT/'n18_shear_scan.json','w') as f: json.dump({'status':'partial','K15':K15,'rows_columns':['s0','s1','s2','s3','s4','D','R2','R_phi','R_J','R_full'],'rows':rows,'best_Rphi':bestR,'best_R2':bestR2,'Dmin':Dmin,'Dmax':Dmax,'wall_partial':round(time.time()-ts,1)},f)
 print('SCAN DONE',len(rows),'time',round(time.time()-ts,2),'D',Dmin,Dmax,'bestRphi',bestR,'bestR2',bestR2,flush=True)
 out['scan']={'rows_columns':['s0','s1','s2','s3','s4','D','R2','R_phi','R_J','R_full'],'rows':rows,'count':len(rows),'Dmin':Dmin,'Dmax':Dmax,'wall':round(time.time()-ts,2),'best_Rphi':bestR,'best_R2':bestR2}
 out['wall']=round(time.time()-t0,2)
 with open(OUT/'n18_shear_scan.json','w') as f: json.dump(out,f)
 print('wrote wall',out['wall'])
if __name__=='__main__': main()
