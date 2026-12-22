#!/usr/bin/env python3
"""Phase-51 w1: verify n12 D141 rows & n15 product; scan all2401 rank-1 shears
K15=[K12_i|phi_i] i=0..3, row4=[0|L], phi_i=s_i*w, s in F7^4;
also n9+2 lines with343 one-block shears. Exact rank5/hitting16806/D-trie.
"""
import sys,os,json,math,time,itertools,functools
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from collections import Counter
from phi_collision import phi
from entropy_lib import OUT
from trie21 import trie_eval
P=7; u=1/(2*math.cos(math.pi/7)); ln1u=math.log(1/u); L=[1,2,3]; v=[1,1,6]; w=[5,5,2]
K12b=[[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]]
order12=[0,1,8,4,5,2,3,6,7,9,10,11]; K12=[[r[order12[j]] for j in range(12)] for r in K12b]
COEFF5=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int64)[1:]
# D12 box grouped by syndrome code
t0=time.time(); D12box=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int64); WT12=np.array([u**int(np.sum(r!=0)) for r in D12box])
syn=(D12box@np.array(K12,dtype=np.int64).T)%7; code=syn[:,0]*7**3+syn[:,1]*7**2+syn[:,2]*7+syn[:,3]
orderidx=np.argsort(code,kind='stable'); codes_sorted=code[orderidx]; bounds=np.searchsorted(codes_sorted,np.arange(P**4+1)); S=[D12box[orderidx[bounds[c]:bounds[c+1]]] for c in range(P**4)]; WSW=[WT12[orderidx[bounds[c]:bounds[c+1]]] for c in range(P**4)]
print('D12box',len(D12box),'groups',len(S),'kernel',len(S[0]),'time',round(time.time()-t0,2),flush=True)
d3s=[np.zeros((1,3),dtype=np.int64),np.array([v],dtype=np.int64),np.array([[-x%7 for x in v]],dtype=np.int64)]
wt3=[0,3,3]
phi_cache={}
def ph(C):
 key=round(float(C),12)
 z=phi_cache.get(key)
 if z is None: z=float(phi(C)); phi_cache[key]=z
 return z
def stats_D(D,W,n,labels=None):
 w=np.asarray(W,float); z=float(w.sum()); q=w/z
 # recursive group by prefixes via numpy grouping (same as vectorized evald)
 code=np.zeros(len(q),dtype=np.int64); EC=[]; Eneg=[]; Ephi=[]; EH=[]
 for i in range(n):
  pref=code; digit=D[:,i]
  up,inv=np.unique(pref,return_inverse=True); mass=np.bincount(inv,weights=q)
  # pair pref*7+digit; unique pref sorted
  pair=pref*7+digit; upair,invpair=np.unique(pair,return_inverse=True); masspair=np.bincount(invpair,weights=q)
  jp=np.searchsorted(up,upair//7); grp=(masspair/np.maximum(mass[jp],1e-300))**2; Csum=np.bincount(jp,weights=grp,minlength=len(up)); Csum=np.clip(Csum,1/7,1.0)
  # H per prefix
  pprob=np.bincount(invpair,weights=q); term=np.where(pprob>0,pprob*np.log(np.where(pprob>0,pprob,1)),0.0); Hpref=-np.bincount(jp,weights=term,minlength=len(up))
  phs=np.array([ph(c) for c in Csum]); Ephi.append(float(np.sum(mass*phs))); Eneg.append(float(np.sum(mass*(-np.log(Csum))))); EH.append(float(np.sum(mass*Hpref))); EC.append(float(np.sum(mass*Csum)))
  code=pair
 Ea=float(np.sum(q*np.sum(D!=0,axis=1))); target=Ea*ln1u; Cfull=float(np.sum(q*q)); EC=np.array(EC)
 return dict(Z=z,Ea=Ea,target=target,C_full=Cfull,EC=EC.tolist(),R_J=float(-np.sum(np.log(EC))-target),R2=float(np.sum(Eneg)-target),R_phi=float(np.sum(Ephi)-target),R_full=float(-math.log(Cfull)-target),HminusL=float(np.sum(EH)-target))
def rank7(rows):
 M=[[int(x)%7 for x in r] for r in rows]; R=len(M); C=len(M[0]); rr=0
 for c in range(C):
  k=next((i for i in range(rr,R) if M[i][c]),None)
  if k is None: continue
  M[rr],M[k]=M[k],M[rr]; iv=pow(M[rr][c],5,7); M[rr]=[(x*iv)%7 for x in M[rr]]
  for i in range(R):
   if i!=rr and M[i][c]:
    f=M[i][c]; M[i]=[(M[i][k]-f*M[rr][k])%7 for k in range(C)]
  rr+=1
  if rr==R:break
 return rr
def hitting15(K):
 V=(COEFF5@np.array(K,dtype=np.int64))%7; bad=int(np.sum(~np.any((V==3)|(V==4),axis=1))); return bad
def make_K15(K12,s):
 rows=[]
 for i in range(4):
  rows.append(list(K12[i])+[int(s[i])*w[j]%7 for j in range(3)])
 rows.append([0]*12+L); return rows
def eval_shear(K12,G,s):
 # G grouped D12 syndrome arrays global
 cneg=0;cpos=0
 for d in s: cneg=cneg*7+((-d)%7)
 for d in s: cpos=cpos*7+d
 parts=[]; ws=[]
 # d3=0 group0
 parts.append(np.hstack([G['S'][0],np.zeros((len(G['S'][0]),3),dtype=np.int64)])); ws.append(G['W'][0])
 parts.append(np.hstack([G['S'][cneg],np.tile(d3s[1],(len(G['S'][cneg]),1))])); ws.append(G['W'][cneg]*u**3)
 parts.append(np.hstack([G['S'][cpos],np.tile(d3s[2],(len(G['S'][cpos]),1))])); ws.append(G['W'][cpos]*u**3)
 D=np.vstack(parts); W=np.concatenate(ws); return D,W
G={'S':S,'W':WSW}
def main():
 t=time.time(); out={'K12':K12,'K12_base':K12b,'order12':order12,'v':v,'w':w,'L':L,'wall_D12build':round(time.time()-t,2)}
 # validate K12 and product K15
 r12=trie_eval('K12',K12,12,check_hit=False); print('K12',r12['D_size'],r12['R2'],r12['R_phi'],flush=True)
 K15prod=[r+[0,0,0] for r in K12]+[[0]*12+L]; r15=trie_eval('prod',K15prod,15,check_hit=False); badprod=hitting15(K15prod); rkprod=rank7(K15prod)
 print('PRODUCT K12ordered+L3 rank',rkprod,'bad',badprod,'D',r15['D_size'],'R2',r15['R2'],'Rphi',r15['R_phi'],'RJ',r15['R_J'],'Rfull',r15['R_full'],'HL',r15['HminusL'],flush=True)
 out['K12_metrics']={k:r12[k] for k in ['D_size','R2','R_phi','R_J','R_full','HminusL']}; out['product_K15']={'K':K15prod,'rank':rkprod,'hitting_bad_16806':badprod,'metrics':{k:r15[k] for k in ['D_size','R2','R_phi','R_J','R_full','HminusL']}}
 # validate eval_shear baseline s=0 against trie21
 D0,W0=eval_shear(K12,G,[0,0,0,0]); r0=stats_D(D0,W0,15); print('eval_shear baseline D',len(D0),'R2',r0['R2'],'Rphi',r0['R_phi'],flush=True); out['eval_shear_baseline_check']=r0
 # scan all2401 shears from K12 D141
 t=time.time(); rows=[]; rf=0; hf=0; best=(1e9,None); best2=(1e9,None)
 for idx,s in enumerate(itertools.product(range(7),repeat=4)):
  K=make_K15(K12,s); rk=rank7(K)
  if rk!=5: rf+=1; continue
  bad=hitting15(K)
  if bad: hf+=1; continue
  D,W=eval_shear(K12,G,s); rr=stats_D(D,W,15); rec={'s':[int(x) for x in s],'D':len(D),'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full'],'HminusL':rr['HminusL'],'Ea':rr['Ea'],'C_full':rr['C_full']}; rows.append(rec)
  if rr['R_phi']<best[0]: best=(rr['R_phi'],rec); print('NEW best Rphi',best[0],'s',s,'D',len(D),'R2',rr['R2'],flush=True)
  if rr['R2']<best2[0]: best2=(rr['R2'],rec)
  if len(rows)%200==0: print('shear',len(rows),'time',round(time.time()-t,1),'bestRphi',best[0],flush=True)
 print('SHEAR DONE count feasible',len(rows),'rankfail',rf,'hitfail',hf,'wall',round(time.time()-t,2),'bestRphi',best,'bestR2',best2,flush=True)
 out['D141_shears']={'total':2401,'rankfail':rf,'hittingfail':hf,'feasible':len(rows),'wall':round(time.time()-t,2),'best_Rphi':best[1],'best_R2':best2[1],'rows':rows}
 out['wall']=round(time.time()-t0,2)
 with open(OUT/'n15_shear_scan.json','w') as f: json.dump(out,f,indent=1)
 print('wrote wall',out['wall'])
if __name__=='__main__': main()
