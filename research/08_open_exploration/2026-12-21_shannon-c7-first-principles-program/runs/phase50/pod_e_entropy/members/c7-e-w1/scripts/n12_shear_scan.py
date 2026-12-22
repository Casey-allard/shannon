#!/usr/bin/env python3
"""Phase-50 w1: verify Phase44 343 rank-1 shear extensions K12=[K9 | phi; 0 | L],
phi_i=s_i*w, w=v/3, v=(1,1,6), L=(1,2,3), s in F7^3; scan all343 from five n9 bases,
rank4/hitting2400/D-trie/R2/Rphi/RJ/Rfull; order variants (all66 swaps) on best."""
import sys,os,json,math,time,itertools
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from collections import Counter
from trie21 import trie_eval, build_D_mitm
from phi_collision import phi
from entropy_lib import OUT
P=7; L=[1,2,3]; v=[1,1,6]; winv=5 # 3^{-1} mod7; w=inv3*v; w.v=1
w=[(winv*x)%7 for x in v]
COEFF=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64)[1:]
BASES={
 'C1_Rphimin':[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]],
 'n9bestR2':[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],
 'n9bestRphi_ordered':[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],
 'orbit6_lead_split':[[1,1,2,4,6,4,0,0,0],[5,3,2,1,5,6,0,0,0],[0,0,0,0,0,0,1,2,3]],
 'orbit5_Kstar_split':[[0,2,3,1,1,0,0,0,0],[1,5,3,2,0,2,0,0,0],[0,0,0,0,0,0,1,2,3]],
 'n9bestgap':[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]],
}
def rank7(rows):
 M=[[int(x)%7 for x in r] for r in rows]; R=len(M); C=len(M[0]); rr=0
 for c in range(C):
  p=next((i for i in range(rr,R) if M[i][c]),None)
  if p is None: continue
  M[rr],M[p]=M[p],M[rr]; iv=pow(M[rr][c],5,7); M[rr]=[(x*iv)%7 for x in M[rr]]
  for i in range(R):
   if i!=rr and M[i][c]:
    f=M[i][c]; M[i]=[(M[i][k]-f*M[rr][k])%7 for k in range(C)]
  rr+=1
  if rr==R:break
 return rr
def hitting(K):
 V=(COEFF@np.array(K,dtype=np.int64))%7; bad=int(np.sum(~np.any((V==3)|(V==4),axis=1))); return bad
def make_K(K9,s):
 rows=[]
 for i in range(3):
  phi=[(int(s[i])*w[j])%7 for j in range(3)]
  rows.append(list(K9[i])+phi)
 rows.append([0]*9+L); return rows
def eval_order(K,order):
 # K columns reordered by order; use precomputed D via MITM and permute offsets
 D,Z,tD,ene=build_D_mitm(K,12); Dp=[tuple(int(d[order[j]]) for j in range(12)) for d,w in D]; WT=[float(w) for d,w in D]
 # trie DP same as trie21
 n=12; EC=np.zeros(n); EL=np.zeros(n); EH=np.zeros(n); EP=np.zeros(n)
 def rec(items,depth,den):
  groups={}
  for d,wt in items:
   z=d[depth]; groups.setdefault(z,[]).append((d,wt))
  q={z:sum(wt for d,wt in sub)/den for z,sub in groups.items()}; C=sum(x*x for x in q.values()); H=-sum(x*math.log(x) for x in q.values() if x>0); ph=phi(C); mass=den/Z
  EC[depth]+=mass*C; EL[depth]+=mass*(-math.log(C)); EH[depth]+=mass*H; EP[depth]+=mass*ph
  if depth==n-1:return
  for z,sub in groups.items(): rec(sub,depth+1,sum(wt for d,wt in sub))
 rec(list(zip(Dp,WT)),0,Z)
 Ea=sum(wt*sum(1 for x in d if x!=0) for d,wt in zip(Dp,WT))/Z; target=Ea*math.log(1/0.5549581320873712); Cfull=sum((wt/Z)**2 for wt in WT)
 return dict(order=[int(x) for x in order],D_size=len(D),R_J=float(np.sum(-np.log(EC))-target),R2=float(EL.sum()-target),R_phi=float(EP.sum()-target),R_full=float(-math.log(Cfull)-target),HminusL=float(EH.sum()-target))
def main():
 t0=time.time(); out={'definition':'K12 rows [K9_row_i | phi_i] (i=0..2), row3=[0|L], phi_i=s_i*w with w=inv3*v=(5,5,2), v=(1,1,6), L=(1,2,3), s in F7^3 (343). D12 depends only s_i=phi_i.v; prior Phase44 w1 01_n12_shear_scan.py uses same construction/D12 formula. Located: prior 117649-shear F7^9 u construction Phase29 w2; 343 is the rank-1 shear extension family from Phase44 w1.','w':w,'v':v,'L':L,'bases':{}}
 for nm,K9 in BASES.items():
  tb=time.time(); rows=[]; rf=0; hf=0; rankvals=Counter()
  for s in itertools.product(range(7),repeat=3):
   K=make_K(K9,s); rk=rank7(K); rankvals[rk]+=1
   if rk!=4: rf+=1; continue
   bad=hitting(K)
   if bad: hf+=1; continue
   r=trie_eval('shear',K,12,check_hit=False); rec={k:r[k] for k in ['D_size','R2','R_phi','R_J','R_full','HminusL','Ea','target','C_full']}; rec.update(s=[int(x) for x in s],K=K); rows.append(rec)
  br=min(rows,key=lambda x:x['R_phi']); b2=min(rows,key=lambda x:x['R2']); brj=min(rows,key=lambda x:x['R_J'])
  print('BASE',nm,'wall',round(time.time()-tb,2),'rankfail',rf,'hitfail',hf,'feasible',len(rows),'D range',min(x['D_size'] for x in rows),max(x['D_size'] for x in rows),flush=True)
  print(' bestRphi',br['R_phi'],'s',br['s'],'R2',br['R2'],'D',br['D_size'],'bestR2',b2['R2'],'s',b2['s'],'Rphi',b2['R_phi'],'D',b2['D_size'],flush=True)
  # order variants on best Rphi and best R2: all66 swaps
  ordres={}
  for tag,best in [('bestRphi',br),('bestR2',b2)]:
   sw=[]
   for i in range(12):
    for j in range(i+1,12):
     o=list(range(12)); o[i],o[j]=o[j],o[i]; rr=eval_order(best['K'],o); rr['swap']=[i,j]; sw.append(rr)
   bo=min(sw,key=lambda x:x['R_phi']); bo2=min(sw,key=lambda x:x['R2']); ordres[tag]={'swaps':len(sw),'base_s':best['s'],'base_Rphi':best['R_phi'],'base_R2':best['R2'],'best_swap_Rphi':bo,'best_swap_R2':bo2}
   print('  ORDER',tag,'bestSwapRphi',bo['R_phi'],'order',bo['order'],'R2',bo['R2'],'D',bo['D_size'],'bestSwapR2',bo2['R2'],'order',bo2['order'],'Rphi',bo2['R_phi'],flush=True)
  out['bases'][nm]={'K9':K9,'wall':round(time.time()-tb,2),'rankfail':rf,'hittingfail':hf,'feasible':len(rows),'rank_values':{str(k):int(v) for k,v in rankvals.items()},'D_min':min(x['D_size'] for x in rows),'D_max':max(x['D_size'] for x in rows),'best_Rphi':br,'best_R2':b2,'best_RJ':brj,'rows':rows,'order_variants':ordres}
 out['wall']=round(time.time()-t0,2)
 with open(OUT/'n12_shear_scan.json','w') as f: json.dump(out,f,indent=1)
 # print overall best
 allrb=[(nm,rec['best_Rphi']) for nm,rec in out['bases'].items()]; allr2=[(nm,rec['best_R2']) for nm,rec in out['bases'].items()]
 print('OVERALL Rphi',min(allrb,key=lambda x:x[1]['R_phi'])[0],min(allrb,key=lambda x:x[1]['R_phi'])[1]['R_phi'],'R2',min(allr2,key=lambda x:x[1]['R2'])[0],min(allr2,key=lambda x:x[1]['R2'])[1]['R2'],'wall',out['wall'])
if __name__=='__main__': main()
