#!/usr/bin/env python3
"""Phase-61 w1: D153 n12 record baseline; all66 coordinate swaps; all288
single-entry edits; permutation hillclimb + simulated annealing restarts.
Exact trie21/phi evaluator, exact D offsets, no phi-grid interpolation."""
import sys,os,json,math,time,itertools
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from collections import Counter
from phi_collision import phi
from entropy_lib import OUT
from trie21 import trie_eval, build_D_mitm
P=7; N=12; DIM=4
K0=[[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]
COEFF=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64)[1:]
def rank_mod7(rows):
 M=[[int(x)%7 for x in row] for row in rows]; R=len(M); C=len(M[0]); rr=0
 for c in range(C):
  p=next((i for i in range(rr,R) if M[i][c]),None)
  if p is None: continue
  M[rr],M[p]=M[p],M[rr]; iv=pow(M[rr][c],5,7); M[rr]=[(x*iv)%7 for x in M[rr]]
  for i in range(R):
   if i!=rr and M[i][c]:
    f=M[i][c]; M[i]=[(M[i][k]-f*M[rr][k])%7 for k in range(C)]
  rr+=1
  if rr==R: break
 return rr
def bad_count(K):
 V=(COEFF@np.array(K,dtype=np.int64))%7; return int(np.sum(~np.any((V==3)|(V==4),axis=1)))
def rref_key(K):
 M=[[int(x)%7 for x in row] for row in K]; R=len(M); C=len(M[0]); rr=0
 for c in range(C):
  p=next((i for i in range(rr,R) if M[i][c]),None)
  if p is None: continue
  M[rr],M[p]=M[p],M[rr]; iv=pow(M[rr][c],5,7); M[rr]=[(x*iv)%7 for x in M[rr]]
  for i in range(R):
   if i!=rr and M[i][c]:
    f=M[i][c]; M[i]=[(M[i][k]-f*M[rr][k])%7 for k in range(C)]
  rr+=1
  if rr==R: break
 return tuple(tuple(row) for row in M) if rr==4 else None
def main():
 t0=time.time(); out={'K0':K0}; rank=rank_mod7(K0); bad=bad_count(K0); base=trie_eval('D153',K0,12,check_hit=True)
 print('BASE rank',rank,'bad',bad,'D',base['D_size'],'R2',base['R2'],'Rphi',base['R_phi'],'RJ',base['R_J'],'Rfull',base['R_full'],'HL',base['HminusL'],'hit',base['hitting'],flush=True)
 out['baseline']={'rank':rank,'hitting_bad_of_2400':bad,'trie_eval_hitting':bool(base['hitting']),'metrics':{k:base[k] for k in ['D_size','Z','Ea','target','C_full','R2','R_phi','R_J','R_full','HminusL','wall']},'EC':base['EC']}
 R0=base['R_phi']; R20=base['R2']
 Draw,Z,tD,ene=build_D_mitm(K0,12); D=[tuple(int(x) for x in d) for d,w in Draw]; WT=[float(w) for d,w in Draw]
 # fast order evaluator (exact permuted D offsets + recursive trie)
 def ev_order(order):
  items=[(tuple(d[order[j]] for j in range(12)),w) for d,w in zip(D,WT)]; n=12; EC=np.zeros(n); EL=np.zeros(n); EH=np.zeros(n); EP=np.zeros(n); nodes=[0]*n
  def rec(its,depth,den):
   groups={}
   for d,w in its:
    z=d[depth]; groups.setdefault(z,[]).append((d,w))
   mass={z:sum(w for d,w in sub) for z,sub in groups.items()}; q={z:v/den for z,v in mass.items()}; C=sum(v*v for v in q.values()); H=-sum(v*math.log(v) for v in q.values() if v>0); ph=phi(C); wt=den/Z
   nodes[depth]+=1; EC[depth]+=wt*C; EL[depth]+=wt*(-math.log(C)); EH[depth]+=wt*H; EP[depth]+=wt*ph
   if depth==n-1: return
   for z,sub in groups.items(): rec(sub,depth+1,mass[z])
  rec(items,0,Z); Ea=base['Ea']; target=base['target']; Cfull=base['C_full']
  return {'order':[int(x) for x in order],'D_size':len(D),'R2':float(EL.sum()-target),'R_phi':float(EP.sum()-target),'R_J':float(np.sum(-np.log(EC))-target),'R_full':float(-math.log(Cfull)-target),'HminusL':float(EH.sum()-target),'nodes_sum':int(sum(nodes))}
 # validate identity ev_order against baseline
 chk=ev_order(list(range(12))); print('ev_order check diff Rphi',chk['R_phi']-R0,flush=True); out['ev_order_identity_check']=chk
 # all66 swaps from identity order
 ts=time.time(); swaps=[]; ido=list(range(12))
 for i in range(12):
  for j in range(i+1,12):
   o=ido.copy(); o[i],o[j]=o[j],o[i]; r=ev_order(o); r['swap']=[i,j]; swaps.append(r)
 bR=min(swaps,key=lambda r:r['R_phi']); b2=min(swaps,key=lambda r:r['R2'])
 print('SWAPS',len(swaps),'wall',round(time.time()-ts,2),'bestRphi',bR,'bestR2',b2,flush=True)
 out['swaps']={'count':len(swaps),'wall':round(time.time()-ts,2),'best_Rphi':bR,'best_R2':b2,'worst_Rphi':max(r['R_phi'] for r in swaps),'worst_R2':max(r['R2'] for r in swaps),'rows':swaps}
 # all288 single-entry edits
 te=time.time(); edits=[]; rankfail=0; hitfail=0; feas=0; keys=Counter(); unique_feas=0
 for ri in range(4):
  for ci in range(12):
   old=K0[ri][ci]
   for new in range(7):
    if new==old: continue
    K2=[row[:] for row in K0]; K2[ri][ci]=new; rk=rank_mod7(K2)
    if rk!=4: rankfail+=1; continue
    bc=bad_count(K2)
    if bc!=0: hitfail+=1; continue
    feas+=1; key=rref_key(K2); keys[key]+=1
    r=trie_eval('edit',K2,12,check_hit=False); rec={'row':ri,'col':ci,'old':old,'new':new,'D_size':r['D_size'],'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':r['R_full'],'HminusL':r['HminusL']}; rec['is_new_rowspace']=bool(keys[key]==1); edits.append(rec)
 print('EDITS total288 wall',round(time.time()-te,2),'rankfail',rankfail,'hitfail',hitfail,'feasible',feas,'unique_rowspaces',len(keys),'belowR0',sum(x['R_phi']<R0-1e-12 for x in edits),flush=True)
 be=min(edits,key=lambda r:r['R_phi']); be2=min(edits,key=lambda r:r['R2'])
 print('BEST EDIT Rphi',be,'BEST EDIT R2',be2,flush=True)
 out['edits']={'total':288,'rankfail':rankfail,'hittingfail':hitfail,'feasible':feas,'unique_rowspaces':len(keys),'wall':round(time.time()-te,2),'best_Rphi':be,'best_R2':be2,'rows':edits}
 # hillclimb swaps from starts
 def hill(start,obj='R_phi',maxsteps=25):
  cur=list(map(int,start)); r=ev_order(cur); hist=[{'step':0,'order':cur[:],'value':r[obj],'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':r['R_full']}]; ne=0
  for step in range(maxsteps):
   bestv=r[obj]; besto=None; bestr=None
   for i in range(12):
    for j in range(i+1,12):
     o=cur[:]; o[i],o[j]=o[j],o[i]; rr=ev_order(o); ne+=1
     if rr[obj]<bestv-1e-13: bestv=rr[obj]; besto=o; bestr=rr
   if besto is None: break
   cur=besto; r=bestr; hist.append({'step':step+1,'order':cur[:],'value':r[obj],'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':r['R_full']})
  return {'start':list(map(int,start)),'obj':obj,'final_order':cur,'final':{k:r[k] for k in ['R2','R_phi','R_J','R_full','D_size']},'steps':len(hist)-1,'evals':ne,'history':hist}
 rng=np.random.default_rng(6101)
 hR0=hill(list(range(12)),'R_phi'); h20=hill(list(range(12)),'R2'); print('HILL Rphi',hR0['final'],'steps',hR0['steps'],flush=True); print('HILL R2',h20['final'],'steps',h20['steps'],flush=True)
 out['hillclimb']={'Rphi_from_identity':hR0,'R2_from_identity':h20,'Rphi_restarts':[],'R2_restarts':[]}
 for obj,key,basehill in [('R_phi','Rphi_restarts',hR0),('R2','R2_restarts',h20)]:
  for k in range(8):
   st=list(rng.permutation(12)); h=hill(st,obj); out['hillclimb'][key].append(h)
   if h['final'][obj]<basehill['final'][obj]-1e-13: basehill=h # not used ordering; track separately below
  best=min(out['hillclimb'][key],key=lambda h:h['final'][obj]); print('HILL RESTART best',obj,best['final'],'steps',best['steps'],flush=True)
 # SA multiple restarts
 def sa(start,seed,iters=1200,obj='R_phi',T0=0.04,T1=0.0002):
  rng2=np.random.default_rng(seed); cur=list(map(int,start)); r=ev_order(cur); best=dict(r); best_order=cur[:]; hist=[]; ev=1; t=T0
  for it in range(iters):
   typ=rng2.random()
   if typ<0.65:
    i,j=rng2.choice(12,size=2,replace=False); o=cur[:]; o[i],o[j]=o[j],o[i]
   elif typ<0.85:
    i,j=sorted(rng2.choice(12,size=2,replace=False)); o=cur[:i]+cur[i+1:j+1]+[cur[i]]+cur[j+1:]
   else:
    i,j=sorted(rng2.choice(12,size=2,replace=False)); o=cur[:]; o[i:j+1]=reversed(o[i:j+1])
   rr=ev_order(o); ev+=1; t=T0*(T1/T0)**((it+1)/iters); delta=rr[obj]-r[obj]
   if delta<0 or rng2.random()<math.exp(-delta/max(t,1e-12)):
    cur=o; r=rr
    if rr[obj]<best[obj]-1e-13:
     best=dict(rr); best_order=cur[:]
   if (it+1)%200==0: hist.append({'iter':it+1,'cur_value':r[obj],'best_value':best[obj],'temp':t})
  return {'seed':seed,'start':list(map(int,start)),'iters':iters,'evals':ev,'best_order':best_order,'best':{k:best[k] for k in ['R2','R_phi','R_J','R_full','D_size']},'cur_final':{k:r[k] for k in ['R2','R_phi','R_J','R_full','D_size']},'history':hist}
 ts=time.time(); sa_R=[]; sa_2=[]
 for k in range(8):
  st=list(range(12)) if k==0 else list(rng.permutation(12)); h=sa(st,6100+k,1200,'R_phi'); sa_R.append(h)
  st2=list(range(12)) if k==0 else list(rng.permutation(12)); h2=sa(st2,6200+k,1200,'R2'); sa_2.append(h2)
 print('SA wall',round(time.time()-ts,2),'best Rphi',min(h['best']['R_phi'] for h in sa_R),'best R2',min(h['best']['R2'] for h in sa_2),flush=True)
 out['sa']={'iters_per_restart':1200,'restarts_each_obj':8,'wall':round(time.time()-ts,2),'Rphi':sa_R,'R2':sa_2,'best_Rphi':min(sa_R,key=lambda h:h['best']['R_phi']),'best_R2':min(sa_2,key=lambda h:h['best']['R2'])}
 # summaries
 allR=[('identity',R0,list(range(12)),base['D_size'],R20)]+[('swap',r['R_phi'],r['order'],r['D_size'],r['R2']) for r in swaps]+[('hill',h['final']['R_phi'],h['final_order'],h['final']['D_size'],h['final']['R2']) for h in [hR0,h20]+out['hillclimb']['Rphi_restarts']+out['hillclimb']['R2_restarts']]+[('sa',h['best']['R_phi'],h['best_order'],h['best'].get('D_size'),h['best']['R2']) for h in sa_R+sa_2]
 bestall=min(allR,key=lambda x:x[1]); out['best_overall_order_search']={'kind':bestall[0],'R_phi':bestall[1],'order':bestall[2],'D':bestall[3],'R2':bestall[4]}
 out['best_vs_record']={'record_Rphi':0.565016543052,'best_found_Rphi':bestall[1],'below_record':bool(bestall[1]<0.565016543052-1e-10),'margin':bestall[1]-0.565016543052}
 out['below_baseline_counts']={'swaps':int(sum(r['R_phi']<R0-1e-12 for r in swaps)),'edits':int(sum(r['R_phi']<R0-1e-12 for r in edits)),'hill_or_sa':int(sum(x[1]<R0-1e-12 for x in allR))}
 out['wall']=round(time.time()-t0,2)
 with open(OUT/'n12_d153_search.json','w') as f: json.dump(out,f,indent=1)
 print('BEST ALL',out['best_overall_order_search'],out['best_vs_record'],'below',out['below_baseline_counts'],'wall',out['wall'],flush=True)
if __name__=='__main__': main()
