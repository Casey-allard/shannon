#!/usr/bin/env python3
"""Independent validation of phi(C), prefix-set additive costs, and complete subset DP on small n9/n12."""
import os,sys,json,math,time,itertools,functools
import numpy as np
CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
LN7=math.log(7.0); U1=1.0/(2*math.cos(math.pi/7))
@functools.lru_cache(maxsize=None)
def phi(C):
 C=float(C)
 if C>=1.0: return 0.0
 if C<=1.0/7.0: return LN7
 best=float('inf')
 for m in range(2,8):
  val=m*C-1.0
  if val < -1e-13: continue
  val=max(val,0.0)
  for k in range(1,m):
   l=m-k; dd=math.sqrt(val/(k*l)); a=(1.0-k*dd)/m
   if a < -1e-12: continue
   b=a+dd
   if b<=0: continue
   H=-k*b*math.log(b)
   if a>1e-300: H-=l*a*math.log(a)
   if H<best: best=H
 if best==float('inf'): raise ValueError(C)
 return best
def trie_prefix_cost(D,wt,order):
 D=np.asarray(D,dtype=np.int64); w=U1**wt.astype(float); p=w/w.sum(); target=-math.log(7.0)+(21.0/2.0)*math.log(U1**2/(1+U1**2)*7.0) if False else None
 # target follows same standard used by audit_lib: fixed target formula independent of order; get via trie_float baseline
 dig=(D+1).astype(np.int64); m,n=D.shape; parent=np.zeros(m,dtype=np.int64); mass=np.array([1.0]); tot={'phi':0.0,'R2':0.0,'RJ':0.0}
 for lev in range(n):
  key=parent*3+dig[:,order[lev]]; uk,inv=np.unique(key,return_inverse=True); mc=np.bincount(inv,weights=p,minlength=len(uk)); par=(uk//3).astype(np.int64); mp=mass[par]; ratio=mc/mp; C=np.bincount(par,weights=ratio*ratio,minlength=len(mass)); Cc=np.clip(C,1/7,1)
  pv=np.array([phi(c) for c in Cc]); tot['phi']+=float(mass@pv); tot['R2']+=float(mass@(-np.log(Cc))); tot['RJ']+=float(-math.log(float(mass@Cc))); parent=inv.astype(np.int64); mass=mc
 return tot
def subset_dp(D,wt,n):
 m=D.shape[0]; w=U1**wt.astype(float); p=w/w.sum(); dig=(D+1).astype(np.int32); nmask=1<<n; t=time.time(); keys=np.zeros((nmask,m),dtype=np.int32)
 for mask in range(1,nmask):
  lb=mask&-mask; b=lb.bit_length()-1; keys[mask]=keys[mask^lb]*3+dig[:,b]
 cost_phi=np.full((nmask,n),np.nan); cost_R2=np.full((nmask,n),np.nan); cost_RJ=np.full((nmask,n),np.nan)
 for mask in range(nmask):
  if mask==nmask-1: continue
  uq,inv=np.unique(keys[mask],return_inverse=True); inv=inv.astype(np.int32); ng=len(uq); gm=np.bincount(inv,weights=p,minlength=ng).astype(float)
  for j in range(n):
   if (mask>>j)&1: continue
   ck=inv*3+dig[:,j]; cm=np.bincount(ck,weights=p,minlength=ng*3).reshape(ng,3); ratio=cm/gm[:,None]; C=np.sum(ratio*ratio,axis=1); Cc=np.clip(C,1/7,1); pv=np.array([phi(c) for c in Cc]); cost_phi[mask,j]=np.dot(gm,pv); cost_R2[mask,j]=np.dot(gm,-np.log(Cc)); cost_RJ[mask,j]=-math.log(float(np.dot(gm,Cc)))
 out={'n':n,'D':m,'n_states':nmask,'cost_seconds':time.time()-t}
 for nm,cost in [('phi',cost_phi),('R2',cost_R2),('RJ',cost_RJ)]:
  dp=np.full(nmask,np.inf); dp[0]=0.0
  for mask in range(nmask):
   base=dp[mask]
   for j in range(n):
    if (mask>>j)&1: continue
    nv=mask|(1<<j); v=base+cost[mask,j]
    if v<dp[nv]: dp[nv]=v
  # count tight optimal paths with tolerance 1e-10
  cnt=np.zeros(nmask,dtype=object); cnt[0]=1
  for mask in range(nmask):
   if cnt[mask]==0: continue
   for j in range(n):
    if (mask>>j)&1: continue
    nv=mask|(1<<j)
    if dp[mask]+cost[mask,j] <= dp[nv]+1e-10: cnt[nv]+=cnt[mask]
  # reconstruct lex smallest saturated
  order=[]; mask=0
  while mask!=nmask-1:
   for j in range(n):
    if (mask>>j)&1: continue
    nv=mask|(1<<j)
    if dp[mask]+cost[mask,j] <= dp[nv]+1e-10:
     order.append(j); mask=nv; break
  out[nm]={'opt_cost':float(dp[nmask-1]),'n_optimal_orders':int(cnt[nmask-1]),'lex_order':order}
 return out
out={'phase':92,'precision':'float64 prefix cost validation; n9 complete DP; n12 direct orders only; Decimal authoritative metrics from audit_lib independent'}
# n9 K_ORDER D47
K9=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
D9=A.build_D_mitm(K9); wt9=A.weight_hist(D9); wt9=np.array([wt9[w] if w*wt9[w] else 0 for w in [1,3,4,5,6,7,8]]) if False else None
# derive weights aligned to D9 rows directly
wt9=np.sum(D9!=0,axis=1).astype(np.int64); p9=U1**wt9.astype(float); p9=p9/p9.sum()
tf9=A.trie_float(D9); target9=float(tf9['target'])
# direct order tests: identity, reversed, random
orders9=[list(range(9)),list(reversed(range(9))),[0,2,1,3,4,5,6,7,8],[1,2,0,3,4,5,6,7,8],[8,7,6,5,4,3,2,1,0]]
out['n9_tests']=[]
for o in orders9:
 c=trie_prefix_cost(D9,wt9,o); t=A.trie_float(D9,order=o); row={'order':o,'direct_cost_phi_minus_target':c['phi']-target9,'trie_R_phi':float(t['R_phi']),'diff_phi':c['phi']-target9-float(t['R_phi']),'direct_R2_minus_target':c['R2']-target9,'trie_R2':float(t['R2']),'diff_R2':c['R2']-target9-float(t['R2']),'direct_RJ_minus_target':c['RJ']-target9,'trie_RJ':float(t['R_J']),'diff_RJ':c['RJ']-target9-float(t['R_J'])}; out['n9_tests'].append(row); print('N9TEST',o,'phi diff',row['diff_phi'],'R2 diff',row['diff_R2'],'RJ diff',row['diff_RJ'],flush=True)
print('n9 identity trie',tf9['R_phi'],tf9['R2'],tf9['R_J'],'target',target9,flush=True)
dp9=subset_dp(D9,wt9,9); out['n9_dp']=dp9; print('N9DP',json.dumps({k:v for k,v in dp9.items() if k!='cost_seconds'}),flush=True)
# phi sanity at special points / grid
phis=[phi(c) for c in ([1/7,0.2,1/4,0.3,1/3,0.4,0.5,0.6,0.7,0.8,0.9,1.0])]; out['phi_samples']={'Cs':[1/7,0.2,1/4,0.3,1/3,0.4,0.5,0.6,0.7,0.8,0.9,1.0],'phi':phis}; print('PHI samples min/max',min(phis),max(phis),'ln7',LN7,flush=True)
# n12 D153 direct order tests identity and phase86 ALT order [0,1,8,3,4,11,10,9,7,6,5,2]
K12=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
D12=A.build_D_mitm(K12); wt12=np.sum(D12!=0,axis=1).astype(np.int64); target12=float(A.trie_float(D12)['target']); out['n12_tests']=[]
for o in [list(range(12)),[0,1,8,3,4,11,10,9,7,6,5,2]]:
 c=trie_prefix_cost(D12,wt12,o); t=A.trie_float(D12,order=o); row={'order':o,'direct_phi_minus_target':c['phi']-target12,'trie_R_phi':float(t['R_phi']),'diff_phi':c['phi']-target12-float(t['R_phi']),'diff_R2':c['R2']-target12-float(t['R2']),'diff_RJ':c['RJ']-target12-float(t['R_J'])}; out['n12_tests'].append(row); print('N12TEST',o,'phi diff',row['diff_phi'],'R2 diff',row['diff_R2'],'RJ diff',row['diff_RJ'],flush=True)
json.dump(out,open(MY+'/outputs/audit_phase92_order_dp_validation_clean.json','w'),indent=2); print('DONE')
