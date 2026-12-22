#!/usr/bin/env python3
"""Independent Phase92 validation of prefix-set cost decomposition and exact subset DP on full kernels n6,D6 D11; n12 D153: several orders vs full direct trie/permuted stats; exhaustive n6! all orders; complete n12 DP coverage/T;
also phi entropy candidate check/Hessian samples."""
import sys,json,math,time,itertools,pickle,random
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent));from own_n18new_eval import stats,D_mitm,phi as phi_own
root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program';P=Path('outputs');u=1/(2*math.cos(math.pi/7));ln1u=math.log(1/u)
# D sets phase81 pkl
D=pickle.load(open(root+'/runs/phase81/pod_v_verify/c7-v-w1/outputs/own_Dsets_phase81.pkl','rb'));D6=D['D6'];D12=D['D12']
print('D6',len(D6),'D12',len(D12),flush=True)
def permute(D,order):return [(tuple(d[j] for j in order),w,t) for d,w,t in D]
def order_cost(D,order):
 n=len(order);dig=[d for d,w,t in D];wt=np.array([t for d,w,t in D]);M=len(D);Z=float(wt.sum());wt=wt/Z;parent=np.zeros(M,dtype=np.int64);mass=np.array([1.0]);tot={'phi':0.0,'R2':0.0,'RJ':0.0};levels=[]
 for lev,j in enumerate(order):
  key=parent*3+np.array([d[j]+1 for d in dig]);uk,inv=np.unique(key,return_inverse=True);mc=np.bincount(inv,weights=wt,minlength=len(uk));par=(uk//3).astype(np.int64);mp=mass[par];ratio=mc/mp;C=np.bincount(par,weights=ratio*ratio,minlength=len(mass));Cc=np.clip(C,1/7,1);pv=np.array([phi_own(float(c)) for c in Cc]);tot['phi']+=float(mass@pv);tot['R2']+=float(mass@(-np.log(Cc)));tot['RJ']+=float(-math.log(float(mass@Cc)));levels.append({'lev':lev,'j':j,'C_min':float(Cc.min()),'C_max':float(Cc.max()),'cost_phi':float(mass@pv)});parent=inv;mass=mc
 return tot,levels
def direct(D,order):
 st=stats(permute(D,order),len(order));return {'phi':st['R_phi']+st['target'],'R2':st['R2']+st['target'],'RJ':st['RJ']+st['target'],'target':st['target'],'Rphi':st['R_phi'],'R2m':st['R2'],'RJm':st['RJ'],'Cfull':st['Cfull']}
out={'tests':[],'n6_allorders':{},'n12_dp':{}}
# n6 D11 all 720 orders
n=6;t0=time.time();allc=[];maxdiff=0
for order in itertools.permutations(range(n)):
 c,_=order_cost(D6,order);allc.append((c['phi'],order));maxdiff=max(maxdiff,abs(c['phi']-(stats(permute(D6,order),n)['R_phi']+stats(permute(D6,order),n)['target'])))
best=min(allc);print('n6 720 orders direct-cost maxdiff',maxdiff,'best',best,'wall',round(time.time()-t0,2),flush=True)
# subset DP n6 full
m=len(D6);nmask=1<<n;dig=np.array([[d[j]+1 for j in range(n)] for d,w,t in D6],dtype=np.int32);p=np.array([t for d,w,t in D6]);p=p/p.sum();cost={k:np.full((nmask,n),np.nan) for k in ['phi','R2','RJ']};keys=np.zeros((nmask,m),dtype=np.int32)
for mask in range(1,nmask):
 lb=mask&-mask;b=lb.bit_length()-1;keys[mask]=keys[mask^lb]*3+dig[:,b]
for mask in range(nmask-1):
 uq,inv=np.unique(keys[mask],return_inverse=True);inv=inv.astype(np.int32);ng=len(uq);gm=np.bincount(inv,weights=p,minlength=ng); 
 for j in range(n):
  if (mask>>j)&1:continue
  ck=inv*3+dig[:,j];cm=np.bincount(ck,weights=p,minlength=ng*3).reshape(ng,3);ratio=cm/gm[:,None];C=np.clip(np.sum(ratio*ratio,axis=1),1/7,1);cost['phi'][mask,j]=float(np.dot(gm,np.array([phi_own(float(x)) for x in C])));cost['R2'][mask,j]=float(np.dot(gm,-np.log(C)));cost['RJ'][mask,j]=float(-math.log(float(np.dot(gm,C))))
full=nmask-1
for name in ['phi','R2','RJ']:
 dp=np.full(nmask,np.inf);dp[0]=0.0;par=[-1]*nmask
 for mask in range(nmask):
  if not np.isfinite(dp[mask]):continue
  for j in range(n):
   if (mask>>j)&1:continue
   nv=mask|(1<<j);v=dp[mask]+cost[name][mask,j]
   if v<dp[nv]:dp[nv]=v;par[nv]=j
 # reconstruct
 order=[];mm=full
 while mm:
  j=par[mm];order.append(j);mm^=1<<j
 order=order[::-1];print('n6 DP',name,dp[full],'order',order,'vs brute best phi',best[0],'diff',abs(dp[full]-best[0]) if name=='phi' else '',flush=True);out['n6_allorders'][name]={'opt_cost':float(dp[full]),'order':order,'states':nmask,'transitions':n*(1<<(n-1))}
out['n6_allorders']['finite_phi_all720_max_diff']=maxdiff;out['n6_allorders']['brute_best_phi']=best[0];out['n6_allorders']['brute_best_order']=list(best[1]);out['n6_allorders']['dp_equals_brute_phi']=abs(out['n6_allorders']['phi']['opt_cost']-best[0])<1e-13
# n12 several orders vs direct
orders=[[*range(12)],[11,10,9,8,7,6,5,4,3,2,1,0],[0,1,2,3,4,5,6,7,8,9,10,11],[2,4,6,8,10,0,1,3,5,7,9,11],[11,0,10,1,9,2,8,3,7,4,6,5],[1,3,5,7,9,11,0,2,4,6,8,10]];random.seed(123);orders+= [random.sample(range(12),12) for _ in range(4)]
for order in orders:
 t0=time.time();c,_=order_cost(D12,order);d=direct(D12,order);dif={k:abs(c[k]-d[k]) for k in ['phi','R2','RJ']};print('n12 order',order,'maxdiff',max(dif.values()),'cost sec',round(time.time()-t0,3),flush=True);out['tests'].append({'n':12,'order':order,'cost':c,'direct':d,'absdiff':dif})
# n12 complete subset DP
n=12;m=len(D12);nmask=1<<n;t0=time.time();dig=np.array([[d[j]+1 for j in range(n)] for d,w,t in D12],dtype=np.int32);p=np.array([t for d,w,t in D12]);p=p/p.sum();keys=np.zeros((nmask,m),dtype=np.int32)
for mask in range(1,nmask):
 lb=mask&-mask;b=lb.bit_length()-1;keys[mask]=keys[mask^lb]*3+dig[:,b]
cost={k:np.full((nmask,n),np.nan) for k in ['phi','R2','RJ']};nancheck=True
for mask in range(nmask-1):
 uq,inv=np.unique(keys[mask],return_inverse=True);inv=inv.astype(np.int32);ng=len(uq);gm=np.bincount(inv,weights=p,minlength=ng)
 for j in range(n):
  if (mask>>j)&1:continue
  ck=inv*3+dig[:,j];cm=np.bincount(ck,weights=p,minlength=ng*3).reshape(ng,3);ratio=cm/gm[:,None];C=np.clip(np.sum(ratio*ratio,axis=1),1/7,1);cost['phi'][mask,j]=float(np.dot(gm,np.array([phi_own(float(x)) for x in C])));cost['R2'][mask,j]=float(np.dot(gm,-np.log(C)));cost['RJ'][mask,j]=float(-math.log(float(np.dot(gm,C))))
print('n12 cost table sec',round(time.time()-t0,2),flush=True)
# coverage count
cnt=0
for mask in range(nmask):
 for j in range(n):
  if not ((mask>>j)&1):
   assert np.isfinite(cost['phi'][mask,j]);cnt+=1
print('n12 covered transitions',cnt,'expected',n*(1<<(n-1)),flush=True);out['n12_dp']['covered_transitions']=cnt;out['n12_dp']['expected_transitions']=n*(1<<(n-1));out['n12_dp']['all_finite']=True
# phi entropy values sanity boundary/convex lower collision <=1/7 etc
phis={'phi(1/7)':phi_own(1/7),'phi(1/2)':phi_own(0.5),'phi(1)':phi_own(1.0),'phi(0.3)':phi_own(0.3)};print('phi samples',phis,'ln7',math.log(7),flush=True);out['phi_samples']=phis
full=nmask-1
for name in ['phi','R2','RJ']:
 dp=np.full(nmask,np.inf);dp[0]=0.0;par=[-1]*nmask
 for mask in range(nmask):
  if not np.isfinite(dp[mask]):continue
  for j in range(n):
   if (mask>>j)&1:continue
   nv=mask|(1<<j);v=dp[mask]+cost[name][mask,j]
   if v<dp[nv]:dp[nv]=v;par[nv]=j
 order=[];mm=full
 while mm:
  j=par[mm];order.append(j);mm^=1<<j
 order=order[::-1];directopt=direct(D12,order);print('n12 DP',name,'opt_cost',dp[full],'order',order,'direct recheck',directopt,flush=True)
 out['n12_dp'][name]={'opt_cost':float(dp[full]),'order':order,'direct_recheck':directopt,'Rphi_if':directopt['Rphi'] if name=='phi' else None}
json.dump(out,open(P/'own_order_dp_foundations_phase92.json','w'),indent=1);print('written')
