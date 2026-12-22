"""01_exact_order_dp.py -- exact global min over all12! coordinate permutations for
R_phi, R2, R_J via subset DP on D12 sets: D171 primary, D149 secondary, D141 Phase29 Rphi-best."""
import importlib.util,itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1
D12=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8)
Ks={'D171_primary':np.array([[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]],dtype=int),
'D149_edit':np.array([[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]],dtype=int),
'D141_phase29_Rphi_best':np.array([[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]],dtype=int)}
def exact(D,w,verbose=True):
 nd=len(D); n=12; r=w/w.sum(); full=(1<<n)-1; nmask=1<<n; t=time.time()
 fphi=np.full((nmask,n),np.nan); fneg=np.full((nmask,n),np.nan); fJ=np.full((nmask,n),np.nan); fEC=np.full((nmask,n),np.nan)
 phicache={}
 def phi(C):
  key=round(float(C),12)
  v=phicache.get(key)
  if v is None: v=p36.phi7(C); phicache[key]=v
  return v
 for mask in range(nmask):
  if mask==full: continue
  coords=[i for i in range(n) if mask>>i&1]; size=len(coords)
  if size==0: keys=np.zeros(nd,dtype=np.int64)
  else:
   keys=np.zeros(nd,dtype=np.int64)
   for c in coords: keys=keys*7+D[:,c]
  uq,inv=np.unique(keys,return_inverse=True); ng=len(uq); gm=np.bincount(inv,weights=r,minlength=ng)
  for j in range(n):
   if mask>>j&1: continue
   sym=np.bincount(inv*7+D[:,j],weights=r,minlength=ng*7).reshape(ng,7)
   C=np.sum(sym*sym,axis=1)/(gm*gm)
   EC=float(np.sum(gm*C)); fEC[mask,j]=EC; fJ[mask,j]=-math.log(EC)
   fneg[mask,j]=float(np.sum(gm*(-np.log(C))))
   fphi[mask,j]=float(np.sum(gm*np.array([phi(c) for c in C])))
 if verbose: print(' precompute',round(time.time()-t,2),'s',flush=True)
 def dp(costs):
  INF=1e100; dpv=np.full(nmask,INF); par=[None]*nmask; dpv[0]=0
  for mask in range(nmask):
   if not np.isfinite(dpv[mask]): continue
   for j in range(n):
    if mask>>j&1: continue
    nv=mask|1<<j; v=dpv[mask]+costs[mask,j]
    if v<dpv[nv]: dpv[nv]=v; par[nv]=(mask,j)
  perm=[]; mv=full
  while mv:
   pm,j=par[mv]; perm.append(j); mv=pm
  return dpv[full],perm[::-1]
 out={}
 for key,costs in [('min_R_phi',fphi),('min_R2',fneg),('min_R_J',fJ)]:
  val,perm=dp(costs); st=p36.stats(D,w,perm,12); out[key]={'value':float(val),'order':perm,'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J'],'R_full':st['R_full'],'EC':st['EC']}
  if verbose: print(' ',key,val,'order',perm,'R2',st['R2'],'Rphi',st['R_phi'],flush=True)
 out['seconds']=round(time.time()-t,2); return out
def main():
 t0=time.time(); out={'D_sets':{}}
 for name,K in Ks.items():
  D=D12[np.all((D12.astype(np.int16)@K.T)%7==0,axis=1)]; wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); print('DSET',name,'D',len(D),flush=True)
  res=exact(D,w); res['D_size']=int(len(D)); res['Z']=float(w.sum()); res['K']=K.tolist(); res['weight_hist']={str(int(k)):int(v) for k,v in zip(*np.unique(wt,return_counts=True))}; out['D_sets'][name]=res
  json.dump(out,open(os.path.join(OUT,'01_exact_order_dp.json'),'w'),indent=1)
 out['thresholds']={'n9_Rphi':0.429682791149131,'previous_n12_Rphi_best':0.5738991436263481,'w1_previous_order_Rphi':0.5871870592492545}; out['below_n9_Rphi']=any(out['D_sets'][k]['min_R_phi']['value']<0.429682791149131 for k in out['D_sets']); out['below_zero_Rphi']=any(out['D_sets'][k]['min_R_phi']['value']<=0 for k in out['D_sets']); out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'01_exact_order_dp.json'),'w'),indent=1); print('SUMMARY',{k:(v['min_R_phi']['value'],v['min_R2']['value'],v['min_R_J']['value']) for k,v in out['D_sets'].items()},'below n9',out['below_n9_Rphi'],'below0',out['below_zero_Rphi'],'total',out['seconds'],flush=True)
if __name__=='__main__': main()
