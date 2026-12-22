"""04_exact_order_best.py -- validate best K and exact subset DP over all12! orders."""
import importlib.util,itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1
D12=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); CO=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int8); CO=CO[np.any(CO!=0,axis=1)]
def rank_mod(M):
 M=np.array(M,dtype=int)%7; rows,cols=M.shape; r=0
 for c in range(cols):
  piv=next((i for i in range(r,rows) if M[i,c]%7),None)
  if piv is None: continue
  M[[r,piv]]=M[[piv,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=M[r]*inv%7
  for i in range(rows):
   if i!=r and M[i,c]%7:
    f=M[i,c]%7; M[i]=(M[i]-f*M[r])%7
  r+=1
 return r
def main():
 st=json.load(open(os.path.join(OUT,'02_anneal_state.json'))); best=st['best']; K=np.array(best['K'],dtype=int); rank=rank_mod(K); Kv=(CO.astype(np.int16)@K)%7; bad=int(np.sum(~np.any((Kv==3)|(Kv==4),axis=1)))
 mask=np.all((D12.astype(np.int16)@K.T)%7==0,axis=1); D=D12[mask]; wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); stt=p36.stats(D,w,list(range(12)),12)
 nd=len(D); n=12; r=w/w.sum(); full=(1<<n)-1; nmask=1<<n; t=time.time(); fphi=np.full((nmask,n),np.nan); fneg=np.full((nmask,n),np.nan); fJ=np.full((nmask,n),np.nan); phicache={}
 def phi(C):
  key=round(float(C),12); v=phicache.get(key)
  if v is None: v=p36.phi7(C); phicache[key]=v
  return v
 for m in range(nmask):
  if m==full: continue
  coords=[i for i in range(n) if m>>i&1]; keys=np.zeros(nd,dtype=np.int64)
  for c in coords: keys=keys*7+D[:,c]
  uq,inv=np.unique(keys,return_inverse=True); ng=len(uq); gm=np.bincount(inv,weights=r,minlength=ng)
  for j in range(n):
   if m>>j&1: continue
   sym=np.bincount(inv*7+D[:,j],weights=r,minlength=ng*7).reshape(ng,7); C=np.sum(sym*sym,axis=1)/(gm*gm); EC=float(np.sum(gm*C))
   fneg[m,j]=float(np.sum(gm*(-np.log(C)))); fJ[m,j]=-math.log(EC); fphi[m,j]=float(np.sum(gm*np.array([phi(c) for c in C])))
 def dp(costs):
  INF=1e100; dpv=np.full(nmask,INF); par=[None]*nmask; dpv[0]=0
  for m in range(nmask):
   if not np.isfinite(dpv[m]): continue
   for j in range(n):
    if m>>j&1: continue
    nv=m|1<<j; v=dpv[m]+costs[m,j]
    if v<dpv[nv]: dpv[nv]=v; par[nv]=(m,j)
  perm=[]; mv=full
  while mv: pm,j=par[mv]; perm.append(j); mv=pm
  return float(dpv[full]),perm[::-1]
 dres={}
 for nm,costs in [('min_R_phi',fphi),('min_R2',fneg),('min_R_J',fJ)]:
  val,perm=dp(costs); sr=p36.stats(D,w,perm,12); dres[nm]={'value':val,'order':perm,'R2':sr['R2'],'R_phi':sr['R_phi'],'R_J':sr['R_J'],'R_full':sr['R_full'],'EC':sr['EC']}
 out={'K12_best':K.tolist(),'order_best_identity':list(range(12)),'rank_mod7':rank,'hitting_nonzero':len(CO),'hitting_bad':bad,'D_direct_enum':int(len(D)),'R_phi':stt['R_phi'],'R2':stt['R2'],'R_J':stt['R_J'],'R_full':stt['R_full'],'E_a':stt['E_a'],'target':stt['target'],'C_full':stt['C_full'],'EC':stt['EC'],'exact_order_dp':dres,'dp_seconds':round(time.time()-t,2),'matches_D153':bool(abs(stt['R_phi']-0.5650165430592486)<1e-8),'below_D153':bool(stt['R_phi']<0.5650165430592486-1e-8)}
 json.dump(out,open(os.path.join(OUT,'04_exact_order_best.json'),'w'),indent=1); print('rank',rank,'bad',bad,'D',len(D),'Rphi',stt['R_phi'],'R2',stt['R2'],'RJ',stt['R_J'],'Rfull',stt['R_full'],'Ea',stt['E_a'],'target',stt['target'],'Cfull',stt['C_full']); print('DP',[(k,v['value'],v['order'],v['R_phi']) for k,v in dres.items()],'sec',out['dp_seconds'],flush=True)
if __name__=='__main__': main()
