"""01_perm_exhaustive_dp.py -- EXACT exhaustive min over all 9! coordinate
permutations for n9 K9 R2-min crystal using subset DP:
cost(permutation pi)=sum_{i=0}^{8} f(S_i,pi_i), S_i={pi_0..pi_{i-1}},
f depends only on prefix SET S and next coord j. DP over 2^9*9 states gives
global min for R2, Rphi, R_J (and max R_J). Also checks all 2^9 column signs.
"""
import itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1)
rows=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=int)
def phi7(C):
 C=min(1.0,max(1.0/7.0,float(C))); best=float('inf')
 for mm in range(1,8):
  if abs(C-1.0/mm)<1e-12: best=min(best,math.log(mm))
  if mm==1: continue
  for k in range(1,mm):
   pp=k/mm; var=C/mm-1/(mm*mm)
   if var<-1e-14: continue
   var=max(0.0,var); d=math.sqrt(var/(pp*(1-pp))); b=1/mm+(1-pp)*d; a=1/mm-pp*d
   if a<-1e-12 or b<-1e-12: continue
   a=max(a,0.0); b=max(b,0.0); H=-(k*b*math.log(b) if b>0 else 0.0)
   if a>0: H-=(mm-k)*a*math.log(a)
   best=min(best,H)
 return best
def main():
 t0=time.time(); out={'K':{'basis':rows.tolist()}}
 # verify K
 Kset=set()
 for coef in itertools.product(range(7),repeat=3):
  Kset.add(tuple((coef@rows%7).tolist()))
 non=[v for v in Kset if any(v)]; bad=[v for v in non if not any(x in (3,4) for x in v)]; interB=sum(1 for v in Kset if all(x in (0,1,2,5,6) for x in v))
 out['K_verify']={'size':len(Kset),'nonzero':len(non),'hitting_bad':len(bad),'K_intersect_B9':interB}
 # D=Kperp∩D9
 grid=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); mask=np.all((grid.astype(int)@rows.T)%7==0,axis=1); D=grid[mask].astype(int); w=np.array([U1**int(np.sum(d!=0)) for d in D]); r=w/w.sum(); nd=len(D)
 out['D']={'size':nd,'weight_sum':float(w.sum()),'weights_counts':{str(k):int(np.sum(np.sum(D!=0,axis=1)==k)) for k in range(10)}}
 Ea=float(np.sum(r*np.sum(D!=0,axis=1))); target=Ea*LN; Cfull=float(np.sum(r*r)); Rfull=-math.log(Cfull)-target
 out['invariants']={'E_a':Ea,'target':target,'C_full':Cfull,'R_full':Rfull,'H_minus_L9':6*math.log(7)-9*math.log(TH)}
 print('K',out['K_verify'],'D',nd,'Ea',Ea,'target',target,'Cfull',Cfull,'Rfull',Rfull,flush=True)
 # precompute f for each mask,j
 t=time.time(); nmask=1<<9; fneg=np.full((nmask,9),np.nan); fphi=np.full((nmask,9),np.nan); fEC=np.full((nmask,9),np.nan); fJ=np.full((nmask,9),np.nan)
 for maskv in range(nmask):
  coords=[i for i in range(9) if maskv>>i&1]; size=len(coords)
  if size==9: continue
  # prefix key per row from coords values
  if size==0: keys=np.zeros(nd,dtype=int)
  else:
   keys=np.zeros(nd,dtype=int)
   for c in coords: keys=keys*7+D[:,c]
  uq,inv=np.unique(keys,return_inverse=True); nm=len(uq); gm=np.bincount(inv,weights=r,minlength=nm)
  for j in range(9):
   if maskv>>j&1: continue
   # symbol sums per prefix group
   # use bincount over inv*7+D[:,j]
   sym=np.bincount(inv*7+D[:,j],weights=r,minlength=nm*7).reshape(nm,7)
   C=np.sum(sym*sym,axis=1)/(gm*gm); EC=float(np.sum(gm*C)); Eneg=float(np.sum(gm*(-np.log(C)))); Ephi=float(np.sum(gm*np.array([phi7(c) for c in C])))
   fneg[maskv,j]=Eneg; fphi[maskv,j]=Ephi; fEC[maskv,j]=EC; fJ[maskv,j]=-math.log(EC)
 print('precompute f time',round(time.time()-t,2),flush=True)
 # DP min for R2, Rphi, RJ; max for RJ
 def dp(costs,sign=1,start=None):
  INF=1e100; dpv=np.full(nmask,INF); par=np.full((nmask,9),-1,dtype=int); dpv[0]=0
  for maskv in range(nmask):
   if not np.isfinite(dpv[maskv]): continue
   for j in range(9):
    if maskv>>j&1: continue
    val=dpv[maskv]+sign*costs[maskv,j]; nv=maskv|1<<j
    if sign*(val-dpv[nv])<0: dpv[nv]=val; par[nv,j]=maskv
  # reconstruct: need parent chosen; track best last j at full mask
  full=nmask-1; bestj=max(range(9),key=lambda j: -sign*dpv[full]) # not right; reconstruct via bestprev array
  return dpv
 # carry parent explicitly
 def dp_parent(costs):
  INF=1e100; dpv=np.full(nmask,INF); parent=[None]*nmask; dpv[0]=0
  for maskv in range(nmask):
   if not np.isfinite(dpv[maskv]): continue
   for j in range(9):
    if maskv>>j&1: continue
    nv=maskv|1<<j; val=dpv[maskv]+costs[maskv,j]
    if val<dpv[nv]: dpv[nv]=val; parent[nv]=(maskv,j)
  perm=[]; mv=nmask-1
  while mv:
   pm,j=parent[mv]; perm.append(j); mv=pm
  perm=perm[::-1]; return dpv[nmask-1],perm
 minR2,ord2=dp_parent(fneg); minRphi,ordphi=dp_parent(fphi); minRJ,ordJ=dp_parent(fJ); maxneg,ordJmax=dp_parent(-fJ); maxRJ=-maxneg
 def path_stats(perm):
  maskv=0; EC=[]; EH=[]; Eneg=[]; Ephi=[]
  for j in perm:
   EC.append(float(fEC[maskv,j])); Eneg.append(float(fneg[maskv,j])); Ephi.append(float(fphi[maskv,j])); maskv|=1<<j
  R2=sum(Eneg)-target; Rphi=sum(Ephi)-target; RJ=float(sum(-math.log(x) for x in EC)-target)
  return {'perm':list(perm),'R_J':RJ,'R2':R2,'R_phi':Rphi,'EC_levels':EC,'Eneg_levels':Eneg,'Ephi_levels':Ephi}
 out['exact_dp']={'orders_covered':'all 9! via 512-subset shortest-path DP','min_R2':{'total_before_target':minR2,'R2':minR2-target,**path_stats(ord2)},'min_Rphi':{'total_before_target':minRphi,'R_phi':minRphi-target,**path_stats(ordphi)},'min_RJ':{'total_before_target':minRJ,'R_J':minRJ-target,**path_stats(ordJ)},'max_RJ':{'total_before_target':-maxRJ,'R_J':-maxRJ-target,**path_stats(ordJmax)}} if False else None
 out['exact_dp']={'orders_covered':'all 9! via 512-subset DP','min_R2':{'R2':minR2-target,**path_stats(ord2)},'min_Rphi':{'R_phi':minRphi-target,**path_stats(ordphi)},'min_RJ':{'R_J':minRJ-target,**path_stats(ordJ)},'max_RJ':{'R_J':-maxRJ-target,**path_stats(ordJmax)}}
 print('DP results',{k:{kk:round(vv,9) for kk,vv in v.items() if kk in ['R_J','R2','R_phi']} for k,v in out['exact_dp'].items() if k!='orders_covered'},flush=True)
 # baseline identity
 def full_stats(D,order):
  od=D[:,list(order)]; n=9; EC=[]; Eneg=[]; Ephi=[]; EH=[]
  for i in range(n):
   groups={}
   for j in range(len(od)):
    pref=tuple(od[j,:i].tolist()); sym=int(od[j,i]); groups.setdefault(pref,{})
    groups[pref][sym]=groups[pref].get(sym,0.0)+r[j]
   ec=en=ep=eh=0.0
   for pref,mp in groups.items():
    probs=np.array(list(mp.values())); tot=float(probs.sum()); dist=probs/tot; C=float(np.sum(dist*dist));
    ec+=tot*C; en+=tot*(-math.log(C)); ep+=tot*phi7(C); eh+=tot*(-np.sum(dist[dist>0]*np.log(dist[dist>0])))
   EC.append(ec); Eneg.append(en); Ephi.append(ep); EH.append(eh)
  return {'order':list(order),'R_J':float(-np.sum(np.log(EC))-target),'R2':float(np.sum(Eneg)-target),'R_phi':float(np.sum(Ephi)-target),'EC_levels':EC,'Eneg_levels':Eneg,'Ephi_levels':Ephi,'EH_levels':EH}
 base=full_stats(D,range(9)); out['baseline']=base; print('baseline',{k:round(base[k],10) for k in ['R_J','R2','R_phi']},flush=True)
 # random orders
 rng=np.random.default_rng(20261230); rr=[]
 for _ in range(5000):
  perm=rng.permutation(9).tolist(); maskv=0; r2=0; rp=0; rj=0
  for j in perm:
   r2+=fneg[maskv,j]; rp+=fphi[maskv,j]; rj+=fJ[maskv,j]; maskv|=1<<j
  rr.append((r2-target,rp-target,rj-target,perm))
 out['random_orders']={'n':len(rr),'min_R2':min(rr,key=lambda z:z[0])[:3],'min_Rphi':min(rr,key=lambda z:z[1])[:3],'min_RJ':min(rr,key=lambda z:z[2])[:3]}
 # sign flips all 512 at identity order: D'=sign*D mod7, weights same; check stats identical
 base_vals=(base['R_J'],base['R2'],base['R_phi']); maxdiff=0.0; t=time.time()
 for bits in range(512):
  signs=np.array([1 if (bits>>i)&1==0 else 6 for i in range(9)]); Ds=(D*signs)%7
  # prefix collision stats invariant; compare via direct full_stats using same weights r? r weights depend wt(D)=wt(Ds) yes
  st=full_stats(Ds,range(9)); maxdiff=max(maxdiff,abs(st['R_J']-base_vals[0]),abs(st['R2']-base_vals[1]),abs(st['R_phi']-base_vals[2]))
 out['sign_flips']={'n':512,'max_abs_diff_vs_baseline':float(maxdiff),'all_invariant':bool(maxdiff<1e-9),'statement':'R2,Rphi,RJ,Rfull invariant under independent coordinate sign flips (symbol relabelings); verified all512.'}
 out['R_full_invariant_under_order']=float(Rfull); out['seconds']=round(time.time()-t0,2)
 with open(os.path.join(OUT,'01_perm_exhaustive_dp.json'),'w') as f: json.dump(out,f,indent=1)
 print('sign maxdiff',maxdiff,'total',out['seconds']); print('wrote')
if __name__=='__main__': main()
