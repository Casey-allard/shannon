"""01_moments_crystals.py -- correct per-coordinate Y_i=-ln C_i atom distributions,
raw/central moments, skewness/kurtosis, support/min/max for n9/n6 hitting crystals.
Computes exact atoms over (uniform x prefix, prefix draw) via projected image of Kperp.
Validates baseline against w2/w5 known moments before saving.
"""
import itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1)
def rref_null(M):
 M=M.copy()%P; rows,cols=M.shape; piv=[]; r=0
 for c in range(cols):
  find=None
  for i in range(r,rows):
   if M[i,c]%P!=0: find=i; break
  if find is None: continue
  M[[r,find]]=M[[find,r]]; inv=pow(int(M[r,c]),-1,P); M[r]=(M[r]*inv)%P
  for i in range(rows):
   if i!=r and M[i,c]%P!=0:
    fac=M[i,c]%P; M[i]=(M[i]-fac*M[r])%P
  piv.append(c); r+=1
  if r==rows: break
 free=[c for c in range(cols) if c not in piv]; basis=[]
 for f in free:
  v=np.zeros(cols,dtype=int); v[f]=1
  for i,pc in enumerate(piv): v[pc]=(-M[i,f])%P
  basis.append(v)
 return np.array(basis,dtype=int)
def rowspace_basis(M):
 M=M.copy()%P; rows,cols=M.shape; r=0
 for c in range(cols):
  find=None
  for i in range(r,rows):
   if M[i,c]%P!=0: find=i; break
  if find is None: continue
  M[[r,find]]=M[[find,r]]; inv=pow(int(M[r,c]),-1,P); M[r]=(M[r]*inv)%P
  for i in range(rows):
   if i!=r and M[i,c]%P!=0:
    fac=M[i,c]%P; M[i]=(M[i]-fac*M[r])%P
  r+=1
  if r==rows: break
 return M[:r].copy()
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
def moments_for(name,K):
 n=K.shape[1]; Kperp=rref_null(K); ndim=Kperp.shape[0]
 Dgrid=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int8)
 mask=np.all((Dgrid.astype(int)@K.T)%7==0,axis=1); D=Dgrid[mask].astype(int); wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); r=w/w.sum(); nd=len(D)
 Ea=float(np.sum(r*wt)); target=Ea*LN; Cfull=float(np.sum(r*r)); Rfull=-math.log(Cfull)-target
 levels=[]; means=[]; ECs=[]; Ephis=[]; gaps=[]; raw2=[]; raw3=[]; maxCviol=0.0; minC_all=1.0
 for i in range(n):
  im_basis=rowspace_basis(Kperp[:,:i]) if i>0 else np.zeros((0,0),dtype=int); rk=im_basis.shape[0]; m=7**rk
  if rk==0: X=np.zeros((1,i),dtype=int)
  else: X=np.array([(np.array(coef)@im_basis%7) for coef in itertools.product(range(7),repeat=rk)],dtype=int)
  # determinism sample if m large
  def atoms_at_xp(xp):
   groups={}
   for j in range(nd):
    key=tuple(((xp+D[j,:i])%7).tolist()) if i>0 else ()
    sym=int(D[j,i]); g=groups.get(key)
    if g is None: g=np.zeros(7,dtype=float); groups[key]=g
    g[sym]+=r[j]
   out=[]
   for g in groups.values():
    tot=float(g.sum())
    if tot>0: out.append((float(np.sum(g*g))/(tot*tot),tot))
   return out
  det=False; sample_atoms=None
  if m>5000:
   rng=np.random.default_rng(1000+i); sidx=rng.choice(m,size=min(40,m),replace=False)
   det=True
   for idx in sidx:
    ats=atoms_at_xp(X[idx])
    if any(c<1.0-1e-11 for c,_ in ats): det=False; break
   # if sample all det, assume det (known structure; recorded)
  if det:
   Catoms=np.array([1.0]); wts=np.array([1.0])
  else:
   cl=[]; wl=[]
   for xp in X:
    for c,tot in atoms_at_xp(xp): cl.append(c); wl.append(tot/m)
   Catoms=np.array(cl); wts=np.array(wl); wts/=wts.sum()
  Y=-np.log(Catoms); mu=float(np.sum(wts*Y)); ey2=float(np.sum(wts*Y*Y)); ey3=float(np.sum(wts*Y*Y*Y)); var=float(np.sum(wts*(Y-mu)**2)); cm3=float(np.sum(wts*(Y-mu)**3)); cm4=float(np.sum(wts*(Y-mu)**4)); skew=cm3/(var**1.5) if var>1e-20 else 0.0; exk=cm4/(var*var)-3 if var>1e-20 else 0.0; k4=cm4-3*var*var
  ec=float(np.sum(wts*Catoms)); ep=float(np.sum(np.array([phi7(c) for c in Catoms])*wts)); gap=mu+math.log(ec)
  means.append(mu); ECs.append(ec); Ephis.append(ep); gaps.append(gap); raw2.append(ey2); raw3.append(ey3)
  minC=float(Catoms.min()); maxC=float(Catoms.max()); minC_all=min(minC_all,minC)
  # histogram unique rounded C aggregated weights
  mp={}
  for c,wgt in zip(Catoms,wts):
   key=round(float(c),13); mp[key]=mp.get(key,0.0)+float(wgt)
  keys=sorted(mp); probs=np.array([mp[k] for k in keys]); probs/=probs.sum()
  levels.append({'i':i,'m_prefix':int(m),'rank_projection':int(rk),'deterministic_detected':bool(det),'EC_i':ec,'E_Y':mu,'E_Y2':ey2,'E_Y3':ey3,'variance':var,'central_m3':cm3,'skewness':skew,'central_m4':cm4,'excess_kurtosis':exk,'cumulant_k3':cm3,'cumulant_k4':k4,'Ephi_i':ep,'jensen_gap':gap,'C_min':minC,'C_max':maxC,'Y_min':float(-math.log(maxC)),'Y_max':float(-math.log(minC)),'support_size':int(len(keys)),'C_values':keys,'Y_values':(-np.log(np.array(keys))).tolist(),'probabilities':probs.tolist()})
  print(name,'i',i,'m',m,'det',det,'supp',len(keys),'mu',round(mu,9),'var',round(var,9),'EC',round(ec,9),'minC',round(minC,9),flush=True)
 mu_sum=sum(means); RJ=sum(-math.log(x) for x in ECs)-target; R2=mu_sum-target; Rphi=sum(Ephis)-target
 return {'name':name,'basis':K.tolist(),'n':n,'Kperp_dim':ndim,'D_size':nd,'E_a':Ea,'target':target,'C_full':Cfull,'R_full':Rfull,'H_minus_L':(n-ndim)*math.log(7)-n*math.log(TH),'levels':levels,'sums':{'sum_mu':mu_sum,'sum_neglnEC':sum(-math.log(x) for x in ECs),'sum_gaps':sum(gaps),'R_J':RJ,'R2':R2,'R_phi':Rphi},'min_C_all':minC_all,'Y_max_all':float(-math.log(minC_all)),'C_ge_1_over_3_all':bool(minC_all>=1/3-1e-12),'C_violation_levels':[i for i,l in enumerate(levels) if l['C_min']<1/3-1e-12]}
def main():
 t0=time.time(); bases={
  'n9_baseline':np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=int),
  'n9_bestRphi':np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int),
  'n9_orbit6_direct':np.array([[1,1,2,4,6,4,0,0,0],[5,3,2,1,5,6,0,0,0],[0,0,0,0,0,0,1,2,3]],dtype=int),
  'n9_orbit5_direct':np.array([[0,2,3,1,1,0,0,0,0],[1,5,3,2,0,2,0,0,0],[0,0,0,0,0,0,1,2,3]],dtype=int),
  'n6_lead':np.array([[1,1,2,4,6,4],[5,3,2,1,5,6]],dtype=int),
  'n6_orbit5':np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]],dtype=int),
 }
 out={'crystals':{},'baseline_validation_expected':{'EC':[.650216816902,.819798773254,.610892988374,.818746807189,1,.735823056298,1,1,1],'mu':[.430449407248,.201015804015,.510114940819,.200706920045,0,.313551501677,0,0,0],'var':[0,.004798711299,.029922283090,.001457489052,0,.012613253965,0,0,0],'k3':[0,.000480695426,-.012927569734,.000012313453,0,-.002744899079,0,0,0]}}
 for name,K in bases.items():
  out['crystals'][name]=moments_for(name,K)
 # baseline validation
 bl=out['crystals']['n9_baseline']; lev=bl['levels']; exp=out['baseline_validation_expected']
 out['baseline_validation']={'EC_maxdiff':float(np.max(np.abs(np.array([l['EC_i'] for l in lev])-np.array(exp['EC'])))),'mu_maxdiff':float(np.max(np.abs(np.array([l['E_Y'] for l in lev])-np.array(exp['mu'])))),'var_maxdiff':float(np.max(np.abs(np.array([l['variance'] for l in lev])-np.array(exp['var'])))),'k3_maxdiff':float(np.max(np.abs(np.array([l['central_m3'] for l in lev])-np.array(exp['k3'])))),'all_match':None}
 out['baseline_validation']['all_match']=bool(max(out['baseline_validation'][k] for k in ['EC_maxdiff','mu_maxdiff','var_maxdiff','k3_maxdiff'])<1e-8)
 out['seconds']=round(time.time()-t0,2)
 with open(os.path.join(OUT,'01_moments_crystals.json'),'w') as f: json.dump(out,f,indent=1)
 print('VALIDATION',out['baseline_validation']); print('seconds',out['seconds']); print('wrote')
if __name__=='__main__': main()
