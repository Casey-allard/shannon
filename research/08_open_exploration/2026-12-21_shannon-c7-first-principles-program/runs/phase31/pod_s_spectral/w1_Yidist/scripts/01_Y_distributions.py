"""01_Y_distributions.py -- exact empirical distributions of Y_i=-ln C_i(x)
for uniform x in K^perp of baseline n9 R2-min shear K. Enumerates projected
x-prefix images (uniform over image), computes row conditional collisions from
D=K^perp∩{0,±1}^9 weights W_d=u1^wt, moments/cumulants/Jensen gaps/histograms.
"""
import itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1)
K=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=int)
def rref_mod(M):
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
 return np.array(basis,dtype=int),piv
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
def main():
 t0=time.time(); Kperp_basis,piv=rref_mod(K); print('Kperp basis',Kperp_basis.shape,flush=True)
 # D and weights
 grid=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); mask=np.all((grid.astype(int)@K.T)%7==0,axis=1); D=grid[mask].astype(int); wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); Z=w.sum(); r=w/Z; nd=len(D)
 Ea=float(np.sum(r*wt)); target=Ea*LN; Cfull=float(np.sum(r*r)); Rfull=-math.log(Cfull)-target
 print('D',nd,'Ea',Ea,'target',target,'Cfull',Cfull,'Rfull',Rfull,flush=True)
 # enumerate Kperp and verify size
 Kperpset=set()
 for coef in itertools.product(range(7),repeat=6):
  Kperpset.add(tuple((np.array(coef)@Kperp_basis%7).tolist()))
 print('Kperp size',len(Kperpset),'time',time.time()-t0,flush=True)
 moments=[]; hists={}; EC=[]; Ephi=[]; Mus=[]; means=[]; vars_=[]; k3s=[]; k4s=[]
 for i in range(9):
  # projected image of Kperp onto first i coords
  im_basis=rowspace_basis(Kperp_basis[:,:i]) if i>0 else np.zeros((0,0),dtype=int)
  rk=im_basis.shape[0]; m=7**rk
  # enumerates uniform xp values
  if rk==0: X=np.zeros((1,i),dtype=int)
  else:
   X=np.array([(np.array(coef)@im_basis%7) for coef in itertools.product(range(7),repeat=rk)],dtype=int)
  # exact atoms C_i over (x, prefix) with weight (1/m)*prefix_probability
  if i>=6:
   C=np.array([1.0]); weights=np.array([1.0])
  else:
   cl=[]; wl=[]
   for idx,xp in enumerate(X):
    groups={}
    for j in range(nd):
     key=tuple(((xp+D[j,:i])%7).tolist()) if i>0 else ()
     sym=int(D[j,i]); g=groups.get(key)
     if g is None: g=np.zeros(7,dtype=float); groups[key]=g
     g[sym]+=r[j]
    for g in groups.values():
     tot=float(g.sum())
     if tot>0:
      cl.append(float(np.sum(g*g))/(tot*tot)); wl.append(tot/m)
   C=np.array(cl); weights=np.array(wl); weights/=weights.sum()
  Y=-np.log(C); mu=float(np.sum(weights*Y)); var=float(np.sum(weights*(Y-mu)**2)); mu3=float(np.sum(weights*(Y-mu)**3)); mu4=float(np.sum(weights*(Y-mu)**4)); k3=mu3; k4=mu4-3*var*var
  ec=float(np.sum(weights*C)); ep=float(np.sum(np.array([phi7(c) for c in C])*weights)); gap=mu+math.log(ec)
  means.append(mu); vars_.append(var); k3s.append(k3); k4s.append(k4); EC.append(ec); Ephi.append(ep)
  mp={}
  for c,wgt in zip(C,weights):
   key=round(float(c),13); mp[key]=mp.get(key,0.0)+float(wgt)
  keys=sorted(mp); ur=np.array(keys); probs=np.array([mp[k] for k in keys]); probs/=probs.sum()
  hists[str(i)]={'m_prefix':int(m),'rank_projection':int(rk),'n_unique_C':int(len(keys)),'unique_C':ur.tolist(),'Y_values':(-np.log(ur)).tolist(),'probabilities':probs.tolist(),'mean_Y':mu,'var_Y':var,'central_mu3':mu3,'central_mu4':mu4,'cumulant_k3':k3,'cumulant_k4':k4,'EC_i':ec,'Ephi_i':ep,'jensen_gap':gap,'Y_min':float(Y.min()),'Y_max':float(Y.max()),'C_min':float(C.min()),'C_max':float(C.max()),'n_atom_samples':int(len(C))}
  print('i',i,'m',m,'unique',len(keys),'mu',mu,'var',var,'k3',k3,'k4',k4,'EC',ec,'gap',gap,flush=True)
 Musum=sum(means); ECprodneg=float(sum(-math.log(x) for x in EC)); gapsum=float(sum(m+math.log(e) for m,e in zip(means,EC)))
 R2=Musum-target; RJ=ECprodneg-target; Rphi=sum(Ephi)-target
 out={'K':K.tolist(),'Kperp_basis':Kperp_basis.tolist(),'D_size':nd,'D_weights_hist':{str(k):int(v) for k,v in zip(*np.unique(wt,return_counts=True))},'E_a':Ea,'target':target,'C_full':Cfull,'R_full':Rfull,'H_minus_L9':6*math.log(7)-9*math.log(TH),
  'levels':{str(i):{'mean_mu':means[i],'variance':vars_[i],'central_mu3':hists[str(i)]['central_mu3'],'central_mu4':hists[str(i)]['central_mu4'],'cumulant_k3':k3s[i],'cumulant_k4':k4s[i],'EC_i':EC[i],'Ephi_i':Ephi[i],'jensen_gap':hists[str(i)]['jensen_gap']} for i in range(9)},
  'histograms':hists,'sums':{'sum_mu':Musum,'sum_neglnEC':ECprodneg,'sum_gaps':gapsum,'R_J':RJ,'R2':R2,'R_phi':Rphi,'expected_sum_mu_1.655838574':'verify','expected_gap_sum_.0271133289':'verify'},
  'verification':{'expected_EC':[.6502168169,.8197987733,.6108929883,.8187468072,1,.7358230563,1,1,1],'EC_max_abs_diff_to_expected':None,'expected_RJ':-.020822570100,'expected_R2':.006290758767,'expected_Rphi':.516431574789}}
 exp=np.array([.6502168169,.8197987733,.6108929883,.8187468072,1,.7358230563,1,1,1]); out['verification']['EC_max_abs_diff_to_expected']=float(np.max(np.abs(np.array(EC)-exp)))
 out['seconds']=round(time.time()-t0,2)
 with open(os.path.join(OUT,'01_Y_distributions.json'),'w') as f: json.dump(out,f,indent=1)
 print('SUMS',out['sums']); print('seconds',out['seconds']); print('wrote')
if __name__=='__main__': main()
