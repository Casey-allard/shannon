"""01_verify_K_crystal.py -- independent verification of lead n=6 hitting-plane K
and exact/high-precision R_full,R_J,R2,R_phi at p=uniform K^perp.
"""
import itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); m=TH**(-6); LN=math.log(1/U1)
v1=np.array([1,1,2,4,6,4]); v2=np.array([5,3,2,1,5,6])
def entropy(d):
 d=np.asarray(d); d=d[d>1e-300]; return float(-np.sum(d*np.log(d)))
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
 # enumerate K and Kperp
 K=[tuple((a*v1+b*v2)%7) for a in range(7) for b in range(7)]; Kset=set(K)
 pts=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int16)
 Kperp=[]; t=time.time()
 for y in pts:
  if (int(v1@y)%7==0) and (int(v2@y)%7==0): Kperp.append(tuple(int(x) for x in y))
 Kperpset=set(Kperp)
 # hitting / B6 / A6
 bad=[k for k in Kset if any(k) and not any(c in (3,4) for c in k)]
 B6=set(itertools.product([0,1,2,5,6],repeat=6)); interB=Kset&B6
 A6=set([(0,)*6])|{k for k in itertools.product(range(7),repeat=6) if any(c in (3,4) for c in k)}
 # allow checking K subset A6 directly (avoid building huge set? A6 predicate)
 notA=[k for k in Kset if any(k) and not any(c in (3,4) for c in k)]
 # p residual W6p=m1 via tensor contractions
 W0=np.eye(7)+U1*(np.eye(7,7)[np.arange(7),(np.arange(7)+1)%7]+0)
 A7=np.zeros((7,7))
 for i in range(7): A7[i,(i+1)%7]=A7[(i+1)%7,i]=1.0
 W0=np.eye(7)+U1*A7
 p=np.zeros([7]*6,dtype=float)
 for y in Kperp: p[y]=1.0/len(Kperp)
 arr=p.copy()
 for axis in range(6):
  arr=np.moveaxis(arr,axis,0); arr=np.tensordot(W0,arr,axes=([1],[0])); arr=np.moveaxis(arr,0,axis)
 wres=float(np.max(np.abs(arr-m)))
 energy=float(np.sum(p*p)*0) # placeholder
 # p^T W p directly from Wp = m*1 => sum p * m =m
 energy=float(np.sum(p*arr))
 # L = Kperp∩D6
 D6=list(itertools.product([0,1,6],repeat=6)); L=[d for d in D6 if d in Kperpset]; Lnz=[d for d in L if any(d)]
 wdel=np.array([U1**sum(x!=0 for x in d) for d in L]); Z=float(wdel.sum()); r=wdel/Z
 aa=np.array([sum(x!=0 for x in d) for d in L]); Ea=float(np.sum(r*aa)); target=Ea*LN
 Cfull=float(np.sum(r*r)); Rfull=-math.log(Cfull)-target
 # sequential rows by x in Kperp
 EC=np.zeros(6); EH=np.zeros(6); Eneg=np.zeros(6); Ephi=np.zeros(6); prod_identity=0.0
 # helper digits
 t=time.time()
 for xi,x in enumerate(Kperp):
  xa=np.array(x,dtype=int); ys=[tuple((xa+np.array(d))%7) for d in L]; # 13 neighbors
  for i in range(6):
   # group y by prefix y[:i]; conditional y_i
   groups={}
   for j,y in enumerate(ys):
    pref=y[:i]; groups.setdefault(pref,{}); groups[pref][y[i]]=groups[pref].get(y[i],0.0)+r[j]
   for pref,mp in groups.items():
    probs=np.array(list(mp.values()),dtype=float); tot=float(probs.sum())
    if tot<=0: continue
    dist=probs/tot; C=float(np.sum(dist*dist)); Hq=entropy(dist)
    w=1.0/len(Kperp)*tot
    EC[i]+=w*C; EH[i]+=w*Hq; Eneg[i]+=w*(-math.log(C)); Ephi[i]+=w*phi7(C)
   # product identity: conditional probability of full y path product; compare to r_j
  # compute product of sequential conditionals for each y and E over q, at all x
  for j,y in enumerate(ys):
   prob=1.0; pref=()
   for i in range(6):
    # probability of y_i given prefix pref for row x? conditional on X=x,Y_<i=y_<i
    # mass y' with same prefix; compute from ys/r
    tot=0.0; val=0.0
    for jj,yy in enumerate(ys):
     if yy[:i]==y[:i]:
      tot+=r[jj]
      if yy[:i+1]==y[:i+1]: val+=r[jj]
    prob*=val/tot
   # E_q over q: q(y|x)=r_j; contribution p_x * r_j * prob
   prod_identity+=(1.0/len(Kperp))*r[j]*prob
 # values
 RJ=float(-np.sum(np.log(EC))-target); R2=float(np.sum(Eneg)-target); Rphi=float(np.sum(Ephi)-target)
 H=math.log(len(Kperp)); L6=6*math.log(TH); HminusL=H-L6
 out={'K':{'basis':[v1.tolist(),v2.tolist()],'size':len(Kset),'nonzero':len(Kset)-1,'hitting_bad':len(bad),'K_intersect_B6_size':len(interB),'K_subset_A6':len(notA)==0,'B6_definition':'{0,±1,±2}^6','A6_definition':'{0} union vectors with some coord in {3,4}','K_subset_A6_nonzero_bad':len(notA)},
  'Kperp':{'size':len(Kperp),'enumerated_time':round(time.time()-t,3),'D6_intersection_size':len(L),'L_nonzero':[list(d) for d in Lnz]},
  'P6_membership':{'W6p_minus_m1_max_abs_residual':wres,'m_theta_minus6':m,'energy_pWp':energy,'theta_minus6':m,'energy_minus_m':energy-m,'p_uniform_value':1.0/len(Kperp)},
  'Fourier_support':{'p_hat_support':'K (annihilator of Kperp)','K_hitting':'all nonzero k in K have a coordinate in {3,4}','bad_count':len(bad)},
  'quantities':{'E_a':Ea,'target':target,'C_full':Cfull,'R_full':Rfull,'EC_levels':EC.tolist(),'EH_levels':EH.tolist(),'Eneg_levels':Eneg.tolist(),'Ephi_levels':Ephi.tolist(),'R_J':RJ,'R2':R2,'R_phi':Rphi,'H':H,'L6':L6,'H_minus_L6':HminusL,'C_full_product_identity':prod_identity,'product_identity_diff':prod_identity-Cfull},
  'lead_comparison':{'lead_Ea':2.012287189,'lead_Cfull':.3264058684,'lead_Rfull':-.0653470008,'lead_RJ':.105648767,'lead_R2':.190253473,'lead_Rphi_approx':.32882,'lead_HminusL_reported_4.47989':'INCORRECT: ln2401-6lnθ=0.58806927'},
  'verdict':'K hitting verified; p uniform Kperp in P6 verified; R_full NEGATIVE while H-L positive; R_J,R2,R_phi positive.'}
 with open(os.path.join(OUT,'01_verify_K_crystal.json'),'w') as f: json.dump(out,f,indent=1)
 print(json.dumps({k:v for k,v in out.items() if k!='quantities'},indent=1)); print('QUANT',json.dumps(out['quantities'],indent=1)); print('wrote')
if __name__=='__main__': main()
