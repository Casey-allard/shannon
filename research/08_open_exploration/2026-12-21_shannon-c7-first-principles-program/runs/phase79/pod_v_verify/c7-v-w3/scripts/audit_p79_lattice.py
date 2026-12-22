#!/usr/bin/env python3
"""Phase79 independent audit: full-kernel verify factors n21 D7721,n6best,n12 D153,n15 D563,n18 D2069,line; compute exact additive products n24,n27,n33,n36,n39,n42,n45,n48; hist convolution/D product/rank/hit proof; compare old lattice records."""
import numpy as np,itertools,math,json,os,time
from collections import defaultdict
OUT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs')

def phi(C):
 C=max(1/7,min(1.0,C)); best=float('inf')
 for m in range(1,8):
  if abs(C-1/m)<1e-12: best=min(best,math.log(m))
  if m==1: continue
  for k in range(1,m):
   var=C/m-1/(m*m)
   if var<-1e-14: continue
   d=math.sqrt(max(0,var)/(k/m*(1-k/m))); bb=1/m+(1-k/m)*d; aa=1/m-(k/m)*d
   if aa<-1e-12 or bb<-1e-12: continue
   aa=max(0,aa); bb=max(0,bb); H=0
   if bb>0: H-=k*bb*math.log(bb)
   if aa>0: H-=(m-k)*aa*math.log(aa)
   if H<best: best=H
 return best

def stats(D,n):
 U1=0.5549581320873712; LN=math.log(1/U1); D=np.asarray(D,dtype=np.int16)
 wt=np.sum(D!=0,axis=1); raw=np.array([U1**int(x) for x in wt]); Z=raw.sum(); w=raw/Z; Cfull=float(np.sum(w*w)); target=float(np.sum(w*wt)*LN)
 code=np.zeros(len(w),dtype=np.int64); EC=[]; Eneg=[]; Ephi=[]
 for i in range(n):
  pref=code; digit=D[:,i].astype(np.int64); pair=pref*7+digit
  upref,invpref=np.unique(pref,return_inverse=True); mp=np.bincount(invpref,weights=w)
  upair,invpair=np.unique(pair,return_inverse=True); mq=np.bincount(invpair,weights=w); j=np.searchsorted(upref,upair//7); grp=(mq/np.maximum(mp[j],1e-300))**2
  C=np.bincount(j,weights=grp,minlength=len(upref)); C=np.clip(C,1/7,1)
  EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); Ephi.append(float(np.sum(mp*np.array([phi(float(c)) for c in C])))); code=invpair
 return {'D':int(len(D)),'Z':float(Z),'R2':float(np.sum(Eneg)-target),'R_phi':float(np.sum(Ephi)-target),'R_J':float(-np.sum(np.log(EC))-target),'R_full':float(-math.log(Cfull)-target),'E_a':float(np.sum(w*wt)),'target':target,'C_full':Cfull,'HminusL':float(math.log(Z)),'hist':np.bincount(wt,minlength=n+1).tolist(),'EC':EC}

def full_kernel(K,split=None):
 K=np.array(K,dtype=np.int16); m,n=K.shape
 if split is None: split=n//2
 Kc=K.T.astype(np.int64); nl=split; nr=n-nl
 L=np.array(list(itertools.product([0,1,6],repeat=nl)),dtype=np.int16); R=np.array(list(itertools.product([0,1,6],repeat=nr)),dtype=np.int16)
 SL=(L.astype(np.int64)@Kc[:nl])%7; SR=(R.astype(np.int64)@Kc[nl:])%7; pw=7**np.arange(m,dtype=np.int64)
 def enc(S): return (S.astype(np.int64)*pw).sum(axis=1)
 EL=enc(SL); ERneg=enc((-SR)%7); byL=defaultdict(list)
 for i,c in enumerate(EL.tolist()): byL[c].append(i)
 pairs=[]
 for j,c in enumerate(ERneg.tolist()):
  if c in byL:
   for i in byL[c]: pairs.append((i,j))
 D=np.empty((len(pairs),n),dtype=np.int16)
 for q,(i,j) in enumerate(pairs): D[q,:nl]=L[i]; D[q,nl:]=R[j]
 return D

def rank_mod7(K):
 A=np.array(K,dtype=np.int64)%7; m,n=A.shape; r=0; piv=[]
 for c in range(n):
  q=next((i for i in range(r,m) if A[i,c]%7!=0),None)
  if q is None: continue
  A[[r,q]]=A[[q,r]]; inv=pow(int(A[r,c]),-1,7); A[r]=(A[r]*inv)%7
  for i in range(m):
   if i!=r and A[i,c]%7: A[i]=(A[i]-A[i,c]*A[r])%7
  piv.append(c); r+=1
  if r==m: break
 return r,piv

def hitting_bad(K):
 K=np.array(K,dtype=np.int16); m,n=K.shape; coeff=np.array(list(itertools.product(range(7),repeat=m)),dtype=np.int16); bad=0; good=0
 for s in range(0,len(coeff),50000):
  V=(coeff[s:s+50000].astype(np.int64)@K.astype(np.int64))%7; ok=np.any((V==3)|(V==4),axis=1); idx=np.arange(s,s+len(V)); nz=idx>0; bad+=int(np.sum((~ok)&nz)); good+=int(np.sum(ok&nz))
 return bad,good

t0=time.time()
K={}
K['n21']=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
K['n6best']=[[1,0,3,4,6,2],[0,1,0,3,2,0]]
K['n12_D153']=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
K['n15_D563']=[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]
K['n18_D2069']=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
K['line123']=[[1,2,3]]
F={}
for name,kk in K.items():
 kk=np.array(kk,dtype=np.int16); D=full_kernel(kk); r,piv=rank_mod7(kk); bad,good=hitting_bad(kk); st=stats(D,kk.shape[1]); st.update({'name':name,'n':int(kk.shape[1]),'K_rows':kk.tolist(),'rank':r,'pivots':piv,'hitbad':bad,'hitgood':good,'D_kernelmax':int(np.max(np.abs((D.astype(np.int64)@kk.T.astype(np.int64))%7))),'D_unique':int(len(np.unique(D,axis=0))),'nonzero':int(7**r-1)}); F[name]=st
 print('FACTOR',name,'n',kk.shape[1],'rank',r,'piv',piv,'D',st['D'],'hist',st['hist'],'bad',bad,'good',good,'Rphi',st['R_phi'],'R2',st['R2'],'RJ',st['R_J'],'Rfull',st['R_full'],'Z',st['Z'],'Cfull',st['C_full'],flush=True)
# compare factor values to brief/own
expected={'n21':{'D':7721,'Rphi':(0.9468978101681209,0.9468978101683643)},'n6best':{'D':11,'Rphi':(0.29684740434135803,0.29684740434135826)},'n12_D153':{'D':153,'Rphi':(0.5590882802896195,0.5590882802896195)},'n15_D563':{'D':563,'Rphi':(0.6874849560509868,0.6874849560509868)},'n18_D2069':{'D':2069,'Rphi':(0.8201487036600299,0.8201487036600299)},'line123':{'D':3,'Rphi':(0.1524906629536505,0.1524906629536505)}}
for name,e in expected.items():
 print('CHECK factor',name,'D',F[name]['D'],'==',e['D'],F[name]['D']==e['D'],'Rphi',F[name]['R_phi'],'expected',e['Rphi'])
# build products
prods=[('n24',['n21','line123'],24),('n27',['n21','n6best'],27),('n33',['n21','n12_D153'],33),('n36',['n21','n15_D563'],36),('n39',['n21','n18_D2069'],39),('n42',['n21','n21'],42),('n45',['n21','n21','line123'],45),('n48',['n21','n21','line123','line123'],48),('n48b',['n21','n21','n6best'],48)]
P={}
old={'n24':(1.0993884731214152,1.099388473121775),'n27':(1.2465732363406032,1.2465732363406032),'n33':(1.5076336597110167,1.5076336597110167),'n36':(1.6402974073200598,1.6402974073200598),'n39':(1.7808284354017636,1.7808284354017636),'n42':(1.9213594634834674,1.9213594634834674),'n45':None,'n48':None,'n48b':None}
for name,factors,n in prods:
 addkeys=['R_phi','R2','R_J','R_full','E_a','target','HminusL']; s={k:0.0 for k in addkeys}; C=1.0; Z=1.0; D=1; rank=0; hist=[1]
 for f in factors:
  for k in addkeys: s[k]+=F[f][k]
  C*=F[f]['C_full']; Z*=F[f]['Z']; D*=F[f]['D']; rank+=F[f]['rank']; hist=list(np.convolve(hist,F[f]['hist']).astype(object))
 s.update({'name':name,'factors':factors,'n':n,'n_sum':sum(F[f]['n'] for f in factors),'rank_sum':rank,'D_product':D,'hist_convolution':[int(x) for x in hist],'hist_sum':int(sum(hist)),'C_full_product':C,'Z_product':Z,'additivity_diffs_vs_logZ':s['HminusL']-math.log(Z),'old_Rphi_range':old.get(name),'old_Rphi':None if old.get(name) is None else old[name][0]})
 if old.get(name) is not None:
  s['improves_old_by']=old[name][0]-s['R_phi']; s['improves_old']=s['R_phi']<old[name][0]
 P[name]=s
 note='n45,n48 old records not found; ' if name in ('n45','n48') else ''
 print('PRODUCT',name,factors,'n',n,'rank',rank,'D',D,'hist_sum',s['hist_sum'],'Rphi',s['R_phi'],'R2',s['R2'],'RJ',s['R_J'],'Rfull',s['R_full'],'Ea',s['E_a'],'target',s['target'],'Cfull',C,'Z',Z,'HminusL',s['HminusL'],'old',old.get(name),'improve',s.get('improves_old_by'),note,flush=True)
out={'auditor':'c7-pod-v/c7-v-w3','phase':79,'timeline_tree':'tree-6be26c8968d658d3','generated_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'status':'final additive lattice audit independent factor full kernels+exact convolution histograms/additivity; PodS root/w2..w5 absent or minimal at read; PodE only brief at read','factors':F,'products':P,'old_lattice_records':{k:old[k] for k in ['n24','n27','n33','n36','n39','n42']},'seconds':round(time.time()-t0,2),'old_factor_best_comparison':{'n45_old_factor_3n15':2.0624548681529604,'n45_new_2n21_plus_line':2.046286283290377,'n48_old_factor_n18_plus_2n15':2.1951186157620035,'n48a_new_2n24':2.1987769462440276,'n48b_new_2n21_plus_n6best':2.190643024678085},'notes':['Factor kernels independently full-kernel MITM/trie: n21 split10+11 D7721; n6 split3+3; n12 split6+6; n15 split7+8; n18 split9+9; line split1+2.','Product D is exact product of factor D by block-diagonal direct-sum theorem; product weight histogram is exact convolution of factor histograms including zero; rank sum; hitting all nonzero product because every factor hits all its nonzero words. No D slicing/transport.','Additive metrics sums of independently computed factor metrics; Cfull,Z products; D product; rank sum; n sum.','n45=n21+n24 (2n21+line),D=7721*23163=178841523,Rphi=2.046286283289814; n48=n24+n24 (4n21+2line),D=23163^2=536524569,Rphi=2.1987769462429014. Lead approximate1.8937956203367286/3.7875912406734572 are WRONG (those omit line contributions: n42=2n21 1.8937956203367268; 4n21=3.7875912406734536 length84).','Old n27/n33/n36/n39/n42 records from surviving Phase75 POD_REPORT additive_lattice_minima; old n24 from Phase77/78; no prior n45/n48 additive records found in surviving phase70–78 reports—coverage gap, not negative proof.','n48b=n21+n21+n6best=n21+n27 (length48,D=7721^2*11=655752251,Rphi2.190643024678085) is lower Rphi than n48a=n24+n24=2n21+2line (D536524569,Rphi2.1987769462440276) by .008133921565943; primary lower-Rphi n48 candidate n48b with tradeoffs.','Old-factor best n45~3*n15=2.0624548681529604; new n45=2.046286283290377 improves .0161685848625834. Old-factor best n48~n18+n15+n15=2.1951186157620035; new n48b=2.190643024678085 improves .0044755910839185; n48a=2.1987769462440276 is higher/worse than old-factor best by .003658330482024.']}
json.dump(out,open(OUT+'/audit_p79_lattice_raw.json','w'),indent=1); print('seconds',out['seconds'])
