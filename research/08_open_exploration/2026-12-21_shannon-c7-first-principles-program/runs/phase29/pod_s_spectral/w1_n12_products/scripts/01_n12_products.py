"""01_n12_products.py -- n=12 4D hitting products/direct sums: verify hitting,
D=Kperp∩{0,±1}^12 size, exact P12, R2/Rphi/RJ/Rfull via translation-invariant
x=0 row and prefix DP; validate base block-order additive values; order scan."""
import itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1)
lead=(np.array([1,1,2,4,6,4]),np.array([5,3,2,1,5,6]))
kstar=(np.array([0,2,3,1,1,0]),np.array([1,5,3,2,0,2]))
L3row=np.array([1,2,3])
n9_r2=[np.array([4,5,0,2,5,1,1,0,0]),np.array([5,3,4,5,5,6,6,1,1]),np.array([0,0,0,0,0,0,1,2,3])]
n9_rphi=[np.array([6,4,4,4,2,1,3,6,0]),np.array([6,6,1,4,2,2,0,3,4]),np.array([0,0,0,0,0,0,1,2,3])]
def blockdiag(blocks):
 rows=[]; off=0
 for B in blocks:
  k,mm=B.shape
  for r in B:
   row=np.zeros(sum(b.shape[1] for b in blocks),dtype=int); row[off:off+mm]=r%7; rows.append(row)
  off+=mm
 return np.array(rows,dtype=int)
def build_bases():
 bases={}
 bases['lead_plus_lead']=blockdiag([np.vstack(lead),np.vstack(lead)])
 bases['kstar_plus_kstar']=blockdiag([np.vstack(kstar),np.vstack(kstar)])
 bases['kstar_plus_lead']=blockdiag([np.vstack(kstar),np.vstack(lead)])
 bases['lead_plus_kstar']=blockdiag([np.vstack(lead),np.vstack(kstar)])
 bases['n9r2best_plus_L3']=np.vstack([np.hstack([r,np.zeros(3,dtype=int)]) for r in n9_r2]+[np.hstack([np.zeros(9,dtype=int),L3row])])
 bases['n9rphibest_plus_L3']=np.vstack([np.hstack([r,np.zeros(3,dtype=int)]) for r in n9_rphi]+[np.hstack([np.zeros(9,dtype=int),L3row])])
 bases['four_lines']=blockdiag([np.vstack([L3row])]*4)
 return bases
# precompute all D12 vectors shape (3^12,12) digits 0,1,6 once
def make_D12():
 idx=np.indices((3,)*12).reshape(12,-1).T.astype(np.int8) # values0,1,2
 D=np.where(idx==0,0,np.where(idx==1,1,6)).astype(np.int8)
 return D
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
def entropy(d):
 d=np.asarray(d); d=d[d>1e-300]; return float(-np.sum(d*np.log(d)))
def stats(D,weights,order):
 D=np.asarray(D); o=np.array(order); od=D[:,o]; wt=np.asarray(weights); r=wt/wt.sum(); Ea=float(np.sum(r*np.sum(od!=0,axis=1))); target=Ea*LN
 n=12; EC=np.zeros(n); EH=np.zeros(n); Eneg=np.zeros(n); Ephi=np.zeros(n)
 for i in range(n):
  groups={}
  for j in range(len(od)):
   pref=tuple(od[j,:i].tolist()); sym=int(od[j,i]); groups.setdefault(pref,{})
   groups[pref][sym]=groups[pref].get(sym,0.0)+r[j]
  for pref,mp in groups.items():
   probs=np.array(list(mp.values())); tot=float(probs.sum())
   if tot<=0: continue
   dist=probs/tot; C=float(np.sum(dist*dist)); Hq=entropy(dist)
   EC[i]+=tot*C; EH[i]+=tot*Hq; Eneg[i]+=tot*(-math.log(C)); Ephi[i]+=tot*phi7(C)
 Cfull=float(np.sum(r*r)); Rfull=-math.log(Cfull)-target
 RJ=float(-np.sum(np.log(EC))-target); R2=float(np.sum(Eneg)-target); Rphi=float(np.sum(Ephi)-target)
 return {'E_a':Ea,'target':target,'C_full':Cfull,'R_full':Rfull,'R_J':RJ,'R2':R2,'R_phi':Rphi,'EC':EC.tolist(),'EH':EH.tolist(),'Eneg':Eneg.tolist(),'Ephi':Ephi.tolist()}
def main():
 t0=time.time(); D12=make_D12(); print('D12 grid',D12.shape,'time',time.time()-t0,flush=True)
 bases=build_bases(); out={'bases':{},'H_minus_L12':None}
 out['H_minus_L12']=8*math.log(7)-12*math.log(TH); print('H-L12',out['H_minus_L12'],flush=True)
 for name,B in bases.items():
  B=np.array(B,dtype=int); k=len(B); # verify K size/hitting
  Kset=set()
  for coef in itertools.product(range(7),repeat=k):
   v=tuple((np.array(coef)@B%7).tolist()); Kset.add(v)
  non=[v for v in Kset if any(v)]; bad=[v for v in non if not any(x in (3,4) for x in v)]
  interB=sum(1 for v in Kset if all(x in (0,1,2,5,6) for x in v))
  # D=Kperp∩D12
  dots=(D12.astype(np.int16)@B.T)%7; mask=np.all(dots==0,axis=1); D=D12[mask].astype(int); wt=np.array([U1**int(np.sum(d!=0)) for d in D])
  print(name,'|K|',len(Kset),'bad',len(bad),'interB',interB,'|D|',len(D),'time',round(time.time()-t0,2),flush=True)
  base=stats(D,wt,tuple(range(12)))
  # order scan
  rng=np.random.default_rng(20261229); best={key:(99,None,None) for key in ['R_J','R2','R_phi']}; n_eval=0; t=time.time()
  def ev(order):
   nonlocal n_eval
   st=stats(D,wt,order); n_eval+=1
   for key in ['R_J','R2','R_phi']:
    if st[key]<best[key][0]: best[key]=(st[key],tuple(order),st)
   return st
  ev(tuple(range(12)))
  # block-preserving interleavings for two-block bases (6+6 or9+3) if applicable
  if 'plus' in name:
   if name in ('n9r2best_plus_L3','n9rphibest_plus_L3'):
    b1,b2=9,3
    for pos in itertools.combinations(range(12),b2):
     ps=set(pos); i1=0;i2=0; order=[]
     for q in range(12):
      if q in ps: order.append(b1+i2); i2+=1
      else: order.append(i1); i1+=1
     ev(tuple(order))
   else:
    b1,b2=6,6
    for pos in itertools.combinations(range(12),b2):
     ps=set(pos); i1=0;i2=0; order=[]
     for q in range(12):
      if q in ps: order.append(b1+i2); i2+=1
      else: order.append(i1); i1+=1
     ev(tuple(order))
  # random permutations
  for _ in range(200): ev(tuple(rng.permutation(12).tolist()))
  # hillclimb swaps for each objective
  for key in ['R_J','R2','R_phi']:
   for it in range(20):
    improved=False; order=list(best[key][1])
    for i in range(12):
     for j in range(i+1,12):
      o=order.copy(); o[i],o[j]=o[j],o[i]; o=tuple(o); st=stats(D,wt,o); n_eval+=1
      if st[key]<best[key][0]-1e-13:
       best[key]=(st[key],o,st); improved=True
    if not improved: break
  out['bases'][name]={'basis':B.tolist(),'K_size':len(Kset),'K_nonzero':len(Kset)-1,'hitting_bad':len(bad),'K_intersect_B12':interB,'D_size':len(D),'D_weight_sum':float(wt.sum()),'base_identity':base,'n_orders_evaluated':n_eval,'search_seconds':round(time.time()-t,2),'min_orders':{key:{'value':best[key][0],'order':list(best[key][1]),'stats':best[key][2]} for key in best}}
  print(' base',{k:round(base[k],9) for k in ['R_J','R2','R_phi','R_full']},'min',{k:round(best[k][0],9) for k in best},flush=True)
 out['seconds_total']=round(time.time()-t0,2)
 with open(os.path.join(OUT,'01_n12_products.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote',out['seconds_total'])
if __name__=='__main__': main()
