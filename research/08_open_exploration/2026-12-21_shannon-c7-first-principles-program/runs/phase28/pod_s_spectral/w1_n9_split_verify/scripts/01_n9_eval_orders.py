"""01_n9_eval_orders.py -- verify n9 K9=K6(+)K0 crystals and evaluate
R2,R_J,R_phi,R_full at uniform K9^perp for block order and coordinate permutations.
Uses translation invariance of uniform subgroup p: one representative x=0 row.
"""
import itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1)
# K6 bases (v1,v2)
bases={'orbit6':((1,1,2,4,6,4),(5,3,2,1,5,6)),'orbit5':((0,2,3,1,1,0),(1,5,3,2,0,2))}
h3=np.array([1,2,3])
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
D6=list(itertools.product([0,1,6],repeat=6)); D3=list(itertools.product([0,1,6],repeat=3))
def get_L6(v1,v2): return [d for d in D6 if sum(v1[i]*d[i] for i in range(6))%7==0 and sum(v2[i]*d[i] for i in range(6))%7==0]
L3=[d for d in D3 if sum(h3[i]*d[i] for i in range(3))%7==0]
def make_L9(v1,v2):
 L6=get_L6(v1,v2); L9=[]
 for d6 in L6:
  for d3 in L3:
   d=d6+d3; w=U1**(sum(x!=0 for x in d6)+sum(x!=0 for x in d3)); L9.append((np.array(d),w))
 return L6,L9
def stats(L9,order):
 # order: tuple of original coord indices in sequential order
 rw=np.array([w for _,w in L9]); r=rw/rw.sum(); Ea=float(sum(r[j]*sum(L9[j][0]!=0) for j in range(len(L9)))); target=Ea*LN
 # ordered deltas
 od=np.array([L9[j][0][list(order)] for j in range(len(L9))])
 EC=np.zeros(9); EH=np.zeros(9); Eneg=np.zeros(9); Ephi=np.zeros(9)
 for i in range(9):
  groups={}
  for j in range(len(od)):
   pref=tuple(od[j,:i]); sym=int(od[j,i]); groups.setdefault(pref,{}); groups[pref][sym]=groups[pref].get(sym,0.0)+r[j]
  for pref,mp in groups.items():
   probs=np.array(list(mp.values())); tot=float(probs.sum())
   if tot<=0: continue
   dist=probs/tot; C=float(np.sum(dist*dist)); Hq=entropy(dist)
   EC[i]+=tot*C; EH[i]+=tot*Hq; Eneg[i]+=tot*(-math.log(C)); Ephi[i]+=tot*phi7(C)
 Cfull=float(np.sum(r*r)); Rfull=-math.log(Cfull)-target
 RJ=float(-np.sum(np.log(EC))-target); R2=float(np.sum(Eneg)-target); Rphi=float(np.sum(Ephi)-target)
 return {'E_a':Ea,'target':target,'C_full':Cfull,'R_full':Rfull,'R_J':RJ,'R2':R2,'R_phi':Rphi,'EC':EC.tolist(),'EH':EH.tolist(),'Eneg':Eneg.tolist(),'Ephi':Ephi.tolist()}
def main():
 out={'bases':{},'order_search':{}}
 for bname,(v1,v2) in bases.items():
  v1=np.array(v1); v2=np.array(v2); L6,L9=make_L9(v1,v2)
  # verify K9 hitting and intersection
  K9=[]
  w=np.zeros(9,dtype=int); w[6:]=h3
  for a in range(7):
   for b in range(7):
    for c in range(7):
     k=tuple(((a*v1+b*v2)%7).tolist())+tuple(((c*h3)%7).tolist()); K9.append(k)
  K9set=set(K9); bad=[k for k in K9set if any(k) and not any(x in (3,4) for x in k)]; B9=set(itertools.product([0,1,2,5,6],repeat=9));
  # instead K9∩B9 without huge: count coords outside B for each nonzero
  interB=sum(1 for k in K9set if all(x in (0,1,2,5,6) for x in k))
  base=stats(L9,tuple(range(9)))
  print(bname,'L6',len(L6),'L9',len(L9),'K9size',len(K9set),'bad',len(bad),'K9∩B9',interB,'base', {k:base[k] for k in ['R_J','R2','R_phi','R_full']},flush=True)
  # permutation search
  rng=np.random.default_rng(20261228); best={k:(9,None,None) for k in ['R_J','R2','R_phi']}; n_eval=0; t=time.time()
  def ev(order):
   nonlocal n_eval
   st=stats(L9,order); n_eval+=1
   for k in ['R_J','R2','R_phi']:
    if st[k]<best[k][0]: best[k]=(st[k],tuple(order),st)
   return st
  ev(tuple(range(9)))
  # block-preserving orders: all interleavings of [0..5] and [6,7,8] (84), internal order fixed
  for pos3 in itertools.combinations(range(9),3):
   s3=set(pos3); i6=0; i3=0; order=[]
   for pos in range(9):
    if pos in s3: order.append(6+i3); i3+=1
    else: order.append(i6); i6+=1
   ev(tuple(order))
  # random full permutations
  for _ in range(400): ev(tuple(rng.permutation(9).tolist()))
  # hill climb from best observed for each objective using swaps
  for key in ['R_J','R2','R_phi']:
   cur=None; val=9
   # start from best random order
   best_ord=best[key][1]
   # local search: try all swaps repeatedly
   for it in range(30):
    improved=False; order=list(best_ord)
    for i in range(9):
     for j in range(i+1,9):
      o=order.copy(); o[i],o[j]=o[j],o[i]; o=tuple(o); st=stats(L9,o); n_eval+=1
      if st[key]<best[key][0]-1e-13:
       best[key]=(st[key],o,st); improved=True
    if not improved: break
  out['bases'][bname]={'v1':v1.tolist(),'v2':v2.tolist(),'L6_size':len(L6),'L9_size':len(L9),'K9_size':len(K9set),'K9_nonzero':len(K9set)-1,'K9_hitting_bad':len(bad),'K9_intersect_B9':interB,'base_identity':base,'n_perms_evaluated':n_eval,'search_seconds':round(time.time()-t,2),
    'min_orders':{k:{'value':best[k][0],'order':list(best[k][1]),'stats':best[k][2]} for k in best}}
 with open(os.path.join(OUT,'01_n9_eval_orders.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote')
if __name__=='__main__': main()
