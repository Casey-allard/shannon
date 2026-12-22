#!/usr/bin/env python3
"""Phase98 w3: recurrence-only rate optimization bounds: generalized F2 maps, explicit B searches, iid self-consistent H map."""
import importlib.util,json,math,os,sys,time
from decimal import Decimal,getcontext
import numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
sys.path.insert(0,os.path.join(ROOT,'runs/phase96/pod_e_entropy/members/c7-e-w1/scripts'));import lib96 as L
U=L.U;P=7
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64);pows=np.array([7**i for i in range(7)],dtype=np.int64)
R21=np.load(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work/R21_spec.npy'))
def code(t):return int((np.asarray(t,dtype=np.int64)%7)@pows)
tab21=np.array([R21[code((c*tstar)%7)] for c in range(7)]);R21_0=float(tab21[0]);R21min=float(tab21[1]);delta21=R21_0-R21min
target=.04507545880914533;ctarget=target*21;preq=(R21_0-ctarget)/delta21
print('tab21',tab21.tolist(),'preq',preq,'pstar',.5260475418008436,flush=True)
# alternative A ideal bounds from phase95 spectra if present
ideal={}
for n in [3,6,9,12,15,18,21]:
 pth=os.path.join(ROOT,'runs/phase95/pod_e_entropy/members/c7-e-w1/outputs',f'spectrum_n{n}_Rphi.npy')
 if os.path.exists(pth):
  R=np.load(pth);rm=float(R.min());R0=float(R[0]);ideal[str(n)]={'min_coset_R':rm,'R0':R0,'ideal_rate':rm/n,'current_single_col_rate':None}
 else:
  # fallback known baselines from lib96 atoms
  B=L.build_B('n%d'%n);ideal[str(n)]={'min_coset_R_unknown_use_R0':float(B['R_phi']),'ideal_single_coset_lower_bound':float(B['R_phi'])/n}
print('ideal',ideal,flush=True)
# explicit B searches
B21=L.build_B('n21');D21=B21['D'];wt21=B21['wt']
W=os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work');D30=np.load(os.path.join(W,'Dnew.npy'));wt30=np.load(os.path.join(W,'Dnew_wt.npy'))
def search(name,D,wt,ntry,seed):
 w=U**wt.astype(float);w/=w.sum();pnz=np.array([w[D[:,j]!=0].sum() for j in range(D.shape[1])]);bestj=int(np.argmax(pnz));single=R21_0-delta21*float(pnz[bestj]);Dint=D.astype(np.int16)
 def ev(v):return float(w@tab21[(Dint@(v.astype(np.int16)%7))%7])
 best=np.zeros(D.shape[1],dtype=np.int64);best[bestj]=1;bs=single;rng=np.random.default_rng(seed)
 for it in range(ntry):
  v=rng.integers(0,7,size=D.shape[1])
  if not v.any():continue
  s=ev(v)
  if s<bs-1e-15:bs=float(s);best=v.copy()
 # coordinate descent
 for _ in range(3):
  imp=False
  for j in range(D.shape[1]):
   old=int(best[j])
   for c in range(7):
    if c==old:continue
    v=best.copy();v[j]=c;s=ev(v)
    if s<bs-1e-15:bs=float(s);best=v.copy();imp=True
  if not imp:break
 return {'B':name,'D':int(len(D)),'pmax':float(pnz.max()),'best_single_coord':bestj,'single_rate':single/21,'single_c':single,'random_plus_descent_best_c':bs,'random_plus_descent_rate':bs/21,'best_w':best.tolist(),'below_target':bool(bs/21<target-1e-18),'target_rate':target}
res21=search('n21',D21,wt21,300,980);res30=search('n30new',D30,wt30,100,981);print('explicit',res21,res30,flush=True)
# exact q vectors for all n21 cosets c*t* and generalized H map analysis (iid synthetic B)
# Build n21 coset rows via Phase96 lib96 coset engine
E=L.L.N21CosetEngine();qall=[];tabsz=[]
for c in range(7):
 rows,wtr=E.coset(int(code((c*tstar)%7)));ww=U**wtr.astype(float);Z=float(ww.sum());qall.append(np.array([float(ww[rows[:,k]!=0].sum()/Z) for k in range(21)]))
qall=np.array(qall);print('qall shape',qall.shape,'max',qall.max(),flush=True)
# synthetic iid ternary B with coordinate nonzero prob p (symmetric +-): distribution of w.y for any w mod7
def dist_iid(w,p):
 # convolution of per-coordinate digit distribution for coefficient wj; digits 0,1,6 with prob 1-p,p/2,p/2
 d=np.array([1-p,0,0,0,0,0,0],dtype=float);d[0]=1-p;d[1]=p/2;d[6]=p/2
 out=np.zeros(7);out[0]=1.0
 for c in w:
  c=int(c)%7
  if c==0:continue
  nd=np.zeros(7)
  for v,pv in enumerate(d):
   if pv:nd[(c*v)%7]+=pv
  # convolve out with nd
  no=np.zeros(7)
  for a in range(7):
   for b in range(7):no[(a+b)%7]+=out[a]*nd[b]
  out=no
 return out
def H_iid(w,Aq,p):
 pr=dist_iid(w,p);qnew=pr@Aq # shape21
 return max(p,float(qnew.max())),float(pr@tab21),pr
# search candidate w patterns on iid model: single coordinates and pairs coefficients; fixed point iterate p->H_iid(w,p,qall)
def fixed_rate(w):
 p=0.0
 for _ in range(10000):
  pn,c,pr=H_iid(w,qall,p)
  if pn<=p+1e-16:break
  p=pn
 c=float(pr@tab21);return p,c,c/21,c
cands=[]
for k in range(1,4):
 for w in ([1]+[0]*(k-1),) if k==1 else []:pass
# support1
cands.append(('e0',[1]));cands.append(('e0+2e1',[1,2]));cands.append(('e0+e1',[1,1]));cands.append(('e0+e1+e2',[1,1,1]));cands.append(('e0+2e1+3e2',[1,2,3]));cands.append(('e0+2e1+e2',[1,2,1]));cands.append(('e0+e1+2e2',[1,1,2]));cands.append(('e0+2e1+4e2',[1,2,4]))
iidres=[]
for name,w in cands:
 p,c,r,pr=fixed_rate(w);iidres.append({'pattern':name,'w':w,'p_fixed':p,'c':c,'rate':r,'target':target,'below_target':bool(r<target)});print('iid',name,p,r,flush=True)
# also random pair/triple search fixed rate (fast)
rng=np.random.default_rng(982)
for it in range(100):
 k=int(rng.integers(2,5));w=rng.integers(1,7,size=k).tolist();p,c,r,pr=fixed_rate(w);iidres.append({'pattern':'rand','w':w,'p_fixed':p,'c':c,'rate':r,'below_target':bool(r<target)})
best_iid=min(iidres,key=lambda x:x['rate']);print('best iid',best_iid,flush=True)
# exact Decimal q for n21 coord13 coset0,t* via E.coset and decimal weights
getcontext().prec=200;u1,ln1u,pi=L.L.dec_consts(190)
def qexact(codeval,k):
 rows,wtr=E.coset(int(codeval));wtn=wtr.astype(int);maxw=int(wtn.max());uw=[u1**w for w in range(maxw+1)];Z=sum((Decimal(int(c))*uw[w] for w,c in enumerate(np.bincount(wtn,minlength=maxw+1)) if c),Decimal(0));hist=np.bincount(wtn[rows[:,k]!=0],minlength=maxw+1);num=sum((Decimal(int(c))*uw[w] for w,c in enumerate(hist) if c),Decimal(0));return num/Z
q0_ex=qexact(code(tstar*0),13);qt_ex=qexact(code(tstar),13);pstar_ex=q0_ex/(Decimal(1)-(qt_ex-q0_ex));R0str=json.load(open(os.path.join(ROOT,'runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/06_decimal_candidates.json')))['coset_tokens']['n21_0']['R_phi'];Rtstr=json.load(open(os.path.join(ROOT,'runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/06_decimal_candidates.json')))['coset_tokens']['n21_t']['R_phi'];R0ex=Decimal(R0str);Rtex=Decimal(Rtstr);rate_ex=(R0ex-(R0ex-Rtex)*pstar_ex)/Decimal(21);print('exact pstar',str(pstar_ex)[:80],'rate',str(rate_ex)[:80],flush=True)
out={'target':target,'ctarget':ctarget,'tab21':tab21.tolist(),'R21_0':R21_0,'R21_min':R21min,'delta21':delta21,'p_required_to_beat_target':preq,'pstar_single':0.5260475418008436,'ideal':ideal,'explicit_B':[res21,res30],'iid_generalized_H':iidres,'best_iid':best_iid,'exact':{'q0_coord13':str(q0_ex),'qt_coord13':str(qt_ex),'pstar_exact':str(pstar_ex),'R21_0_exact':R0str,'R21_t_exact':Rtstr,'single_rate_exact':str(rate_ex),'rate_minus_target_float':float(rate_ex)-target},'penalty_bound':{'Rtab':tab21.tolist(),'need':'p1 - ((tab2-R0)/delta)p2 - ((tab3-R0)/delta)p3 > preq','coef2':float((float(tab21[2])-R21_0)/delta21),'coef3':float((float(tab21[3])-R21_0)/delta21)}}
json.dump(out,open(os.path.join(OUT,'01_rate_bounds.json'),'w'),indent=1);print('saved',flush=True)
