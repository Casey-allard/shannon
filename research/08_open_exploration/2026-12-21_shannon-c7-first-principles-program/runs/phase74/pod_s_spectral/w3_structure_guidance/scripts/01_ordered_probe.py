#!/usr/bin/env python3
"""Phase 74: ordered n21 D7317 record .967705; EC/Elog/Ephi/h, sign, local probe, all210 swaps from ordered."""
import importlib.util,itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
path=os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py');spec=importlib.util.spec_from_file_location('n21lib',path);lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
P=7;U=lib.U1;LN=lib.LN1U;ln7=math.log(7)
K=np.array([[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],[0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],[0,1,0,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],[0,0,1,0,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],[0,0,0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]],dtype=np.int64)
R0,piv0=lib.rref_mod7(K);K=np.array(R0,dtype=np.int64);print('RREF pivots',list(piv0),flush=True)
piv=list(piv0);free=[c for c in range(21) if c not in piv];print('piv',piv,'free',free)
rec=lib.evaluate(K,use_cache=False);print('base',{k:rec[k] for k in ['D','Z','E_a','target','C_full','R_phi','R2','R_J','R_full','hit_bad','pivots']},flush=True)
D,wt=lib.buildD(rec['K']);n=21;w=lib.U_POW[wt.astype(np.int64)];Z=float(w.sum());r=w/Z
# fast lexsort stats extra EC2, Epnz, h, gap
def extra_stats(D,wt,n):
 w=lib.U_POW[wt.astype(np.int64)] if n==21 else U**wt.astype(float);Z=float(w.sum());r=w/Z
 idx=np.lexsort(D.T[::-1]);Ds=D[idx];wk=r[idx];EC2=np.zeros(n);Epnz=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);EC=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC2[i]=float(np.sum(gm*C*C));EC[i]=float(np.sum(gm*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*lib.phi_fast(C)))
  cwnz=np.add.reduceat(wk*(Ds[:,i]!=0),ch);Epnz[i]=float(np.sum(np.bincount(pi,weights=cwnz,minlength=len(gm))))
  prev=ch
 return {'EC':EC,'EC2':EC2,'Elog':Eneg,'Ephi':Ephi,'Epnz':Epnz,'h':Ephi-Epnz*LN,'gap':Ephi-Eneg}
ex=extra_stats(D,wt,21);print('EC',ex['EC']);print('Elog',ex['Elog']);print('Ephi',ex['Ephi']);print('gap',ex['gap'],'sum',ex['gap'].sum());print('h',ex['h'],'sum',ex['h'].sum());print('Epnz',ex['Epnz']);print('sumEC',ex['EC'].sum(),'sumEC2',ex['EC2'].sum(),'sumElog',ex['Elog'].sum(),'sumEphi',ex['Ephi'].sum())
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515]
sumln=-float(ex['Elog'].sum());margin=float(beta[0]*21+beta[1]*sumln+beta[2]*float(ex['EC'].sum())+beta[3]*float(ex['EC2'].sum())-rec['target']);print('sumln',sumln,'b* margin',margin)
Iq=(21-7)*ln7-math.log(Z)-rec['target'];print('Iq',Iq,'ratio',Iq/rec['R_phi'])
# ranks partition
def rank7(M):
 M=np.array(M,dtype=int)%7;r=0
 for c in range(M.shape[1]):
  p=next((i for i in range(r,M.shape[0]) if M[i,c]%7),None)
  if p is None:continue
  M[[r,p]]=M[[p,r]];inv=pow(int(M[r,c]),-1,7);M[r]=M[r]*inv%7
  for i in range(M.shape[0]):
   if i!=r and M[i,c]%7:M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
 return r
print('ranks A9',rank7(K[:,:9]),'B12',rank7(K[:,9:]),'A10',rank7(K[:,:10]),'B11',rank7(K[:,10:]))
# sign stabilizer via pivot logic 2^7
stab=0;stabs=[]
for mask in range(1<<7):
 ep=[-1 if (mask>>i)&1 else 1 for i in range(7)];eps=[None]*21
 for i,c in enumerate(piv):eps[c]=ep[i]
 ok=True
 for j in free:
  vals=[]
  for rr in range(7):
   if K[rr,j]%7:vals.append(ep[rr])
  if not vals:continue
  if len(set(vals))>1:ok=False;break
  eps[j]=vals[0]
 if not ok:continue
 A=np.diag(ep)%7
 if np.array_equal((A@K)%7,(K*np.array(eps))%7):stab+=1;stabs.append(tuple(eps))
print('sign stab',stab,'orbit',(1<<21)//stab,'examples',stabs[:2])
# local single-entry probe 60 free entries
rng=np.random.default_rng(73);valid=[];t0=time.time()
for it in range(60):
 KK=K.copy();j=int(rng.choice(free));i=int(rng.integers(0,7));old=int(KK[i,j]);new=int(rng.choice([x for x in range(7) if x!=old]));KK[i,j]=new
 rr=lib.rref_mod7(KK)
 if rr is None:bad=-1
 else:bad=lib.hitting_bad(rr[0])
 ent={'trial':it,'entry':[i,j],'old':old,'new':new,'hitting_bad':bad}
 if rr is not None and bad==0:
  try:
   DD,WW=lib.buildD(rr[0]);st=lib.stats_from_D(DD,WW);ent.update({'D':st['D'],'Rphi':st['R_phi'],'R2':st['R2'],'Rfull':st['R_full']});valid.append(ent);print('VALID',it,i,j,old,'->',new,'D',st['D'],'Rphi',st['R_phi'],'R2',st['R2'],flush=True)
  except Exception as e:print('err',e)
 else:print('invalid',it,'bad',bad,flush=True)
 if time.time()-t0>80:break
# all210 swaps
t1=time.time();swaps=[]
for a in range(21):
 for b in range(a+1,21):
  perm=list(range(21));perm[a],perm[b]=perm[b],perm[a];st=lib.order_stats(D,wt,perm);swaps.append({'swap':[a,b],'Rphi':st['R_phi'],'R2':st['R2']})
swaps.sort(key=lambda x:x['Rphi']);swapsR2=sorted(swaps,key=lambda x:x['R2']);print('swaps done',time.time()-t1,'bestRphi',swaps[0],'minR2',swapsR2[0],'base',rec['R_phi'],rec['R2'],flush=True)
# random full orders 10
rng2=np.random.default_rng(732);rorders=[]
for it in range(10):
 perm=[int(x) for x in rng2.permutation(21)];st=lib.order_stats(D,wt,perm);rorders.append({'perm':perm,'Rphi':st['R_phi'],'R2':st['R2']})
print('random orders done',time.time()-t1,'minRphi',min(x['Rphi'] for x in rorders),flush=True)
hist={str(a):int(np.sum(wt==a)) for a in sorted(set(wt.tolist()))}
out={'K':rec['K'],'pivots':rec['pivots'],'free_cols':free,'rref_degrees':98,'base':{k:rec[k] for k in ['D','Z','E_a','target','C_full','R_phi','R2','R_J','R_full','hit_bad']},'extra':{'EC':ex['EC'].tolist(),'EC2':ex['EC2'].tolist(),'Elog':ex['Elog'].tolist(),'Ephi':ex['Ephi'].tolist(),'Epnz':ex['Epnz'].tolist(),'h':ex['h'].tolist(),'gap':ex['gap'].tolist(),'sumln':sumln,'bstar_margin':margin,'Iq':Iq,'Iq_ratio':Iq/rec['R_phi']},'ranks':{'A9':rank7(K[:,:9]),'B12':rank7(K[:,9:]),'A10':rank7(K[:,:10]),'B11':rank7(K[:,10:])},'sign_stabilizer':stab,'sign_orbit':(1<<21)//stab,'local_probe':{'tried':60,'valid_count':len(valid),'valid_mutations':valid,'seconds':round(time.time()-t0,2)},'swap_order_210':{'best_Rphi':swaps[0],'min_R2':swapsR2[0],'worst_Rphi':swaps[-1],'count':len(swaps),'seconds':round(time.time()-t1,2)},'random_orders_10':rorders,'hist':hist}
with open(os.path.join(OUT,'01_ordered_probe.json'),'w') as f:json.dump(out,f,indent=2)
print('done valid',len(valid),'tried 60 seconds',round(time.time()-t0,2))
