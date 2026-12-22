#!/usr/bin/env python3
"""Phase 77: CURRENT ordered n21 D7633 .9594114929005944 structure, local probe, all210 swaps + greedy multi-swap order hillclimb."""
import importlib.util,itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'));path=os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py');spec=importlib.util.spec_from_file_location('n21lib',path);lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
P=7;U=lib.U1;LN=lib.LN1U;ln7=math.log(7)
K=np.array([[1,0,0,0,0,0,3,0,0,0,5,0,1,0,4,0,0,2,0,1,0],[0,1,0,0,0,0,2,0,0,0,0,0,6,0,0,0,0,0,3,3,0],[0,0,1,0,0,0,0,0,5,0,0,3,0,0,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,4,0,3,0,4,6,0,0,2,0,0,6,0,1],[0,0,0,0,1,0,0,0,0,0,3,0,0,2,0,0,0,0,2,0,0],[0,0,0,0,0,1,0,2,0,0,0,2,0,0,0,0,0,0,0,0,4],[0,0,0,0,0,0,0,0,0,0,0,0,5,0,0,0,1,0,3,0,0]],dtype=np.int64)
R0,piv0=lib.rref_mod7(K);K=np.array(R0,dtype=np.int64);piv=list(piv0);free=[c for c in range(21) if c not in piv];print('piv',piv,'free',free,flush=True)
rec=lib.evaluate(K,use_cache=False);print('base',{k:rec[k] for k in ['D','Z','E_a','target','C_full','R_phi','R2','R_J','R_full','hit_bad','pivots']},flush=True)
D,wt=lib.buildD(rec['K']);n=21
def extra_stats(D,wt,n):
 w=lib.U_POW[wt.astype(np.int64)];Z=float(w.sum());r=w/Z;idx=np.lexsort(D.T[::-1]);Ds=D[idx];wk=r[idx];EC2=np.zeros(n);Epnz=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);EC=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC2[i]=float(np.sum(gm*C*C));EC[i]=float(np.sum(gm*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*lib.phi_fast(C)))
  cwnz=np.add.reduceat(wk*(Ds[:,i]!=0),ch);Epnz[i]=float(np.sum(np.bincount(pi,weights=cwnz,minlength=len(gm))));prev=ch
 return {'EC':EC,'EC2':EC2,'Elog':Eneg,'Ephi':Ephi,'Epnz':Epnz,'h':Ephi-Epnz*LN,'gap':Ephi-Eneg}
ex=extra_stats(D,wt,21);print('EC',ex['EC']);print('Elog',ex['Elog']);print('Ephi',ex['Ephi']);print('gap',ex['gap'],'sum',ex['gap'].sum());print('h',ex['h'],'sum',ex['h'].sum());print('Epnz',ex['Epnz'])
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515];sumln=-float(ex['Elog'].sum());margin=float(beta[0]*21+beta[1]*sumln+beta[2]*float(ex['EC'].sum())+beta[3]*float(ex['EC2'].sum())-rec['target']);Iq=(21-7)*ln7-math.log(rec['Z'])-rec['target'];print('margin',margin,'Iq',Iq,'ratio',Iq/rec['R_phi'])
# ranks, sign (reuse pivot logic)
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
ranks={'A9':rank7(K[:,:9]),'B12':rank7(K[:,9:]),'A10':rank7(K[:,:10]),'B11':rank7(K[:,10:])}
stab=0
for mask in range(1<<7):
 ep=[-1 if (mask>>i)&1 else 1 for i in range(7)];eps=[None]*21
 for i,c in enumerate(piv):eps[c]=ep[i]
 ok=True
 for j in free:
  vals=[ep[rr] for rr in range(7) if K[rr,j]%7]
  if vals:
   if len(set(vals))>1:ok=False;break
   eps[j]=vals[0]
 if not ok:continue
 if np.array_equal((np.diag(ep)@K)%7,(K*np.array(eps))%7):stab+=1
print('ranks',ranks,'sign',stab,(1<<21)//stab,flush=True)
# local single-entry probe60
rng=np.random.default_rng(76);valid=[];t0=time.time()
for it in range(60):
 KK=K.copy();j=int(rng.choice(free));i=int(rng.integers(0,7));old=int(KK[i,j]);new=int(rng.choice([x for x in range(7) if x!=old]));KK[i,j]=new;rr=lib.rref_mod7(KK)
 bad=-1 if rr is None else lib.hitting_bad(rr[0]);ent={'trial':it,'entry':[i,j],'old':old,'new':new,'hitting_bad':bad}
 if rr is not None and bad==0:
  try:
   DD,WW=lib.buildD(rr[0]);st=lib.stats_from_D(DD,WW);ent.update({'D':st['D'],'Rphi':st['R_phi'],'R2':st['R2'],'Rfull':st['R_full']});valid.append(ent);print('VALID',it,i,j,old,'->',new,'D',st['D'],'Rphi',st['R_phi'],'R2',st['R2'],flush=True)
  except Exception as e:print(e)
 else:print('invalid',it,'bad',bad,flush=True)
 if time.time()-t0>80:break
print('local done',len(valid),round(time.time()-t0,2),flush=True)
# all210 swaps from current order, then greedy iterative swap hillclimb
base_order=list(range(21));cur_perm=base_order[:];cur=rec['R_phi'];curR2=rec['R2'];chain=[];allsteps=[]
t1=time.time()
def eval_order(perm):
 return lib.order_stats(D,wt,perm)
for step in range(10):
 best=None;bestswap=None
 for a in range(21):
  for b in range(a+1,21):
   perm=cur_perm[:];perm[a],perm[b]=perm[b],perm[a];st=eval_order(perm);r=st['R_phi']
   if best is None or r<best:best=r;bestswap=[a,b];bestperm=perm;bestR2=st['R2']
 if step==0:
  # collect full distribution for identity's all210
  allsteps=[]; # will below maybe expensive duplicate; instead skip storing all; record best/worst counts maybe later
  pass
 if best<cur-1e-12:
  chain.append({'step':step,'swap':bestswap,'Rphi_before':cur,'Rphi_after':best,'R2_after':bestR2,'perm':bestperm});cur=best;curR2=bestR2;cur_perm=bestperm;print('ACCEPT step',step,'swap',bestswap,'Rphi',cur,'R2',curR2,'perm',bestperm,flush=True)
 else:
  chain.append({'step':step,'best_swap':bestswap,'best_Rphi':best,'current':cur,'no_improve':True});print('STOP step',step,'bestswap',bestswap,'best',best,'cur',cur,flush=True);break
 if time.time()-t1>50:break
# random10 full orders
rng2=np.random.default_rng(762);rorders=[]
for it in range(10):
 perm=[int(x) for x in rng2.permutation(21)];st=eval_order(perm);rorders.append({'perm':perm,'Rphi':st['R_phi'],'R2':st['R2']})
print('orders done',round(time.time()-t1,2),'chain',chain,'random min',min(x['Rphi'] for x in rorders),flush=True)
out={'K':rec['K'],'pivots':piv,'free_cols':free,'ranks':ranks,'base':{k:rec[k] for k in ['D','Z','E_a','target','C_full','R_phi','R2','R_J','R_full','hit_bad']},'extra':{'EC':ex['EC'].tolist(),'EC2':ex['EC2'].tolist(),'Elog':ex['Elog'].tolist(),'Ephi':ex['Ephi'].tolist(),'Epnz':ex['Epnz'].tolist(),'h':ex['h'].tolist(),'gap':ex['gap'].tolist(),'sumln':sumln,'bstar_margin':margin,'Iq':Iq,'Iq_ratio':Iq/rec['R_phi']},'sign_stab':stab,'sign_orbit':(1<<21)//stab,'local_probe':{'tried':60,'valid_count':len(valid),'valid_mutations':valid,'seconds':round(time.time()-t0,2)},'swap_hillclimb':{'chain':chain,'final_Rphi':cur,'final_R2':curR2,'final_perm':cur_perm,'seconds':round(time.time()-t1,2)},'random_orders_10':rorders,'id_swap_best_from_step0':chain[0]}
with open(os.path.join(OUT,'01_ordered_probe77.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
