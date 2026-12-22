#!/usr/bin/env python3
"""Phase 80: CURRENT n24 D23163 = n21(D7721)⊕line(1,2,3) structure, full-kernel local probe + all276 swaps."""
import importlib.util,itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'));path=os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py');spec=importlib.util.spec_from_file_location('n21lib',path);lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
P=7;U=lib.U1;LN=lib.LN1U;ln7=math.log(7);n=24;rank=8
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K24=np.vstack([np.hstack([K21,np.zeros((7,3),dtype=np.int64)]),np.array([[0]*21+[1,2,3]],dtype=np.int64)])
def rref(M):
 M=np.array(M,dtype=np.int64)%7;nr,nc=M.shape;r=0;piv=[]
 for c in range(nc):
  pr=next((i for i in range(r,nr) if M[i,c]),None)
  if pr is None:continue
  if pr!=r:M[[r,pr]]=M[[pr,r]]
  inv=pow(int(M[r,c]),5,7);M[r]=M[r]*inv%7
  for i in range(nr):
   if i!=r and M[i,c]:M[i]=(M[i]-int(M[i,c])*M[r])%7
  piv.append(c);r+=1
  if r==nr:break
 return M,piv
R0,piv=rref(K24);K=np.array(R0,dtype=np.int64);free=[c for c in range(n) if c not in piv];print('piv',piv,'free',free,'rank',len(piv),flush=True)
# direct D base via n21_lib D21 x D3
rec21=lib.evaluate(K21,use_cache=False);D21,wt21=lib.buildD(rec21['K'])
D3all=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int8);DL=D3all[np.all((D3all@np.array([[1,2,3]],dtype=np.int64).T)%7==0,axis=1)];wtL=np.sum(DL!=0,axis=1).astype(np.int8)
Dbase=np.hstack([np.repeat(D21,len(DL),axis=0),np.tile(DL,(len(D21),1))]).astype(np.int8);wtbase=(wt21[:,None].astype(int)+wtL[None,:].astype(int)).reshape(-1).astype(np.int8)
print('base D',len(Dbase),'wt',np.bincount(wtbase,minlength=25).tolist(),flush=True)
# generic lexsort stats for n up to24
def stats(D,wt,n):
 w=U**wt.astype(float);Z=float(w.sum());r=w/Z;Ea=float(np.sum(r*wt));target=Ea*LN;Cfull=float(np.sum(r*r));idx=np.lexsort(D.T[::-1]);Ds=D[idx];wk=r[idx];EC=np.zeros(n);EC2=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);Epnz=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC[i]=float(np.sum(gm*C));EC2[i]=float(np.sum(gm*C*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*lib.phi_fast(C)))
  cwnz=np.add.reduceat(wk*(Ds[:,i]!=0),ch);Epnz[i]=float(np.sum(np.bincount(pi,weights=cwnz,minlength=len(gm))));prev=ch
 h=Ephi-Epnz*LN
 return {'D':len(D),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'EC2':EC2,'Elog':Eneg,'Ephi':Ephi,'Epnz':Epnz,'h':h,'gap':Ephi-Eneg,'Rphi':float(Ephi.sum()-target),'R2':float(Eneg.sum()-target),'RJ':float(-np.sum(np.log(EC))-target),'Rfull':float(-math.log(Cfull)-target)}
t0=time.time();st=stats(Dbase,wtbase,24);print('base stats sec',round(time.time()-t0,2),{k:st[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},flush=True)
print('EC',st['EC']);print('Elog',st['Elog']);print('Ephi',st['Ephi']);print('gap',st['gap'],'sum',st['gap'].sum());print('h',st['h'],'sum',st['h'].sum());print('Epnz',st['Epnz'])
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515];margin=float(beta[0]*24+beta[1]*(-st['Elog'].sum())+beta[2]*st['EC'].sum()+beta[3]*st['EC2'].sum()-st['target']);Iq=(24-8)*ln7-math.log(st['Z'])-st['target'];print('margin',margin,'Iq',Iq,'ratio',Iq/st['Rphi'],flush=True)
# rank profile natural/alternative partitions and sign stabilizer
def rankg(M):
 M=np.array(M,dtype=int)%7;r=0
 for c in range(M.shape[1]):
  p=next((i for i in range(r,M.shape[0]) if M[i,c]%7),None)
  if p is None:continue
  M[[r,p]]=M[[p,r]];inv=pow(int(M[r,c]),-1,7);M[r]=M[r]*inv%7
  for i in range(M.shape[0]):
   if i!=r and M[i,c]%7:M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
 return r
partitions={}
for k in [3,6,9,12,15,16,18,21]:
 ra=rankg(K[:,:k]);rb=rankg(K[:,k:]);partitions[str(k)]={'rankA':ra,'rankB':rb,'MI_over_ln7':ra+rb-rank,'MI':(ra+rb-rank)*ln7}
print('partitions',partitions,flush=True)
stab=0
for mask in range(1<<rank):
 ep=[-1 if (mask>>i)&1 else 1 for i in range(rank)];eps=[None]*n
 for i,c in enumerate(piv):eps[c]=ep[i]
 ok=True
 for j in free:
  vals=[ep[rr] for rr in range(rank) if K[rr,j]%7]
  if vals:
   if len(set(vals))>1:ok=False;break
   eps[j]=vals[0]
 if not ok:continue
 if np.array_equal((np.diag(ep)@K)%7,(K*np.array(eps))%7):stab+=1
print('sign stab',stab,'orbit',(1<<24)//stab,flush=True)
# generic signed half tables for rank8 n24 MITM (12+12)
D12=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int8);W12=(D12!=0).sum(axis=1).astype(np.int8);D12f=D12.astype(np.float32);POW8=(7**np.arange(7,-1,-1)).astype(np.int32)
def buildD24(Kmat):
 Kf=np.asarray(Kmat,dtype=np.float32)%7;synL=np.rint(D12f@Kf[:,:12].T).astype(np.int32)%7;keyL=(synL*POW8).sum(axis=1);synR=np.rint(D12f@Kf[:,12:].T).astype(np.int32)%7;negR=(7-synR)%7;keyR=(negR*POW8).sum(axis=1);oL=np.argsort(keyL,kind='stable');oR=np.argsort(keyR,kind='stable');ksL=keyL[oL];ksR=keyR[oR];common=np.intersect1d(ksL,ksR);li0=np.searchsorted(ksL,common,'left');li1=np.searchsorted(ksL,common,'right');ri0=np.searchsorted(ksR,common,'left');ri1=np.searchsorted(ksR,common,'right');na=(li1-li0).astype(np.int64);nb=(ri1-ri0).astype(np.int64);counts=na*nb;total=int(counts.sum());grp=np.repeat(np.arange(len(common)),counts);starts=np.cumsum(counts)-counts;pos=np.arange(total,dtype=np.int64)-np.repeat(starts,counts);nbg=nb[grp];aidx=oL[li0[grp]+pos//nbg];bidx=oR[ri0[grp]+pos%nbg];D=np.hstack([D12[aidx],D12[bidx]]);wt=(W12[aidx].astype(np.int16)+W12[bidx].astype(np.int16)).astype(np.int8);return D,wt
# generic rank8 hitting all 5,764,800 coeffs
idxall=np.arange(1,7**rank,dtype=np.int64);CO=np.empty((len(idxall),rank),dtype=np.int8);tmp=idxall.copy()
for k in range(rank-1,-1,-1):CO[:,k]=tmp%7;tmp//=7
COF=CO.astype(np.float32)
def hit24(Kmat,chunks=((0,6),(6,12),(12,18),(18,24))):
 Kf=np.asarray(Kmat,dtype=np.float32)%7;idx=None
 for a,b in chunks:
  V=(COF if idx is None else COF[idx])@Kf[:,a:b];V=np.rint(V).astype(np.int32)%7;keep=~np.any((V==3)|(V==4),axis=1);idx=np.flatnonzero(keep) if idx is None else idx[keep]
  if len(idx)==0:return 0
 return int(len(idx))
t1=time.time();badbase=hit24(K);print('base hitting24 bad',badbase,'sec',round(time.time()-t1,2),flush=True)
# local probe60
rng=np.random.default_rng(80);valid=[];t2=time.time()
for it in range(60):
 KK=K.copy();j=int(rng.choice(free));i=int(rng.integers(0,rank));old=int(KK[i,j]);new=int(rng.choice([x for x in range(7) if x!=old]));KK[i,j]=new
 bad=hit24(KK);ent={'trial':it,'entry':[i,j],'old':old,'new':new,'hitting_bad':bad}
 if bad==0:
  try:
   DD,WW=buildD24(KK);stc=stats(DD,WW,24);ent.update({'D':stc['D'],'Rphi':stc['Rphi'],'R2':stc['R2'],'Rfull':stc['Rfull']});valid.append(ent);print('VALID',it,i,j,old,'->',new,'D',stc['D'],'Rphi',stc['Rphi'],'R2',stc['R2'],flush=True)
  except Exception as e:print('err',e,flush=True)
 else:print('invalid',it,'bad',bad,flush=True)
 if time.time()-t2>130:break
print('local done',len(valid),round(time.time()-t2,2),flush=True)
# all276 swaps from current order; generic stats on Dbase wtbase
cur_perm=list(range(24));cur=st['Rphi'];curR2=st['R2'];chain=[];t3=time.time();best_step=[]
for step in range(10):
 best=None;bestswap=None;bestperm=None;bestR2=None
 for a in range(24):
  for b in range(a+1,24):
   perm=cur_perm[:];perm[a],perm[b]=perm[b],perm[a];ss=stats(Dbase,wtbase,24) if False else None
   # inline permute stats to avoid overhead impossible; call stats with perm support
   ss=stats(Dbase[:,perm],wtbase,24);r=ss['Rphi']
   if best is None or r<best-1e-14:best=r;bestswap=[a,b];bestperm=perm;bestR2=ss['R2']
 if step==0:best_step={'best_swap':bestswap,'best_Rphi':best,'best_R2':bestR2,'current_Rphi':cur,'current_R2':curR2}
 if best<cur-1e-12:
  chain.append({'step':step,'swap':bestswap,'before':cur,'after':best,'R2_after':bestR2,'perm':bestperm});cur=best;curR2=bestR2;cur_perm=bestperm;print('ACCEPT step',step,'swap',bestswap,'Rphi',cur,'R2',curR2,'perm',bestperm,flush=True)
 else:
  chain.append({'step':step,'best_swap':bestswap,'best_Rphi':best,'current':cur,'no_improve':True});print('STOP step',step,'best',bestswap,best,'cur',cur,flush=True);break
 if time.time()-t3>55:break
print('swaps done',round(time.time()-t3,2),'chain',chain,flush=True)
# random10 orders
rng2=np.random.default_rng(802);rorders=[];t4=time.time()
for it in range(10):
 perm=[int(x) for x in rng2.permutation(24)];ss=stats(Dbase[:,perm],wtbase,24);rorders.append({'perm':perm,'Rphi':ss['Rphi'],'R2':ss['R2']})
print('random done',round(time.time()-t4,2),'min',min(x['Rphi'] for x in rorders),flush=True)
out={'K':K.tolist(),'pivots':piv,'free_cols':free,'rref_degrees':rank*(n-rank),'partitions':partitions,'sign_stab':stab,'sign_orbit':(1<<24)//stab,'base':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in st.items()},'margin':margin,'Iq':Iq,'Iq_ratio':Iq/st['Rphi'],'local_probe':{'tried':60,'valid_count':len(valid),'valid_mutations':valid,'seconds':round(time.time()-t2,2)},'swap_hillclimb':{'best_step0':best_step,'chain':chain,'final_Rphi':cur,'final_R2':curR2,'seconds':round(time.time()-t3,2)},'random_orders':rorders}
with open(os.path.join(OUT,'01_n24_probe.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
