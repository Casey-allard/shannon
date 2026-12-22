#!/usr/bin/env python3
"""Phase 81: order interleavings/permutation sampling on full D sets n33=n21(D7721)⊕n12(D153), n36=n21⊕n15(D563)."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
U=1.0/(2*math.cos(math.pi/7));LN=math.log(1/U);P=7
# read witness K rows
A=json.load(open(os.path.join(ROOT,'runs/phase79/pod_s_spectral/w1_n27_n33/outputs/01_n27_n33_build.json')))['n33_new']['K_rows']
B=json.load(open(os.path.join(ROOT,'runs/phase79/pod_s_spectral/w2_n36_n39/outputs/01_lifts.json')))['n36']['K_rows']
K33=np.array(A,dtype=np.int64);K36=np.array(B,dtype=np.int64)
K12=K33[7:,21:];K15=K36[7:,21:]
print('shapes',K33.shape,K36.shape,'K12',K12.shape,'K15',K15.shape,flush=True)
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
for nm,M in [('K33',K33),('K36',K36),('K12',K12),('K15',K15)]:
 R,p=rref(M);print(nm,'rank',len(p),'piv',p,flush=True)
def signed(k):
 D=np.array(list(itertools.product((0,1,6),repeat=k)),dtype=np.int8);return D,(D!=0).sum(axis=1).astype(np.int8)
def buildD(K):
 M=np.asarray(K,dtype=np.float32)%7;r=M.shape[0];n=M.shape[1];s=n//2
 Dl,wl=signed(s);Dr,wr=signed(n-s);POW=(7**np.arange(r-1,-1,-1)).astype(np.int32)
 sl=np.rint(Dl.astype(np.float32)@M[:,:s].T).astype(np.int32)%7;kl=(sl*POW).sum(axis=1)
 sr=np.rint(Dr.astype(np.float32)@M[:,s:].T).astype(np.int32)%7;kr=((7-sr)%7*POW).sum(axis=1)
 ol=np.argsort(kl,kind='stable');orr=np.argsort(kr,kind='stable');ksl=kl[ol];ksr=kr[orr];common=np.intersect1d(ksl,ksr);li0=np.searchsorted(ksl,common,'left');li1=np.searchsorted(ksl,common,'right');ri0=np.searchsorted(ksr,common,'left');ri1=np.searchsorted(ksr,common,'right');na=(li1-li0).astype(np.int64);nb=(ri1-ri0).astype(np.int64);counts=na*nb;tot=int(counts.sum());grp=np.repeat(np.arange(len(common)),counts);starts=np.cumsum(counts)-counts;pos=np.arange(tot,dtype=np.int64)-np.repeat(starts,counts);nbg=nb[grp];ai=ol[li0[grp]+pos//nbg];bi=orr[ri0[grp]+pos%nbg];D=np.hstack([Dl[ai],Dr[bi]]).astype(np.uint8);wt=(wl[ai].astype(np.int16)+wr[bi].astype(np.int16)).astype(np.uint8);return D,wt
D12,w12=buildD(K12);D15,w15=buildD(K15);print('D12',D12.shape,'D15',D15.shape,flush=True)
D21,w21=buildD(np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,14,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)) if False else (None,None)
# above hardcoded typo avoided: build D21 from K33 first7 rows first21
D21,w21=buildD(K33[:7,:21]);print('D21',D21.shape,flush=True)
# product D arrays uint8
D33=np.hstack([np.repeat(D21,len(D12),axis=0),np.tile(D12,(len(D21),1))]).astype(np.uint8);wt33=(w21[:,None].astype(np.int16)+w12[None,:].astype(np.int16)).reshape(-1).astype(np.uint8)
D36=np.hstack([np.repeat(D21,len(D15),axis=0),np.tile(D15,(len(D21),1))]).astype(np.uint8);wt36=(w21[:,None].astype(np.int16)+w15[None,:].astype(np.int16)).reshape(-1).astype(np.uint8)
del D21,w21,D12,w12,D15,w15;print('D33',D33.shape,'D36',D36.shape,flush=True)
def stats(D,wt,n,order=None):
 # full D set projected in order; void lexsort for speed
 Dp=np.ascontiguousarray(D if order is None else D[:,order]);idx=np.argsort(Dp.view(np.dtype((np.void,n))).ravel(),kind='stable');Ds=Dp[idx];w=U**wt.astype(float);Z=float(w.sum());r=w/Z;wk=r[idx];Ea=float(np.sum(r*wt));target=Ea*LN;Cfull=float(np.sum(r*r));EC=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC[i]=float(np.sum(gm*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*(np.where(C>=1-1e-15,0.0,libphi(C)))))
  prev=ch
 return {'D':len(D),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'Elog':Eneg,'Ephi':Ephi,'Rphi':float(Ephi.sum()-target),'R2':float(Eneg.sum()-target),'RJ':float(-np.sum(np.log(EC))-target),'Rfull':float(-math.log(Cfull)-target)}
# vectorized phi m<=3 exact
def libphi(C):
 C=np.asarray(C,dtype=np.float64);best=np.full(C.shape,np.inf)
 for m in (2,3):
  for k in range(1,m):
   V=C-1.0/m;ok=V>=-1e-13;db=np.sqrt(np.maximum(V,0.0)*(m-k)/(k*m));da=np.sqrt(np.maximum(V,0.0)*k/((m-k)*m));b=1.0/m+db;a=1.0/m-da;ok&=(a>=-1e-12);aa=np.maximum(a,0.0);ent=-k*b*np.log(b)-(m-k)*np.where(aa>0,aa*np.log(np.where(aa>0,aa,1.0)),0.0);best=np.where(ok,np.minimum(best,ent),best)
 out=np.where(C>=1.0-1e-15,0.0,best);out=np.where(C<=1.0/3.0+1e-14,math.log(3.0),out);return out
def run_product(name,D,wt,n,na,nb,base_expected,seed):
 print('\nSTART',name,'D',len(D),flush=True);tstart=time.time();records=[]
 def ev(label,perm):
  t0=time.time();st=stats(D,wt,n,perm);dt=time.time()-t0;rec={'label':label,'kind':label.split(':')[0],'Rphi':st['Rphi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull'],'seconds':round(dt,3)};rec['perm']=None if perm is None else [int(x) for x in perm];records.append(rec);print(name,label,'Rphi',round(st['Rphi'],12),'R2',round(st['R2'],12),'RJ',round(st['RJ'],12),'sec',round(dt,2),flush=True);return st
 base=ev('base',None);print(name,'base expected',base_expected,'diff',base['Rphi']-base_expected,flush=True)
 rng=np.random.default_rng(seed)
 # factor-preserving interleavings (random merge)
 def interleave():
  labels=np.array([0]*na+[1]*nb);rng.shuffle(labels);pa=[i for i in range(na)];pb=[na+i for i in range(nb)];ia=ib=0;perm=[]
  for l in labels:
   if l==0:perm.append(pa[ia]);ia+=1
   else:perm.append(pb[ib]);ib+=1
  return perm
 for k in range(2):ev(f'interleave{k}',interleave())
 # block9<->11 internal swap n21 only, other factor last
 p=list(range(n));p[9],p[11]=p[11],p[9];ev('block9_11',p)
 # random full permutations
 nwork=4 if n==33 else 2
 for k in range(nwork):
  t0=time.time();ev(f'randperm{k}',rng.permutation(n).tolist())
 # random swaps from base
 nsw=8 if n==33 else 3
 for k in range(nsw):
  p=list(range(n));a,b=rng.choice(n,2,replace=False);p[a],p[b]=p[b],p[a];ev(f'randswap{k}_{a}_{b}',p)
 # random insertions from base
 nins=4 if n==33 else 2
 for k in range(nins):
  p=list(range(n));a=int(rng.integers(n));b=int(rng.integers(n));x=p.pop(a);p.insert(b,x);ev(f'randins{k}_{a}_{b}',p)
 # limited SA hillclimb on random swaps from best so far
 best=min(records,key=lambda r:r['Rphi']);bestperm=best['perm'] if best['perm'] is not None else list(range(n));cur=best['Rphi'];nstep=3 if n==33 else 1
 for it in range(nstep):
  if time.time()-tstart>70:break
  improved=False
  for j in range(3):
   p=bestperm[:];a,b=rng.choice(n,2,replace=False);p[a],p[b]=p[b],p[a];t0=time.time();st=stats(D,wt,n,p);dt=time.time()-t0;rec={'label':f'sa{it}_{j}_{a}_{b}','kind':'sa','Rphi':st['Rphi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull'],'seconds':round(dt,3),'perm':[int(x) for x in p]};records.append(rec);print(name,rec['label'],'Rphi',round(rec['Rphi'],12),'R2',round(rec['R2'],12),'sec',round(dt,2),flush=True)
   if rec['Rphi']<cur-1e-12:cur=rec['Rphi'];bestperm=p;improved=True
  if not improved:pass
 print(name,'DONE evals',len(records),'elapsed',round(time.time()-tstart,2),'best',min(records,key=lambda r:r['Rphi']),flush=True)
 return {'n':n,'D':len(D),'base':base,'records':records,'best':min(records,key=lambda r:r['Rphi']),'elapsed':round(time.time()-tstart,2),'base_expected':base_expected}
res33=run_product('n33',D33,wt33,33,21,12,1.5059860904577344,81)
res36=run_product('n36',D36,wt36,36,21,15,1.6343827662191055,82)
out={'n33':res33,'n36':res36}
with open(os.path.join(OUT,'01_interleave.json'),'w') as f:json.dump(out,f,indent=2)
print('ALL DONE')
