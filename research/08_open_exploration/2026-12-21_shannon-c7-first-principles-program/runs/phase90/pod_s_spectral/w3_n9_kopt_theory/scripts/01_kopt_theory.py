#!/usr/bin/env python3
"""Phase 90: n9 Kopt A/B/C invariants, exact all9! order DP, exhaustive gauge/structural probes."""
import importlib.util,itertools,json,math,os,time,hashlib,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True);ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
path=os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py');spec=importlib.util.spec_from_file_location('n21lib',path);lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
U=lib.U1;LN=lib.LN1U;P=7;n=9;rank=3
KA=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)
KB=np.array([[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]],dtype=np.int64)
KC=np.array([[1,0,4,5,0,6,1,6,4],[0,1,0,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]],dtype=np.int64)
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
D4=np.array(list(itertools.product((0,1,6),repeat=4)),dtype=np.int8);W4=(D4!=0).sum(axis=1).astype(np.int8);D4f=D4.astype(np.float32);D5=np.array(list(itertools.product((0,1,6),repeat=5)),dtype=np.int8);W5=(D5!=0).sum(axis=1).astype(np.int8);D5f=D5.astype(np.float32);POW=(7**np.arange(2,-1,-1)).astype(np.int32)
def buildD9(Km):
 Kf=np.asarray(Km,dtype=np.float32)%7;sl=np.rint(D4f@Kf[:,:4].T).astype(np.int32)%7;kl=(sl*POW).sum(axis=1);sr=np.rint(D5f@Kf[:,4:].T).astype(np.int32)%7;kr=((7-sr)%7*POW).sum(axis=1);ol=np.argsort(kl,kind='stable');orr=np.argsort(kr,kind='stable');ksl=kl[ol];ksr=kr[orr];common=np.intersect1d(ksl,ksr);li0=np.searchsorted(ksl,common,'left');li1=np.searchsorted(ksl,common,'right');ri0=np.searchsorted(ksr,common,'left');ri1=np.searchsorted(ksr,common,'right');na=(li1-li0).astype(np.int64);nb=(ri1-ri0).astype(np.int64);counts=na*nb;tot=int(counts.sum());grp=np.repeat(np.arange(len(common)),counts);starts=np.cumsum(counts)-counts;pos=np.arange(tot,dtype=np.int64)-np.repeat(starts,counts);nbg=nb[grp];ai=ol[li0[grp]+pos//nbg];bi=orr[ri0[grp]+pos%nbg];D=np.hstack([D4[ai],D5[bi]]).astype(np.uint8);wt=(W4[ai].astype(np.int16)+W5[bi].astype(np.int16)).astype(np.uint8);return D,wt
def stats(D,wt,n):
 w=U**wt.astype(float);Z=float(w.sum());r=w/Z;Ea=float(np.sum(r*wt));target=Ea*LN;Cfull=float(np.sum(r*r));Dc=np.ascontiguousarray(D);idx=np.argsort(Dc.view(np.dtype((np.void,n))).ravel(),kind='stable');Ds=Dc[idx];wk=r[idx];EC=np.zeros(n);EC2=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC[i]=float(np.sum(gm*C));EC2[i]=float(np.sum(gm*C*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*lib.phi_fast(C)));prev=ch
 return {'D':len(D),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'EC2':EC2,'Elog':Eneg,'Ephi':Ephi,'Rphi':float(Ephi.sum()-target),'R2':float(Eneg.sum()-target),'RJ':float(-np.sum(np.log(EC))-target),'Rfull':float(-math.log(Cfull)-target)}
CO=np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int8);CO=CO[np.any(CO!=0,axis=1)];COF=CO.astype(np.float32)
def hit9(Km):
 Kf=np.asarray(Km,dtype=np.float32)%7;V=COF@Kf;V=np.rint(V).astype(np.int32)%7;return int(np.sum(~np.any((V==3)|(V==4),axis=1)))
def full_eval(Km):
 if rankg(Km)<3:return {'rank':rankg(Km),'hitting_bad':None,'skip':'rank<3'}
 bad=hit9(Km);out={'rank':3,'hitting_bad':bad}
 if bad==0:
  Dm,wtm=buildD9(Km);st=stats(Dm,wtm,9);out.update({k:st[k] for k in ['D','Rphi','R2','RJ','Rfull']})
 return out
def invariants(name,K):
 R,piv=rref(K);free=[c for c in range(9) if c not in piv];D,wt=buildD9(R);st=stats(D,wt,9);stab=0
 for mask in range(8):
  ep=[-1 if (mask>>i)&1 else 1 for i in range(3)];eps=[None]*9
  for i,c in enumerate(piv):eps[c]=ep[i]
  ok=True
  for j in free:
   vals=[ep[rr] for rr in range(3) if R[rr,j]%7]
   if vals:
    if len(set(vals))>1:ok=False;break
    eps[j]=vals[0]
  if ok and np.array_equal((np.diag(ep)@R)%7,(R*np.array(eps))%7):stab+=1
 parts={}
 for k in [3,4,6]:
  ra=rankg(R[:,:k]);rb=rankg(R[:,k:]);parts[str(k)]={'rankA':ra,'rankB':rb,'MI_over_ln7':ra+rb-3}
 hist={str(a):int(np.sum(wt==a)) for a in sorted(set(wt.tolist()))};digest=hashlib.sha256(np.sort(D.view(np.dtype((np.void,9))).ravel()).tobytes()).hexdigest()[:32]
 # sorted coordinate signatures under rowGL/sign/permutation: unordered pair counts (#1,#6)
 cs=[]
 for j in range(9):cs.append(tuple(sorted((int(np.sum(D[:,j]==1)),int(np.sum(D[:,j]==6))))))
 colsig=sorted(cs);beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515]
 margin=float(beta[0]*9+beta[1]*(-st['Elog'].sum())+beta[2]*st['EC'].sum()+beta[3]*st['EC2'].sum()-st['target']);Iq=(9-3)*math.log(7)-math.log(st['Z'])-st['target']
 return {'name':name,'RREF':R.tolist(),'pivots':piv,'free_cols':free,'degrees':3*len(free),'parts':parts,'sign_stab':stab,'sign_orbit':(1<<9)//stab,'D':D.tolist(),'wt':wt.tolist(),'weight_hist':hist,'digest_sha256_32':digest,'col_signature_sorted':colsig,'stats':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in st.items()},'margin':margin,'Iq':Iq,'Iq_ratio':Iq/st['Rphi']}
invs={nm:invariants(nm,K) for nm,K in [('A',KA),('B',KB),('C',KC)]}
for nm in ['A','B','C']:
 d=invs[nm];s=d['stats'];print(nm,'piv',d['pivots'],'free',d['free_cols'],'stab',d['sign_stab'],'orbit',d['sign_orbit'],'parts',d['parts'],'hist',d['weight_hist'],'digest',d['digest_sha256_32'],'colsig',d['col_signature_sorted'],'Rphi',s['Rphi'],'R2',s['R2'],'RJ',s['RJ'],'Rfull',s['Rfull'],'margin',d['margin'],'Iq',d['Iq'],'ratio',d['Iq_ratio'],flush=True)
# exact all9! order DP for Rphi,R2,RJ using subset increments
def order_dp(D,wt):
 w=U**wt.astype(float);Z=float(w.sum());rn=w/Z;m=len(D);inc_phi={};inc_el={};inc_rj={}
 for mask in range(1<<9):
  cols=[j for j in range(9) if mask>>j&1];key=np.zeros(m,dtype=np.int64)
  for j in cols:key=key*7+D[:,j].astype(np.int64)
  if len(cols)==0:uk=np.array([0]);inv=np.zeros(m,dtype=np.int64)
  else:uk,inv=np.unique(key,return_inverse=True)
  gm=np.bincount(inv,weights=rn,minlength=len(uk))
  for j in range(9):
   if mask>>j&1:continue
   ch=np.bincount(inv*7+D[:,j].astype(np.int64),weights=rn,minlength=len(uk)*7).reshape(len(uk),7);cw=ch[:, [0,1,6]].sum(axis=1);sq=(ch[:,0]**2+ch[:,1]**2+ch[:,6]**2);C=np.divide(sq,gm*gm,out=np.ones(len(gm)),where=gm>0);inc_phi[(mask,j)]=float(np.sum(gm*np.array([lib.phi_fast(np.array([c]))[0] for c in C])));inc_el[(mask,j)]=float(np.sum(gm*(-np.log(C))));EC=float(np.sum(gm*C));inc_rj[(mask,j)]=-math.log(EC)
 dp={k:[1e99]*(1<<9) for k in ['phi','el','rj']};par={k:[None]*(1<<9) for k in ['phi','el','rj']}
 for k in dp:dp[k][0]=0.0
 for mask in range(1<<9):
  for j in range(9):
   if mask>>j&1:continue
   nm=mask|1<<j
   for k,inc in [('phi',inc_phi),('el',inc_el),('rj',inc_rj)]:
    cand=dp[k][mask]+inc[(mask,j)]
    if cand<dp[k][nm]-1e-15:dp[k][nm]=cand;par[k][nm]=(mask,j)
 full=(1<<9)-1;target=float(np.sum(rn*wt))*LN;res={}
 for k in dp:
  perm=[];x=full
  while x:
   mask,j=par[k][x];perm.append(j);x=mask
  perm=perm[::-1];res[k]={'min_cost':dp[k][full],'min_minus_target':dp[k][full]-target,'best_perm':perm}
 return res
for nm in ['A','B','C']:
 D=np.array(invs[nm]['D'],dtype=np.uint8);wt=np.array(invs[nm]['wt'],dtype=np.uint8);t=time.time();dp=order_dp(D,wt);invs[nm]['order_dp']=dp;invs[nm]['order_dp_seconds']=round(time.time()-t,2);print(nm,'DP best Rphi',dp['phi']['min_minus_target'],'perm',dp['phi']['best_perm'],'R2',dp['el']['min_minus_target'],'perm',dp['el']['best_perm'],'RJ',dp['rj']['min_minus_target'],'perm',dp['rj']['best_perm'],'sec',invs[nm]['order_dp_seconds'],flush=True)
# probes on A: rowGL6/sign4/all scalings/exhaustive replacements/shears/random multis
K=np.array(KA,dtype=np.int64);rng=np.random.default_rng(90);res={'rowGL':[],'sign':[],'scale_all':[],'replace1_exhaustive':[],'replace2_sample':[],'replace3_sample':[],'shears_exhaustive':[]}
for it in range(6):
 while True:
  A=rng.integers(0,7,size=(3,3));rr=rref(A)
  if len(rr[1])==3:break
 ev=full_eval((A@K)%7);ev['trial']=it;res['rowGL'].append(ev)
for it in range(4):
 eps=[int(x) for x in rng.choice([1,6],size=9)];ev=full_eval((K*np.array(eps))%7);ev['trial']=it;res['sign'].append(ev)
for j in range(9):
 for a in range(2,7):
  Km=K.copy();Km[:,j]=Km[:,j]*a%7;ev=full_eval(Km);ev.update({'col':j,'a':a});res['scale_all'].append(ev)
# exhaustive replacements rank3 alternatives
allv=list(itertools.product(range(7),repeat=3));t0=time.time()
for j in range(9):
 cur=tuple(int(K[i,j]) for i in range(3))
 for v in allv:
  if v==cur:continue
  Km=K.copy();Km[:,j]=v
  if rankg(Km)<3:continue
  if hit9(Km)==0:
   Dm,wtm=buildD9(Km);st=stats(Dm,wtm,9);res['replace1_exhaustive'].append({'hitting_bad':0,'rank':3,'col':j,'v':list(v),'D':st['D'],'Rphi':st['Rphi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull']})
print('replace1 valid',len(res['replace1_exhaustive']),'sec',round(time.time()-t0,2),flush=True)
for j in range(9):
 for k in range(9):
  if k==j:continue
  for c in range(1,7):
   Km=K.copy();Km[:,j]=(Km[:,j]+c*Km[:,k])%7;ev=full_eval(Km);ev.update({'dst':j,'src':k,'c':c});res['shears_exhaustive'].append(ev)
print('shears valid',sum(x.get('hitting_bad')==0 for x in res['shears_exhaustive']),flush=True)
for it in range(100):
 js=sorted(rng.choice(9,2,replace=False).tolist());Km=K.copy()
 for j in js:Km[:,j]=rng.integers(0,7,size=rank)
 ev=full_eval(Km);ev.update({'trial':it,'cols':js});res['replace2_sample'].append(ev)
for it in range(20):
 j0=int(rng.integers(7));js=list(range(j0,j0+3));Km=K.copy()
 for j in js:Km[:,j]=rng.integers(0,7,size=rank)
 ev=full_eval(Km);ev.update({'trial':it,'cols':js});res['replace3_sample'].append(ev)
base=invs['A']['stats'];summary={}
for g,v in res.items():
 if g in ['rowGL','sign']:
  valid=[x for x in v if x.get('hitting_bad')==0];summary[g]={'trials':len(v),'valid':len(valid),'lower_Rphi':sum(x['Rphi']<base['Rphi']-1e-12 for x in valid),'best_Rphi':min(x['Rphi'] for x in valid),'D_range':[min(x['D'] for x in valid),max(x['D'] for x in valid)]};continue
 if g=='scale_all':
  valid=[x for x in v if x.get('hitting_bad')==0];summary[g]={'trials':len(v),'valid':len(valid),'non_sign_valid':sum(x['a']!=6 for x in valid),'lower_Rphi':sum(x['Rphi']<base['Rphi']-1e-12 for x in valid)};continue
 valid=[x for x in v if x.get('hitting_bad')==0];summary[g]={'trials':len(v),'valid':len(valid),'lower_Rphi':sum(x['Rphi']<base['Rphi']-1e-12 for x in valid),'best_Rphi':min([x['Rphi'] for x in valid],default=None),'min_R2':min([x['R2'] for x in valid],default=None),'D_range':[min(x['D'] for x in valid),max(x['D'] for x in valid)] if valid else [None,None]}
print('summary',summary,flush=True)
# total rank3 replacements count
allv=list(itertools.product(range(7),repeat=3));total=0
for j in range(9):
 cur=tuple(int(K[i,j]) for i in range(3))
 for v in allv:
  if v==cur:continue
  Km=K.copy();Km[:,j]=v
  if rankg(Km)==3:total+=1
summary['replace1_exhaustive']['total_rank3_trials']=total;summary['replace1_exhaustive']['rate']=summary['replace1_exhaustive']['valid']/total
out={'invariants':{nm:{k:v for k,v in invs[nm].items() if k not in ['D','wt','RREF']} for nm in ['A','B','C']},'A_K':invs['A']['RREF'],'B_K':invs['B']['RREF'],'C_K':invs['C']['RREF'],'probes':{g:v for g,v in res.items()},'summary':summary,'propagation':{'n30_M_C_current':1.3658630973848302,'n48_current':2.186011801045,'n51_current':2.312760907553,'note':'any n9 Rphi drop Δ>0 lowers n30,n48,n51 by Δ; rank/D/Z apply; other records no'}}
with open(os.path.join(OUT,'01_kopt_theory.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
