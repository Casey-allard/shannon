#!/usr/bin/env python3
"""Phase 86: n12 D153 gauge theory + full-kernel probes; threshold n33."""
import importlib.util,itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True);ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
path=os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py');spec=importlib.util.spec_from_file_location('n21lib',path);lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
U=lib.U1;LN=lib.LN1U;P=7;n=12;rank=4
K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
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
R0,piv=rref(K12);K=np.array(R0,dtype=np.int64);free=[c for c in range(n) if c not in piv];print('piv',piv,'free',free,flush=True)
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
parts={}
for k in [3,4,6,8,9]:
 ra=rankg(K[:,:k]);rb=rankg(K[:,k:]);parts[str(k)]={'rankA':ra,'rankB':rb,'MI_over_ln7':ra+rb-rank,'MI':(ra+rb-rank)*math.log(7)}
print('parts',parts,flush=True)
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
print('sign stab',stab,'orbit',(1<<12)//stab,flush=True)
D6=np.array(list(itertools.product((0,1,6),repeat=6)),dtype=np.int8);W6=(D6!=0).sum(axis=1).astype(np.int8);D6f=D6.astype(np.float32);POW=(7**np.arange(3,-1,-1)).astype(np.int32)
def buildD12(Km):
 Kf=np.asarray(Km,dtype=np.float32)%7;sl=np.rint(D6f@Kf[:,:6].T).astype(np.int32)%7;kl=(sl*POW).sum(axis=1);sr=np.rint(D6f@Kf[:,6:].T).astype(np.int32)%7;kr=((7-sr)%7*POW).sum(axis=1);ol=np.argsort(kl,kind='stable');orr=np.argsort(kr,kind='stable');ksl=kl[ol];ksr=kr[orr];common=np.intersect1d(ksl,ksr);li0=np.searchsorted(ksl,common,'left');li1=np.searchsorted(ksl,common,'right');ri0=np.searchsorted(ksr,common,'left');ri1=np.searchsorted(ksr,common,'right');na=(li1-li0).astype(np.int64);nb=(ri1-ri0).astype(np.int64);counts=na*nb;tot=int(counts.sum());grp=np.repeat(np.arange(len(common)),counts);starts=np.cumsum(counts)-counts;pos=np.arange(tot,dtype=np.int64)-np.repeat(starts,counts);nbg=nb[grp];ai=ol[li0[grp]+pos//nbg];bi=orr[ri0[grp]+pos%nbg];D=np.hstack([D6[ai],D6[bi]]).astype(np.uint8);wt=(W6[ai].astype(np.int16)+W6[bi].astype(np.int16)).astype(np.uint8);return D,wt
Dbase,wtbase=buildD12(K)
def stats(D,wt,n):
 w=U**wt.astype(float);Z=float(w.sum());r=w/Z;Ea=float(np.sum(r*wt));target=Ea*LN;Cfull=float(np.sum(r*r));Dc=np.ascontiguousarray(D);idx=np.argsort(Dc.view(np.dtype((np.void,n))).ravel(),kind='stable');Ds=Dc[idx];wk=r[idx];EC=np.zeros(n);EC2=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC[i]=float(np.sum(gm*C));EC2[i]=float(np.sum(gm*C*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*lib.phi_fast(C)));prev=ch
 return {'D':len(D),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'EC2':EC2,'Elog':Eneg,'Ephi':Ephi,'Rphi':float(Ephi.sum()-target),'R2':float(Eneg.sum()-target),'RJ':float(-np.sum(np.log(EC))-target),'Rfull':float(-math.log(Cfull)-target)}
base=stats(Dbase,wtbase,12);print('base',{k:base[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},flush=True)
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515];margin=float(beta[0]*12+beta[1]*(-base['Elog'].sum())+beta[2]*base['EC'].sum()+beta[3]*base['EC2'].sum()-base['target']);Iq=(12-4)*math.log(7)-math.log(base['Z'])-base['target'];print('margin',margin,'Iq',Iq,'ratio',Iq/base['Rphi'],'gap',base['Rphi']-base['R2'],flush=True)
CO=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int8);CO=CO[np.any(CO!=0,axis=1)];COF=CO.astype(np.float32)
def hit12(Km):
 Kf=np.asarray(Km,dtype=np.float32)%7
 V=COF@Kf;V=np.rint(V).astype(np.int32)%7;return int(np.sum(~np.any((V==3)|(V==4),axis=1)))
def full_eval(Km):
 bad=hit12(Km);out={'hitting_bad':bad}
 if bad==0:
  Dm,wtm=buildD12(Km);st=stats(Dm,wtm,12);out.update({k:st[k] for k in ['D','Rphi','R2','RJ','Rfull']})
 return out
print('base hit',hit12(K),flush=True)
rng=np.random.default_rng(86);res={'rowGL':[],'sign':[],'perm_swaps':[],'perm_random':[],'scale_nonpm1':[],'replace1':[],'replace2':[],'replace3':[],'shears':[]}
for it in range(8):
 while True:
  A=rng.integers(0,7,size=(4,4));rr=rref(A)
  if len(rr[1])==4:break
 ev=full_eval((A@K)%7);ev['trial']=it;res['rowGL'].append(ev)
for it in range(4):
 eps=[int(x) for x in rng.choice([1,6],size=12)];ev=full_eval((K*np.array(eps))%7);ev['trial']=it;res['sign'].append(ev)
print('rowGL/sign valid',sum(x['hitting_bad']==0 for x in res['rowGL']),sum(x['hitting_bad']==0 for x in res['sign']),flush=True)
for a in range(12):
 for b in range(a+1,12):
  perm=list(range(12));perm[a],perm[b]=perm[b],perm[a];st=stats(Dbase[:,perm],wtbase,12);res['perm_swaps'].append({'swap':[a,b],'Rphi':st['Rphi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull']})
for it in range(50):
 perm=rng.permutation(12).tolist();st=stats(Dbase[:,perm],wtbase,12);res['perm_random'].append({'perm':perm,'Rphi':st['Rphi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull']})
print('orders done',min(res['perm_swaps'],key=lambda x:x['Rphi']),min(res['perm_swaps'],key=lambda x:x['R2']),min(x['Rphi'] for x in res['perm_random']),flush=True)
for it in range(10):
 j=int(rng.integers(12));a=int(rng.choice([2,3,4,5]));Km=K.copy();Km[:,j]=Km[:,j]*a%7;ev=full_eval(Km);ev.update({'trial':it,'col':j,'a':a});res['scale_nonpm1'].append(ev)
print('scales valid',sum(x['hitting_bad']==0 for x in res['scale_nonpm1']),flush=True)
for it in range(100):
 j=int(rng.integers(12));v=rng.integers(0,7,size=rank);Km=K.copy();Km[:,j]=v;ev=full_eval(Km);ev.update({'trial':it,'col':j,'v':v.tolist()});res['replace1'].append(ev)
print('replace1 valid',sum(x['hitting_bad']==0 for x in res['replace1']),flush=True)
for it in range(50):
 js=sorted(rng.choice(12,2,replace=False).tolist());Km=K.copy()
 for j in js:Km[:,j]=rng.integers(0,7,size=rank)
 ev=full_eval(Km);ev.update({'trial':it,'cols':js});res['replace2'].append(ev)
print('replace2 valid',sum(x['hitting_bad']==0 for x in res['replace2']),flush=True)
for it in range(20):
 j0=int(rng.integers(10));js=list(range(j0,j0+3));Km=K.copy()
 for j in js:Km[:,j]=rng.integers(0,7,size=rank)
 ev=full_eval(Km);ev.update({'trial':it,'cols':js});res['replace3'].append(ev)
print('replace3 valid',sum(x['hitting_bad']==0 for x in res['replace3']),flush=True)
for it in range(100):
 j=int(rng.integers(12));k=int(rng.integers(12))
 while k==j:k=int(rng.integers(12))
 c=int(rng.integers(1,7));Km=K.copy();Km[:,j]=(Km[:,j]+c*Km[:,k])%7;ev=full_eval(Km);ev.update({'trial':it,'dst':j,'src':k,'c':c});res['shears'].append(ev)
print('shears valid',sum(x['hitting_bad']==0 for x in res['shears']),flush=True)
summary={}
for k,v in res.items():
 if k.startswith('perm'):summary[k]={'trials':len(v),'best_Rphi':min(x['Rphi'] for x in v),'min_R2':min(x['R2'] for x in v),'lower_Rphi':sum(x['Rphi']<base['Rphi']-1e-10 for x in v)};continue
 valid=[x for x in v if x['hitting_bad']==0];lower=[x for x in valid if x['Rphi']<base['Rphi']-1e-10]
 summary[k]={'trials':len(v),'valid':len(valid),'invalid':len(v)-len(valid),'lower_Rphi':len(lower),'best_Rphi':min([x['Rphi'] for x in valid],default=None),'min_R2':min([x['R2'] for x in valid],default=None),'D_range':[min([x['D'] for x in valid],default=None),max([x['D'] for x in valid],default=None)]}
print('summary',summary,flush=True)
out={'K':K.tolist(),'pivots':piv,'free_cols':free,'rref_degrees':rank*(n-rank),'parts':parts,'sign_stab':stab,'sign_orbit':(1<<12)//stab,'base':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in base.items()},'margin':margin,'Iq':Iq,'Iq_ratio':Iq/base['Rphi'],'probes':res,'summary':summary,'thresholds':{'n33_M_A_improves_by':'Delta any Delta>0; n33 new Rphi=1.5059860904577356-Delta etc; D=7721*Dnew;rank11;Z/target/Ea/Cfull product; R2 etc additive','other_current_records':'n12 A only in n33 current; n42 M2,n45 M2+L,n48 M2+F,n39 M+N,n24 M+L,n36 M+B,n30 B2 unaffected unless A enters alternatives'}}
with open(os.path.join(OUT,'01_n12_gauge.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
