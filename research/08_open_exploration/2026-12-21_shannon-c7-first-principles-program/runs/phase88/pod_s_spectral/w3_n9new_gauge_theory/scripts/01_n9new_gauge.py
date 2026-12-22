#!/usr/bin/env python3
"""Phase 88: NEW n9 record gauge + exhaustive single-column replacements/shears/scalings full-kernel."""
import importlib.util,itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True);ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
path=os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py');spec=importlib.util.spec_from_file_location('n21lib',path);lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
U=lib.U1;LN=lib.LN1U;P=7;n=9;rank=3
K=np.array([[1,0,0,5,5,4,4,0,4],[0,1,0,0,0,2,0,0,3],[0,0,1,0,4,4,0,5,2]],dtype=np.int64)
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
R0,piv=rref(K);K=np.array(R0,dtype=np.int64);free=[c for c in range(n) if c not in piv];print('piv',piv,'free',free,flush=True)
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
for k in [3,4,6]:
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
print('sign stab',stab,'orbit',(1<<9)//stab,flush=True)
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
Dbase,wtbase=buildD9(K);base=stats(Dbase,wtbase,9);print('base',{k:base[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},flush=True)
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515];margin=float(beta[0]*9+beta[1]*(-base['Elog'].sum())+beta[2]*base['EC'].sum()+beta[3]*base['EC2'].sum()-base['target']);Iq=(9-3)*math.log(7)-math.log(base['Z'])-base['target'];print('margin',margin,'Iq',Iq,'ratio',Iq/base['Rphi'],'gap',base['Rphi']-base['R2'],flush=True)
CO=np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int8);CO=CO[np.any(CO!=0,axis=1)];COF=CO.astype(np.float32)
def hit9(Km):
 Kf=np.asarray(Km,dtype=np.float32)%7;V=COF@Kf;V=np.rint(V).astype(np.int32)%7;return int(np.sum(~np.any((V==3)|(V==4),axis=1)))
def full_eval(Km,need_D=True):
 if rankg(Km)<3:return {'rank':rankg(Km),'hitting_bad':None,'skip':'rank<3'}
 bad=hit9(Km);out={'rank':3,'hitting_bad':bad}
 if bad==0:
  Dm,wtm=buildD9(Km);st=stats(Dm,wtm,9);out.update({k:st[k] for k in ['D','Rphi','R2','RJ','Rfull']})
 return out
print('base hit',hit9(K),flush=True)
rng=np.random.default_rng(88);res={'rowGL':[],'sign':[],'perm_swaps':[],'perm_random':[],'scale_all':[],'replace1_exhaustive':[],'replace2_sample':[],'replace3_sample':[],'shears_exhaustive':[]}
for it in range(8):
 while True:
  A=rng.integers(0,7,size=(3,3));rr=rref(A)
  if len(rr[1])==3:break
 ev=full_eval((A@K)%7);ev['trial']=it;res['rowGL'].append(ev)
for it in range(4):
 eps=[int(x) for x in rng.choice([1,6],size=9)];ev=full_eval((K*np.array(eps))%7);ev['trial']=it;res['sign'].append(ev)
print('rowGL/sign valid',sum(x.get('hitting_bad')==0 for x in res['rowGL']),sum(x.get('hitting_bad')==0 for x in res['sign']),flush=True)
for a in range(9):
 for b in range(a+1,9):
  perm=list(range(9));perm[a],perm[b]=perm[b],perm[a];st=stats(Dbase[:,perm],wtbase,9);res['perm_swaps'].append({'swap':[a,b],'Rphi':st['Rphi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull']})
for it in range(100):
 perm=rng.permutation(9).tolist();st=stats(Dbase[:,perm],wtbase,9);res['perm_random'].append({'perm':perm,'Rphi':st['Rphi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull']})
print('orders done best swap',min(res['perm_swaps'],key=lambda x:x['Rphi']),'minR2swap',min(res['perm_swaps'],key=lambda x:x['R2']),'randmin',min(x['Rphi'] for x in res['perm_random']),flush=True)
# exhaustive scalings: all columns x all multipliers a=2..6 (includes signs 6 and non-pm1); rank preserved
for j in range(9):
 for a in range(2,7):
  Km=K.copy();Km[:,j]=Km[:,j]*a%7;ev=full_eval(Km);ev.update({'col':j,'a':a});res['scale_all'].append(ev)
print('scales all valid',sum(x.get('hitting_bad')==0 for x in res['scale_all']),flush=True)
# exhaustive single column replacements: each column j, each vector v in F7^3 != current col; rank3 only
t0=time.time();allv=list(itertools.product(range(7),repeat=3))
for j in range(9):
 cur=tuple(int(K[i,j]) for i in range(3))
 for v in allv:
  if v==cur:continue
  Km=K.copy();Km[:,j]=v
  if rankg(Km)<3:continue
  bad=hit9(Km)
  if bad==0:
   Dm,wtm=buildD9(Km);st=stats(Dm,wtm,9);res['replace1_exhaustive'].append({'hitting_bad':0,'rank':3,'col':j,'v':list(v),'D':st['D'],'Rphi':st['Rphi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull']})
print('replace1 exhaustive valid',len(res['replace1_exhaustive']),'sec',round(time.time()-t0,2),flush=True)
# exhaustive single-column shears: j!=k,c=1..6
t0=time.time()
for j in range(9):
 for k in range(9):
  if k==j:continue
  for c in range(1,7):
   Km=K.copy();Km[:,j]=(Km[:,j]+c*Km[:,k])%7;ev=full_eval(Km);ev.update({'dst':j,'src':k,'c':c});res['shears_exhaustive'].append(ev)
print('shears exhaustive valid',sum(x.get('hitting_bad')==0 for x in res['shears_exhaustive']),'sec',round(time.time()-t0,2),flush=True)
# random double replacements100, triple consecutive blocks20
for it in range(100):
 js=sorted(rng.choice(9,2,replace=False).tolist());Km=K.copy()
 for j in js:Km[:,j]=rng.integers(0,7,size=rank)
 ev=full_eval(Km);ev.update({'trial':it,'cols':js});res['replace2_sample'].append(ev)
for it in range(20):
 j0=int(rng.integers(7));js=list(range(j0,j0+3));Km=K.copy()
 for j in js:Km[:,j]=rng.integers(0,7,size=rank)
 ev=full_eval(Km);ev.update({'trial':it,'cols':js});res['replace3_sample'].append(ev)
print('replace2 valid',sum(x.get('hitting_bad')==0 for x in res['replace2_sample']),'replace3 valid',sum(x.get('hitting_bad')==0 for x in res['replace3_sample']),flush=True)
summary={}
for k,v in res.items():
 if k.startswith('perm'):summary[k]={'trials':len(v),'best_Rphi':min(x['Rphi'] for x in v),'min_R2':min(x['R2'] for x in v),'lower_Rphi':sum(x['Rphi']<base['Rphi']-1e-10 for x in v)};continue
 valid=[x for x in v if x.get('hitting_bad')==0];lower=[x for x in valid if x['Rphi']<base['Rphi']-1e-10]
 summary[k]={'trials':len(v),'valid':len(valid),'invalid':len(v)-len(valid),'lower_Rphi':len(lower),'best_Rphi':min([x['Rphi'] for x in valid],default=None),'min_R2':min([x['R2'] for x in valid],default=None),'D_range':[min([x['D'] for x in valid],default=None),max([x['D'] for x in valid],default=None)]}
 if k=='scale_all':
  non=sum(1 for x in v if x.get('hitting_bad')==0 and x['a']!=6);summary[k]['non_sign_valid']=non
print('summary',summary,flush=True)
out={'K':K.tolist(),'pivots':piv,'free_cols':free,'rref_degrees':rank*(n-rank),'parts':parts,'sign_stab':stab,'sign_orbit':(1<<9)//stab,'base':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in base.items()},'margin':margin,'Iq':Iq,'Iq_ratio':Iq/base['Rphi'],'probes':res,'summary':summary,'thresholds':{'n30_MC_new_current':1.3739239401246374,'n30_new_rank':10,'n30_new_D':'7721*Dnew','n30_new_Z':'7.832192218161073*Znew','note':'any R9 drop Δ>0 lowers n30 M+C by Δ; n30 already new record via M+C beats B2 1.3749699121019736; R2/RJ/Rfull additive with M21,target/Ea/Cfull product','other_current_records':'C only in n30 M+C; n33=M+A,n36=M+B,n39=M+N,n42=M²,n45=M²+L,n48=M²+F,n24=M+L unaffected'}}
with open(os.path.join(OUT,'01_n9new_gauge.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
