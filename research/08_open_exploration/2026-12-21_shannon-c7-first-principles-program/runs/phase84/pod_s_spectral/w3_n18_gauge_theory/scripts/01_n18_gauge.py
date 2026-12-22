#!/usr/bin/env python3
"""Phase 84: n18 D2069 gauge theory + full-kernel probes; additive N thresholds."""
import importlib.util,itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True);ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
path=os.path.join(ROOT,'runs/phase69/pod_e_entropy/members/c7-e-w2/scripts/n18_lib.py');spec=importlib.util.spec_from_file_location('n18lib',path);lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
U=lib.U1;LN=lib.LN1U;P=7;n=18;rank=6
K18=np.array(json.load(open(os.path.join(ROOT,'runs/phase79/pod_s_spectral/w2_n36_n39/outputs/01_lifts.json')))['factors']['n18new']['K_rows'],dtype=np.int64)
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
R0,piv=rref(K18);K=np.array(R0,dtype=np.int64);free=[c for c in range(n) if c not in piv];print('piv',piv,'free',free,flush=True)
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
for k in [3,6,9,12,15]:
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
print('sign stab',stab,'orbit',(1<<18)//stab,flush=True)
# baseline D direct + stats
Dbase,wtbase=lib.buildD(K)
def stats(D,wt,n):
 w=U**wt.astype(float);Z=float(w.sum());r=w/Z;Ea=float(np.sum(r*wt));target=Ea*LN;Cfull=float(np.sum(r*r));Dc=np.ascontiguousarray(D);idx=np.argsort(Dc.view(np.dtype((np.void,n))).ravel(),kind='stable');Ds=Dc[idx];wk=r[idx];EC=np.zeros(n);EC2=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC[i]=float(np.sum(gm*C));EC2[i]=float(np.sum(gm*C*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*lib.phi7(C)));prev=ch
 return {'D':len(D),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'EC2':EC2,'Elog':Eneg,'Ephi':Ephi,'Rphi':float(Ephi.sum()-target),'R2':float(Eneg.sum()-target),'RJ':float(-np.sum(np.log(EC))-target),'Rfull':float(-math.log(Cfull)-target)}
base=stats(Dbase,wtbase,18);print('base',{k:base[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},flush=True)
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515];margin=float(beta[0]*18+beta[1]*(-base['Elog'].sum())+beta[2]*base['EC'].sum()+beta[3]*base['EC2'].sum()-base['target']);Iq=(18-6)*math.log(7)-math.log(base['Z'])-base['target'];print('margin',margin,'Iq',Iq,'ratio',Iq/base['Rphi'],'gap',base['Rphi']-base['R2'],flush=True)
# generic hit rank6 all117648
CO=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int8);CO=CO[np.any(CO!=0,axis=1)];COF=CO.astype(np.float32)
def hit18(Km):
 Kf=np.asarray(Km,dtype=np.float32)%7;idx=None
 for a,b in ((0,6),(6,12),(12,18)):
  V=(COF if idx is None else COF[idx])@Kf[:,a:b];V=np.rint(V).astype(np.int32)%7;keep=~np.any((V==3)|(V==4),axis=1);idx=np.flatnonzero(keep) if idx is None else idx[keep]
  if len(idx)==0:return 0
 return int(len(idx))
# generic MITM D rank6 n18 split9+9
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int8);W9=(D9!=0).sum(axis=1).astype(np.int8);D9f=D9.astype(np.float32);POW=(7**np.arange(5,-1,-1)).astype(np.int32)
def buildD18(Km):
 Kf=np.asarray(Km,dtype=np.float32)%7;sl=np.rint(D9f@Kf[:,:9].T).astype(np.int32)%7;kl=(sl*POW).sum(axis=1);sr=np.rint(D9f@Kf[:,9:].T).astype(np.int32)%7;kr=((7-sr)%7*POW).sum(axis=1);ol=np.argsort(kl,kind='stable');orr=np.argsort(kr,kind='stable');ksl=kl[ol];ksr=kr[orr];common=np.intersect1d(ksl,ksr);li0=np.searchsorted(ksl,common,'left');li1=np.searchsorted(ksl,common,'right');ri0=np.searchsorted(ksr,common,'left');ri1=np.searchsorted(ksr,common,'right');na=(li1-li0).astype(np.int64);nb=(ri1-ri0).astype(np.int64);counts=na*nb;tot=int(counts.sum());grp=np.repeat(np.arange(len(common)),counts);starts=np.cumsum(counts)-counts;pos=np.arange(tot,dtype=np.int64)-np.repeat(starts,counts);nbg=nb[grp];ai=ol[li0[grp]+pos//nbg];bi=orr[ri0[grp]+pos%nbg];D=np.hstack([D9[ai],D9[bi]]).astype(np.uint8);wt=(W9[ai].astype(np.int16)+W9[bi].astype(np.int16)).astype(np.uint8);return D,wt
def full_eval(Km):
 bad=hit18(Km);out={'hitting_bad':bad}
 if bad==0:
  Dm,wtm=buildD18(Km);st=stats(Dm,wtm,18);out.update({k:st[k] for k in ['D','Rphi','R2','RJ','Rfull']})
 return out
print('base hit bad',hit18(K),flush=True)
rng=np.random.default_rng(84);res={'rowGL':[],'sign':[],'perm_random':[],'perm_swaps':[],'scale_nonpm1':[],'replace1':[],'replace2':[],'shears':[]}
# rowGL4, sign2
for it in range(4):
 while True:
  A=rng.integers(0,7,size=(6,6));rr=rref(A)
  if len(rr[1])==6:break
 Km=(A@K)%7;ev=full_eval(Km);ev.update({'trial':it});res['rowGL'].append(ev);print('rowGL',it,ev.get('D'),ev.get('Rphi'),flush=True)
for it in range(2):
 eps=[int(x) for x in rng.choice([1,6],size=18)];Km=(K*np.array(eps))%7;ev=full_eval(Km);ev.update({'trial':it});res['sign'].append(ev);print('sign',it,ev.get('D'),ev.get('Rphi'),flush=True)
# order: all153 swaps then 30 random perms
for a in range(18):
 for b in range(a+1,18):
  perm=list(range(18));perm[a],perm[b]=perm[b],perm[a];st=stats(Dbase[:,perm],wtbase,18);res['perm_swaps'].append({'swap':[a,b],'Rphi':st['Rphi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull']})
for it in range(30):
 perm=rng.permutation(18).tolist();st=stats(Dbase[:,perm],wtbase,18);res['perm_random'].append({'perm':perm,'Rphi':st['Rphi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull']})
print('swaps done best',min(res['perm_swaps'],key=lambda x:x['Rphi']),'random min',min(x['Rphi'] for x in res['perm_random']),flush=True)
# non pm1 scalings6
for it in range(6):
 j=int(rng.integers(18));a=int(rng.choice([2,3,4,5]));Km=K.copy();Km[:,j]=Km[:,j]*a%7;ev=full_eval(Km);ev.update({'trial':it,'col':j,'a':a});res['scale_nonpm1'].append(ev);print('scale',it,j,a,'bad',ev['hitting_bad'],flush=True)
# single replacements30
for it in range(30):
 j=int(rng.integers(18));v=rng.integers(0,7,size=rank);Km=K.copy();Km[:,j]=v;ev=full_eval(Km);ev.update({'trial':it,'col':j,'v':v.tolist()});res['replace1'].append(ev)
print('replace1 done valid',sum(x['hitting_bad']==0 for x in res['replace1']),flush=True)
# double replacements15
for it in range(15):
 js=sorted(rng.choice(18,2,replace=False).tolist());Km=K.copy()
 for j in js:Km[:,j]=rng.integers(0,7,size=rank)
 ev=full_eval(Km);ev.update({'trial':it,'cols':js});res['replace2'].append(ev)
print('replace2 done valid',sum(x['hitting_bad']==0 for x in res['replace2']),flush=True)
# shears30
for it in range(30):
 j=int(rng.integers(18));k=int(rng.integers(18))
 while k==j:k=int(rng.integers(18))
 c=int(rng.integers(1,7));Km=K.copy();Km[:,j]=(Km[:,j]+c*Km[:,k])%7;ev=full_eval(Km);ev.update({'trial':it,'dst':j,'src':k,'c':c});res['shears'].append(ev)
print('shears done valid',sum(x['hitting_bad']==0 for x in res['shears']),flush=True)
summary={}
for k,v in res.items():
 if k.startswith('perm'):summary[k]={'trials':len(v),'best_Rphi':min(x['Rphi'] for x in v),'min_R2':min(x['R2'] for x in v),'lower_Rphi':sum(x['Rphi']<base['Rphi']-1e-10 for x in v)};continue
 valid=[x for x in v if x['hitting_bad']==0];lower=[x for x in valid if x['Rphi']<base['Rphi']-1e-10]
 summary[k]={'trials':len(v),'valid':len(valid),'invalid':len(v)-len(valid),'lower_Rphi':len(lower),'best_Rphi':min([x['Rphi'] for x in valid],default=None),'min_R2':min([x['R2'] for x in valid],default=None)}
print('summary',summary,flush=True)
# additive N thresholds via enumeration known factors (current record levels)
factors=[('N18',18,.8201487036600299),('M21',21,.9468978101681191),('B15',15,.6874849560509868),('A12',12,.5590882802896164),('C9',9,.429682791149131),('F6',6,.2968474043413578),('L3',3,.1524906629536505)]
def combos(target,maxn=3):
 out=[]
 def rec(rem,start,val,names):
  if rem==0:out.append((val,names[:]));return
  for i in range(start,len(factors)):
   nm,l,v=factors[i]
   if l<=rem and len(names)<maxn:rec(rem-l,i,val+v,names+[nm])
 rec(target,0,0,[]);return sorted(out)
thresholds={}
for target in [33,36,39,45,48]:
 allc=combos(target,4);cur=min(v for v,_ in allc);withN=[(v,names) for v,names in allc if any(nm=='N18' for nm in names)]
 best_withN=min(withN) if withN else None
 if best_withN:
  cnt=sum(nm=='N18' for nm in best_withN[1]);drop=(best_withN[0]-cur)/cnt if cnt else None
  thresholds[str(target)]={'current_min':cur,'current_names':min(allc)[1],'best_with_N':best_withN,'N_count':cnt,'required_N_drop_if_only_N_varies':drop,'N_threshold':.8201487036600299-drop if drop is not None else None,'no_N_alternative_beats_current':False}
 else:thresholds[str(target)]={'current_min':cur,'current_names':min(allc)[1],'no_N_alternative':True}
print('thresholds',thresholds,flush=True)
out={'K':K.tolist(),'pivots':piv,'free_cols':free,'rref_degrees':rank*(n-rank),'parts':parts,'sign_stab':stab,'sign_orbit':(1<<18)//stab,'base':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in base.items()},'margin':margin,'Iq':Iq,'Iq_ratio':Iq/base['Rphi'],'probes':res,'summary':summary,'additive_thresholds':thresholds}
with open(os.path.join(OUT,'01_n18_gauge.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
