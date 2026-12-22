#!/usr/bin/env python3
"""Phase 93: CURRENT n27=n18 D2069⊕n9 Kopt D47 gauge/structural theory + full-kernel probes."""
import importlib.util,itertools,json,math,os,time,hashlib,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True);ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
spec=importlib.util.spec_from_file_location('n21lib',os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py'));lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
spec18=importlib.util.spec_from_file_location('n18lib',os.path.join(ROOT,'runs/phase69/pod_e_entropy/members/c7-e-w2/scripts/n18_lib.py'));lib18=importlib.util.module_from_spec(spec18);spec18.loader.exec_module(lib18)
U=lib.U1;LN=lib.LN1U;P=7;n=27;rank=9
K18=np.array(json.load(open(os.path.join(ROOT,'runs/phase79/pod_s_spectral/w2_n36_n39/outputs/01_lifts.json')))['factors']['n18new']['K_rows'],dtype=np.int64)
K9=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)
K=np.vstack([np.hstack([K18,np.zeros((6,9),dtype=np.int64)]),np.hstack([np.zeros((3,18),dtype=np.int64),K9])])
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
for k in [3,6,9,12,15,18,21,24]:
 ra=rankg(K[:,:k]);rb=rankg(K[:,k:]);parts[str(k)]={'rankA':ra,'rankB':rb,'MI_over_ln7':ra+rb-rank,'MI':(ra+rb-rank)*math.log(7)}
print('parts',parts,flush=True)
# sign stabilizer exact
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
print('sign stab',stab,'orbit',(1<<27)//stab,flush=True)
# direct factor Ds and product
rec18=lib18.evaluate(K18,use_cache=False);D18,wt18=lib18.buildD(rec18['K'])
D9all=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int8);# 19683 fine
D9=D9all[np.all((D9all@K9.T)%7==0,axis=1)];wt9=np.sum(D9!=0,axis=1).astype(np.uint8)
Dbase=np.hstack([np.repeat(D18,len(D9),axis=0),np.tile(D9,(len(D18),1))]).astype(np.uint8);wtbase=(wt18[:,None].astype(np.int16)+wt9[None,:].astype(np.int16)).reshape(-1).astype(np.uint8)
print('D18',D18.shape,'D9',D9.shape,'Dbase',Dbase.shape,flush=True)
def stats(D,wt,n):
 w=U**wt.astype(float);Z=float(w.sum());r=w/Z;Ea=float(np.sum(r*wt));target=Ea*LN;Cfull=float(np.sum(r*r));Dc=np.ascontiguousarray(D);idx=np.argsort(Dc.view(np.dtype((np.void,n))).ravel(),kind='stable');Ds=Dc[idx];wk=r[idx];EC=np.zeros(n);EC2=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC[i]=float(np.sum(gm*C));EC2[i]=float(np.sum(gm*C*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*lib.phi_fast(C)));prev=ch
 return {'D':len(D),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'EC2':EC2,'Elog':Eneg,'Ephi':Ephi,'Rphi':float(Ephi.sum()-target),'R2':float(Eneg.sum()-target),'RJ':float(-np.sum(np.log(EC))-target),'Rfull':float(-math.log(Cfull)-target)}
t0=time.time();base=stats(Dbase,wtbase,27);print('base sec',round(time.time()-t0,2),{k:base[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},flush=True)
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515];margin=float(beta[0]*27+beta[1]*(-base['Elog'].sum())+beta[2]*base['EC'].sum()+beta[3]*base['EC2'].sum()-base['target']);Iq=(27-9)*math.log(7)-math.log(base['Z'])-base['target'];print('margin',margin,'Iq',Iq,'ratio',Iq/base['Rphi'],'gap',base['Rphi']-base['R2'],flush=True)
hist={str(a):int(np.sum(wtbase==a)) for a in sorted(set(wtbase.tolist()))};digest=hashlib.sha256(np.sort(Dbase.view(np.dtype((np.void,27))).ravel()).tobytes()).hexdigest()[:32];print('hist',hist,'digest',digest,flush=True)
cs=[]
for j in range(27):cs.append(tuple(sorted((int(np.sum(Dbase[:,j]==1)),int(np.sum(Dbase[:,j]==6))))))
print('colsig sorted',sorted(cs),flush=True)
# probes: order random perms (base D stats), gauge rowGL/sign full, scalings, structural samples
res={'rowGL':[],'sign':[],'perm_random':[],'scale_all':[],'replace9':[],'replace18':[],'replace2_sample':[],'shears':[]}
rng=np.random.default_rng(93)
for it in range(100):
 perm=rng.permutation(27).tolist();st=stats(Dbase[:,perm],wtbase,27);res['perm_random'].append({'perm':perm,'Rphi':st['Rphi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull']})
print('perms done min',min(x['Rphi'] for x in res['perm_random']),flush=True)
# generic MITM rank9 n27
D13=np.array(list(itertools.product((0,1,6),repeat=13)),dtype=np.int8);W13=(D13!=0).sum(axis=1).astype(np.int8);D13f=D13.astype(np.float32);D14=np.array(list(itertools.product((0,1,6),repeat=14)),dtype=np.int8);W14=(D14!=0).sum(axis=1).astype(np.int8);D14f=D14.astype(np.float32);POW=(7**np.arange(8,-1,-1)).astype(np.int32);print('tables ready',flush=True)
def buildD27(Km):
 Kf=np.asarray(Km,dtype=np.float32)%7;sl=np.rint(D13f@Kf[:,:13].T).astype(np.int32)%7;kl=(sl*POW).sum(axis=1);sr=np.rint(D14f@Kf[:,13:].T).astype(np.int32)%7;kr=((7-sr)%7*POW).sum(axis=1);ol=np.argsort(kl,kind='stable');orr=np.argsort(kr,kind='stable');ksl=kl[ol];ksr=kr[orr];common=np.intersect1d(ksl,ksr);li0=np.searchsorted(ksl,common,'left');li1=np.searchsorted(ksl,common,'right');ri0=np.searchsorted(ksr,common,'left');ri1=np.searchsorted(ksr,common,'right');na=(li1-li0).astype(np.int64);nb=(ri1-ri0).astype(np.int64);counts=na*nb;tot=int(counts.sum());grp=np.repeat(np.arange(len(common)),counts);starts=np.cumsum(counts)-counts;pos=np.arange(tot,dtype=np.int64)-np.repeat(starts,counts);nbg=nb[grp];ai=ol[li0[grp]+pos//nbg];bi=orr[ri0[grp]+pos%nbg];D=np.hstack([D13[ai],D14[bi]]).astype(np.uint8);wt=(W13[ai].astype(np.int16)+W14[bi].astype(np.int16)).astype(np.uint8);return D,wt
CH=1000000;TMAX=7**rank
def hit_ok(Km):
 Kf=np.asarray(Km,dtype=np.float32)%7
 for st in range(1,TMAX,CH):
  en=min(st+CH,TMAX);idx=np.arange(st,en,dtype=np.int64);co=np.empty((en-st,rank),dtype=np.int8);tmp=idx.copy()
  for k in range(rank-1,-1,-1):co[:,k]=tmp%7;tmp//=7
  cof=co.astype(np.float32)
  for a,b in ((0,9),(9,18),(18,27)):
   V=cof@Kf[:,a:b];V=np.rint(V).astype(np.int32)%7;keep=~np.any((V==3)|(V==4),axis=1);cof=cof[keep]
   if len(cof)==0:break
  if len(cof)>0:return False
 return True
def full_eval(Km):
 t=time.time();ok=hit_ok(Km);out={'hit_pass':ok}
 if ok:
  Dm,wtm=buildD27(Km);st=stats(Dm,wtm,27);out.update({k:st[k] for k in ['D','Rphi','R2','RJ','Rfull']})
 out['seconds']=round(time.time()-t,2);return out
# rowGL1/sign1
while True:
 A=rng.integers(0,7,size=(9,9));rr=rref(A)
 if len(rr[1])==9:break
ev=full_eval((A@K)%7);res['rowGL'].append(ev);print('rowGL',ev,flush=True)
eps=[int(x) for x in rng.choice([1,6],size=27)];ev=full_eval((K*np.array(eps))%7);res['sign'].append(ev);print('sign',ev,flush=True)
# scalings exclude sign? all a=2..6 sample columns 6
for it in range(6):
 j=int(rng.integers(27));a=int(rng.choice([2,3,4,5,6]));Km=K.copy();Km[:,j]=Km[:,j]*a%7;ev=full_eval(Km);ev.update({'col':j,'a':a});res['scale_all'].append(ev);print('scale',j,a,ev['hit_pass'],ev.get('Rphi'),flush=True)
# structural samples
tstruct=time.time()
for group,cols,count in [('replace9',list(range(18,27)),6),('replace18',list(range(18)),6)]:
 for it in range(count):
  if time.time()-tstruct>70:break
  j=int(rng.choice(cols));v=rng.integers(0,7,size=rank);Km=K.copy();Km[:,j]=v;ev=full_eval(Km);ev.update({'trial':it,'col':j});res[group].append(ev);print(group,it,'col',j,'pass',ev['hit_pass'],ev.get('Rphi'),ev.get('seconds'),flush=True)
for it in range(4):
 if time.time()-tstruct>70:break
 js=sorted(rng.choice(27,2,replace=False).tolist());Km=K.copy()
 for j in js:Km[:,j]=rng.integers(0,7,size=rank)
 ev=full_eval(Km);ev.update({'trial':it,'cols':js});res['replace2_sample'].append(ev);print('replace2',it,ev['hit_pass'],ev.get('Rphi'),ev.get('seconds'),flush=True)
for it in range(8):
 if time.time()-tstruct>70:break
 j=int(rng.integers(27));k=int(rng.integers(27))
 while k==j:k=int(rng.integers(27))
 c=int(rng.integers(1,7));Km=K.copy();Km[:,j]=(Km[:,j]+c*Km[:,k])%7;ev=full_eval(Km);ev.update({'trial':it,'dst':j,'src':k,'c':c});res['shears'].append(ev);print('shear',it,j,k,c,'pass',ev['hit_pass'],ev.get('Rphi'),ev.get('seconds'),flush=True)
print('struct elapsed',round(time.time()-tstruct,2),flush=True)
summary={}
for k,v in res.items():
 if k=='perm_random':summary[k]={'trials':len(v),'best_Rphi':min(x['Rphi'] for x in v),'min_R2':min(x['R2'] for x in v),'lower_Rphi':sum(x['Rphi']<base['Rphi']-1e-10 for x in v)};continue
 valid=[x for x in v if x.get('hit_pass')];lower=[x for x in valid if x.get('Rphi',9)<base['Rphi']-1e-10]
 summary[k]={'trials':len(v),'hit_pass':len(valid),'hit_fail':len(v)-len(valid),'lower_Rphi':len(lower),'best_Rphi':min([x['Rphi'] for x in valid],default=None),'min_R2':min([x['R2'] for x in valid],default=None),'D_range':[min([x.get('D',0) for x in valid],default=None),max([x.get('D',0) for x in valid],default=None)] if valid else [None,None]}
print('summary',summary,flush=True)
out={'K':K.tolist(),'pivots':piv,'free_cols':free,'rref_degrees':rank*(n-rank),'parts':parts,'sign_stab':stab,'sign_orbit':(1<<27)//stab,'weight_hist':hist,'digest_sha256_32':digest,'col_signature_sorted':sorted(cs),'base':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in base.items()},'margin':margin,'Iq':Iq,'Iq_ratio':Iq/base['Rphi'],'probes':res,'summary':summary,'old_n27':{'D':84931,'Rphi':1.2437452145094783,'R2':0.7755337971462559,'RJ':0.562059886741948,'Rfull':-0.42000420806011984,'Ea':9.265642064456992,'target':5.456190130131173,'Cfull':0.00649848684621476},'other_alts':{'B15+A12':1.246573236341,'M21+F6':1.2437452145094783,'n9new^3':3*0.4189652872167102,'N18+n9old':0.8201487036600299+0.4296827911491303,'n24+L3':1.0993884731217713+0.15249066295365005,'N18+n9new':0.8201487036600299+0.4189652872167102},'propagation':'any lower n27 by Δ lowers n27; n48 M+N27 from2.186011801045 byΔ; n69 n27+M² from3.132909611212979 byΔ; n90 n27+M³ from4.079807421381099 byΔ; n111..n237 each byΔ; other records without n27 unaffected'}
with open(os.path.join(OUT,'01_n27_new_gauge.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
