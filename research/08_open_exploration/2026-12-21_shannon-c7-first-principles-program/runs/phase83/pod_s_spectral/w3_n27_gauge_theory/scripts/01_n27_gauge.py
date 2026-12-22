#!/usr/bin/env python3
"""Phase 83: n27 D84931 gauge theory + full-kernel structural probes (rank9, p=7)."""
import importlib.util,itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True);ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
path=os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py');spec=importlib.util.spec_from_file_location('n21lib',path);lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
U=lib.U1;LN=lib.LN1U;P=7;n=27;rank=9
K27=np.array(json.load(open(os.path.join(ROOT,'runs/phase79/pod_s_spectral/w1_n27_n33/outputs/01_n27_n33_build.json')))['n27_new']['K_rows'],dtype=np.int64)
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
R0,piv=rref(K27);K=np.array(R0,dtype=np.int64);free=[c for c in range(n) if c not in piv];print('piv',piv,'free',free,flush=True)
# ranks/MI partitions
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
# build D21 x D6 baseline
rec21=lib.evaluate(K[:7,:21],use_cache=False);D21,wt21=lib.buildD(rec21['K'])
K6=K[7:,21:];D6all=np.array(list(itertools.product((0,1,6),repeat=6)),dtype=np.int8);D6=D6all[np.all((D6all@K6.T)%7==0,axis=1)];wt6=np.sum(D6!=0,axis=1).astype(np.uint8);print('D6',len(D6),flush=True)
Dbase=np.hstack([np.repeat(D21,len(D6),axis=0),np.tile(D6,(len(D21),1))]).astype(np.uint8);wtbase=(wt21[:,None].astype(np.int16)+wt6[None,:].astype(np.int16)).reshape(-1).astype(np.uint8);print('Dbase',Dbase.shape,flush=True)
def stats(D,wt,n):
 w=U**wt.astype(float);Z=float(w.sum());r=w/Z;Ea=float(np.sum(r*wt));target=Ea*LN;Cfull=float(np.sum(r*r));Dc=np.ascontiguousarray(D);idx=np.argsort(Dc.view(np.dtype((np.void,n))).ravel(),kind='stable');Ds=Dc[idx];wk=r[idx];EC=np.zeros(n);EC2=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC[i]=float(np.sum(gm*C));EC2[i]=float(np.sum(gm*C*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*lib.phi_fast(C)));prev=ch
 return {'D':len(D),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'EC2':EC2,'Elog':Eneg,'Ephi':Ephi,'Rphi':float(Ephi.sum()-target),'R2':float(Eneg.sum()-target),'RJ':float(-np.sum(np.log(EC))-target),'Rfull':float(-math.log(Cfull)-target)}
t0=time.time();base=stats(Dbase,wtbase,27);print('base',{k:base[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},'sec',round(time.time()-t0,2),flush=True)
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515];margin=float(beta[0]*27+beta[1]*(-base['Elog'].sum())+beta[2]*base['EC'].sum()+beta[3]*base['EC2'].sum()-base['target']);Iq=(27-9)*math.log(7)-math.log(base['Z'])-base['target'];print('margin',margin,'Iq',Iq,'ratio',Iq/base['Rphi'],'gap',base['Rphi']-base['R2'],flush=True)
# generic MITM D rank9 n27 split13+14
D13=np.array(list(itertools.product((0,1,6),repeat=13)),dtype=np.int8);W13=(D13!=0).sum(axis=1).astype(np.int8);D13f=D13.astype(np.float32);D14=np.array(list(itertools.product((0,1,6),repeat=14)),dtype=np.int8);W14=(D14!=0).sum(axis=1).astype(np.int8);D14f=D14.astype(np.float32);POW=(7**np.arange(8,-1,-1)).astype(np.int32);print('tables ready',flush=True)
def buildD27(Km):
 Kf=np.asarray(Km,dtype=np.float32)%7;sl=np.rint(D13f@Kf[:,:13].T).astype(np.int32)%7;kl=(sl*POW).sum(axis=1);sr=np.rint(D14f@Kf[:,13:].T).astype(np.int32)%7;kr=((7-sr)%7*POW).sum(axis=1);ol=np.argsort(kl,kind='stable');orr=np.argsort(kr,kind='stable');ksl=kl[ol];ksr=kr[orr];common=np.intersect1d(ksl,ksr);li0=np.searchsorted(ksl,common,'left');li1=np.searchsorted(ksl,common,'right');ri0=np.searchsorted(ksr,common,'left');ri1=np.searchsorted(ksr,common,'right');na=(li1-li0).astype(np.int64);nb=(ri1-ri0).astype(np.int64);counts=na*nb;tot=int(counts.sum());grp=np.repeat(np.arange(len(common)),counts);starts=np.cumsum(counts)-counts;pos=np.arange(tot,dtype=np.int64)-np.repeat(starts,counts);nbg=nb[grp];ai=ol[li0[grp]+pos//nbg];bi=orr[ri0[grp]+pos%nbg];D=np.hstack([D13[ai],D14[bi]]).astype(np.uint8);wt=(W13[ai].astype(np.int16)+W14[bi].astype(np.int16)).astype(np.uint8);return D,wt
# hitting pass test full rank9 all 7^9-1, chunked; early reject on first chunk with bad survivors
CH=1000000;TMIN=1;TMAX=7**rank
def hit_ok(Km):
 Kf=np.asarray(Km,dtype=np.float32)%7
 for st in range(TMIN,TMAX,CH):
  en=min(st+CH,TMAX);idx=np.arange(st,en,dtype=np.int64);co=np.empty((en-st,rank),dtype=np.int8);tmp=idx.copy()
  for k in range(rank-1,-1,-1):co[:,k]=tmp%7;tmp//=7
  cof=co.astype(np.float32)
  for a,b in ((0,7),(7,14),(14,21),(21,27)):
   V=cof@Kf[:,a:b];V=np.rint(V).astype(np.int32)%7;keep=~np.any((V==3)|(V==4),axis=1);cof=cof[keep];
   if len(cof)==0:break
  if len(cof)>0:return False
 return True
def full_eval(Km):
 t=time.time();ok=hit_ok(Km);out={'hit_pass':ok}
 if ok:
  Dm,wtm=buildD27(Km);stc=stats(Dm,wtm,27);out.update({k:stc[k] for k in ['D','Rphi','R2','RJ','Rfull']})
 out['seconds']=round(time.time()-t,2);return out
# base hit full timing
t=time.time();okb=hit_ok(K);print('base hit_ok',okb,'sec',round(time.time()-t,2),flush=True)
rng=np.random.default_rng(83);res={'rowGL':[],'sign':[],'perm':[],'scaling_nonpm1':[],'replace_n6':[],'replace_n21':[],'shears':[]}
# rowGL1, sign1
while True:
 A=rng.integers(0,7,size=(9,9));rr=rref(A)
 if len(rr[1])==9:break
Km=(A@K)%7;ev=full_eval(Km);ev['trial']=0;ev['A']=A.tolist();res['rowGL'].append(ev);print('rowGL',{k:ev.get(k) for k in ['D','Rphi','R2','Rfull','hit_pass','seconds']},flush=True)
eps=[int(x) for x in rng.choice([1,6],size=27)];Km=(K*np.array(eps))%7;ev=full_eval(Km);ev['trial']=0;ev['eps']=eps;res['sign'].append(ev);print('sign',{k:ev.get(k) for k in ['D','Rphi','R2','hit_pass','seconds']},flush=True)
# perm order-only 2
for it in range(2):
 perm=rng.permutation(27);st=stats(Dbase[:,perm],wtbase,27);ev={k:st[k] for k in ['D','Rphi','R2','RJ','Rfull']};ev['trial']=it;res['perm'].append(ev);print('perm',it,round(ev['Rphi'],9),flush=True)
# non pm1 scaling 4
for it in range(4):
 j=int(rng.integers(27));a=int(rng.choice([2,3,4,5]));Km=K.copy();Km[:,j]=Km[:,j]*a%7;ev=full_eval(Km);ev.update({'trial':it,'col':j,'a':a});res['scaling_nonpm1'].append(ev);print('scale',it,j,a,'pass',ev['hit_pass'],flush=True)
# structural loops with time cap
tstruct=time.time()
for group,cols,count in [('replace_n6',list(range(21,27)),6),('replace_n21',list(range(21)),6)]:
 for it in range(count):
  if time.time()-tstruct>90:break
  j=int(rng.choice(cols));v=rng.integers(0,7,size=rank);Km=K.copy();Km[:,j]=v;ev=full_eval(Km);ev.update({'trial':it,'col':j,'v':v.tolist()});res[group].append(ev);print(group,it,'col',j,'pass',ev['hit_pass'],ev.get('Rphi'),ev.get('R2'),'sec',ev['seconds'],flush=True)
for it in range(8):
 if time.time()-tstruct>90:break
 j=int(rng.integers(27));k=int(rng.integers(27));
 while k==j:k=int(rng.integers(27))
 c=int(rng.integers(1,7));Km=K.copy();Km[:,j]=(Km[:,j]+c*Km[:,k])%7;ev=full_eval(Km);ev.update({'trial':it,'dst':j,'src':k,'c':c});res['shears'].append(ev);print('shear',it,j,k,c,'pass',ev['hit_pass'],ev.get('Rphi'),ev.get('R2'),'sec',ev['seconds'],flush=True)
print('struct elapsed',round(time.time()-tstruct,2),flush=True)
summary={}
for k,v in res.items():
 if k=='perm':summary[k]={'trials':len(v),'best_Rphi':min([x['Rphi'] for x in v],default=None),'min_R2':min([x['R2'] for x in v],default=None)};continue
 valid=[x for x in v if x.get('hit_pass')];lower=[x for x in valid if x.get('Rphi',9)<base['Rphi']-1e-10]
 summary[k]={'trials':len(v),'hit_pass':len(valid),'hit_fail':len(v)-len(valid),'lower_Rphi':len(lower),'best_Rphi':min([x['Rphi'] for x in valid],default=None),'min_R2':min([x['R2'] for x in valid],default=None)}
print('summary',summary,flush=True)
out={'K':K.tolist(),'pivots':piv,'free_cols':free,'rref_degrees':rank*(n-rank),'parts':parts,'sign_stab':stab,'sign_orbit':(1<<27)//stab,'base':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in base.items()},'margin':margin,'Iq':Iq,'Iq_ratio':Iq/base['Rphi'],'probes':res,'summary':summary,'base_hit_ok':okb}
with open(os.path.join(OUT,'01_n27_gauge.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
