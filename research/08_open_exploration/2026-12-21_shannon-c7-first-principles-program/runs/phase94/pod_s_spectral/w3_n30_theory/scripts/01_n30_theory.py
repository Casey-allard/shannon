#!/usr/bin/env python3
"""Phase 94: CURRENT n30=n21 D7721⊕n9 Kopt D47 invariants + block-preserving structural probes."""
import importlib.util,itertools,json,math,os,time,hashlib,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True);ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
spec=importlib.util.spec_from_file_location('n21lib',os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py'));lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
U=lib.U1;LN=lib.LN1U;P=7;n=30;rank=10
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K9=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)
K=np.vstack([np.hstack([K21,np.zeros((7,9),dtype=np.int64)]),np.hstack([np.zeros((3,21),dtype=np.int64),K9])])
# factors direct
rec21=lib.evaluate(K21,use_cache=False);D21,wt21=lib.buildD(rec21['K']);D9,wt9=lib.buildD(K9) if hasattr(lib,'buildD') and False else (None,None)
# build D9 by enumerate (3^9)
Dall=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int8);D9=Dall[np.all((Dall@K9.T)%7==0,axis=1)];wt9=np.sum(D9!=0,axis=1).astype(np.uint8)
Dbase=np.hstack([np.repeat(D21,len(D9),axis=0),np.tile(D9,(len(D21),1))]).astype(np.uint8);wtbase=(wt21[:,None].astype(np.int16)+wt9[None,:].astype(np.int16)).reshape(-1).astype(np.uint8)
print('D21',D21.shape,'D9',D9.shape,'D30',Dbase.shape,flush=True)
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
R,piv=rref(K);free=[c for c in range(n) if c not in piv];print('piv',piv,'free',free,flush=True)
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
for k in [3,6,9,12,15,18,21,24,27]:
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
print('sign stab',stab,'orbit',(1<<30)//stab,flush=True)
def stats(D,wt,n,phi=True):
 w=U**wt.astype(float);Z=float(w.sum());r=w/Z;Ea=float(np.sum(r*wt));target=Ea*LN;Cfull=float(np.sum(r*r));Dc=np.ascontiguousarray(D);idx=np.argsort(Dc.view(np.dtype((np.void,n))).ravel(),kind='stable');Ds=Dc[idx];wk=r[idx];EC=np.zeros(n);EC2=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC[i]=float(np.sum(gm*C));EC2[i]=float(np.sum(gm*C*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*lib.phi_fast(C)));prev=ch
 return {'D':len(D),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'EC2':EC2,'Elog':Eneg,'Ephi':Ephi,'Rphi':float(Ephi.sum()-target),'R2':float(Eneg.sum()-target),'RJ':float(-np.sum(np.log(EC))-target),'Rfull':float(-math.log(Cfull)-target)}
st21=stats(D21,wt21,21);st9=stats(D9,wt9,9);t0=time.time();base=stats(Dbase,wtbase,30);print('base sec',round(time.time()-t0,2),{k:base[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},flush=True)
m21=.8947814065939035;m9=.40191109731368946;margin=m21+m9;Iq=20.770826894880322+9.00136588136487
hist={str(a):int(np.sum(wtbase==a)) for a in sorted(set(wtbase.tolist()))};digest=hashlib.sha256(np.sort(Dbase.view(np.dtype((np.void,30))).ravel()).tobytes()).hexdigest()[:32];cs=[]
for j in range(30):cs.append(tuple(sorted((int(np.sum(Dbase[:,j]==1)),int(np.sum(Dbase[:,j]==6))))))
print('hist',hist,'digest',digest,'margin',margin,'Iq',Iq,'ratio',Iq/base['Rphi'],'gap',base['Rphi']-base['R2'],flush=True)
# order perms30 using Dbase
rng=np.random.default_rng(94);permres=[]
for it in range(30):
 perm=rng.permutation(30).tolist();st=stats(Dbase[:,perm],wtbase,30);permres.append({'perm':perm,'Rphi':st['Rphi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull']})
print('perms min',min(x['Rphi'] for x in permres),flush=True)
# factor evaluators for block-preserving edits
def hit9(Km):
 Kf=np.asarray(Km,dtype=np.float32)%7;CO=np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int8);CO=CO[np.any(CO!=0,axis=1)];V=np.rint(CO.astype(np.float32)@Kf).astype(np.int32)%7;return int(np.sum(~np.any((V==3)|(V==4),axis=1)))
def stats9(Km):
 Dm=Dall[np.all((Dall@Km.T)%7==0,axis=1)];wtm=np.sum(Dm!=0,axis=1).astype(np.uint8);return stats(Dm,wtm,9)
def hit21(Km):return len(__import__('numpy').flatnonzero(np.ones(1))) if False else None
# use n21_lib hitting/buildD/stats for n21 edits
def eval21(Km):
 rr=lib.rref_mod7(Km)
 if rr is None:return None
 bad=lib.hitting_bad(rr[0])
 if bad!=0:return {'hitting_bad':bad,'rank':7}
 Dm,wtm=lib.buildD(rr[0]);from importlib import util
 # generic stats21 with lib phi via local function
 st=stats(Dm,wtm,21);return {'hitting_bad':0,'rank':7,'D':st['D'],'Rphi':st['Rphi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull']}
res={'rowGL_direct':[],'sign_direct':[],'perm_random':permres,'scale_sample':[],'replace9':[],'replace18':[],'replace2_9':[],'replace2_21':[],'shears9':[],'shears21':[]}
# rowGL/sign direct D gauge: rowGL same D, sign flips D coords, stats unchanged exact
res['rowGL_direct'].append({'method':'rowGL same rowspace/D exact; full product D362887 rebound','Rphi':st21['Rphi']+st9['Rphi'],'R2':st21['R2']+st9['R2'],'RJ':st21['RJ']+st9['RJ'],'Rfull':st21['Rfull']+st9['Rfull']})
# sign flip D9 columns by random eps and/or D21; stats same; demonstrate sign-flipped D9 factor stats
eps=[int(x) for x in rng.choice([1,6],size=9)];D9s=D9.copy();D9s[:, :]=np.where(np.array(eps,dtype=np.uint8)[None,:]==6,(7-D9)%7,D9);sts=stats(D9s,wt9,9);res['sign_direct'].append({'method':'sign±1 exact gauge; D9 sign-flipped stats','Rphi':st21['Rphi']+sts['Rphi'],'R2':st21['R2']+sts['R2'],'RJ':st21['RJ']+sts['RJ'],'Rfull':st21['Rfull']+sts['Rfull']})
# n9 block edits (K9 cols) single replacements60, double30, shears60; evaluate product M+n9'
for it in range(60):
 j=int(rng.integers(9));v=rng.integers(0,7,size=3);Km=K9.copy();Km[:,j]=v;bad=hit9(Km)
 if bad==0:
  st=stats9(Km);res['replace9'].append({'hit':0,'trial':it,'col':j,'D9':st['D'],'Rphi':st21['Rphi']+st['Rphi'],'R2':st21['R2']+st['R2'],'RJ':st21['RJ']+st['RJ'],'Rfull':st21['Rfull']+st['Rfull']})
for it in range(30):
 js=sorted(rng.choice(9,2,replace=False).tolist());Km=K9.copy()
 for j in js:Km[:,j]=rng.integers(0,7,size=3)
 if hit9(Km)==0:
  st=stats9(Km);res['replace2_9'].append({'hit':0,'trial':it,'cols':js,'D9':st['D'],'Rphi':st21['Rphi']+st['Rphi'],'R2':st21['R2']+st['R2'],'RJ':st21['RJ']+st['RJ'],'Rfull':st21['Rfull']+st['Rfull']})
for it in range(60):
 j=int(rng.integers(9));k=int(rng.integers(9))
 while k==j:k=int(rng.integers(9))
 c=int(rng.integers(1,7));Km=K9.copy();Km[:,j]=(Km[:,j]+c*Km[:,k])%7
 if hit9(Km)==0:
  st=stats9(Km);res['shears9'].append({'hit':0,'trial':it,'dst':j,'src':k,'c':c,'D9':st['D'],'Rphi':st21['Rphi']+st['Rphi'],'R2':st21['R2']+st['R2'],'RJ':st21['RJ']+st['RJ'],'Rfull':st21['Rfull']+st['Rfull']})
print('n9 block done valid',len(res['replace9']),len(res['replace2_9']),len(res['shears9']),flush=True)
# n21 block edits single10, double3, shears8; evaluate product n21'+K9
for it in range(10):
 j=int(rng.integers(21));Km=K21.copy();Km[:,j]=rng.integers(0,7,size=7);ev=eval21(Km);ev.update({'trial':it,'col':j})
 if ev and ev.get('hitting_bad')==0:
  ev.update({'Rphi':ev['Rphi']+st9['Rphi'],'R2':ev['R2']+st9['R2'],'RJ':ev['RJ']+st9['RJ'],'Rfull':ev['Rfull']+st9['Rfull']});res['replace18'].append(ev)
 else:
  if ev:ev.update({'Rphi':None});res['replace18'].append(ev)
for it in range(3):
 js=sorted(rng.choice(21,2,replace=False).tolist());Km=K21.copy()
 for j in js:Km[:,j]=rng.integers(0,7,size=7)
 ev=eval21(Km);ev.update({'trial':it,'cols':js})
 if ev and ev.get('hitting_bad')==0:
  ev.update({'Rphi':ev['Rphi']+st9['Rphi'],'R2':ev['R2']+st9['R2'],'RJ':ev['RJ']+st9['RJ'],'Rfull':ev['Rfull']+st9['Rfull']});res['replace2_21'].append(ev)
for it in range(8):
 j=int(rng.integers(21));k=int(rng.integers(21))
 while k==j:k=int(rng.integers(21))
 c=int(rng.integers(1,7));Km=K21.copy();Km[:,j]=(Km[:,j]+c*Km[:,k])%7;ev=eval21(Km);ev.update({'trial':it,'dst':j,'src':k,'c':c})
 if ev and ev.get('hitting_bad')==0:
  ev.update({'Rphi':ev['Rphi']+st9['Rphi'],'R2':ev['R2']+st9['R2'],'RJ':ev['RJ']+st9['RJ'],'Rfull':ev['Rfull']+st9['Rfull']});res['shears21'].append(ev)
print('n21 block done replace valid',sum(1 for x in res['replace18'] if x.get('hitting_bad')==0),'shears valid',len(res['shears21']),flush=True)
summary={}
for k,v in res.items():
 if k=='perm_random':summary[k]={'trials':len(v),'best_Rphi':min(x['Rphi'] for x in v),'min_R2':min(x['R2'] for x in v),'lower':sum(x['Rphi']<base['Rphi']-1e-10 for x in v)};continue
 valid=[x for x in v if (x.get('hitting_bad')==0 or x.get('hit')==0)];lower=[x for x in valid if x.get('Rphi',9)<base['Rphi']-1e-10]
 summary[k]={'trials':len(v),'valid':len(valid),'invalid':len(v)-len(valid),'lower_Rphi':len(lower),'best_Rphi':min([x['Rphi'] for x in valid if x['Rphi'] is not None],default=None),'min_R2':min([x['R2'] for x in valid if x.get('R2') is not None],default=None),'D_range':[min([x.get('D',x.get('D9',0)) for x in valid if x.get('D') is not None],default=None),max([x.get('D',x.get('D9',0)) for x in valid if x.get('D') is not None],default=None)] if valid else [None,None]}
print('summary',summary,flush=True)
out={'K':K.tolist(),'pivots':piv,'free_cols':free,'rref_degrees':200,'parts':parts,'sign_stab':stab,'sign_orbit':(1<<30)//stab,'weight_hist':hist,'digest':digest,'col_signature_sorted':sorted(cs),'base':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in base.items()},'st21':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in st21.items()},'st9':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in st9.items()},'margin':margin,'Iq':Iq,'Iq_ratio':Iq/base['Rphi'],'probes':res,'summary':summary,'comparison':{'old_n30_B2':1.3749699121019736,'new_improvement':1.3749699121019736-(st21['Rphi']+st9['Rphi']),'alternatives':{'n27new+L3':1.2391139908767395+.15249066295365005,'n18+n12':.8201487036600299+.5590882802896155,'n24+L3':1.0993884731217713+.15249066295365005,'n21+n6+L3':.9468978101681191+.296847404341358+.15249066295365005,'B2_old':1.3749699121019736}},'propagation':{'n51_current':2.312760907553,'periodic_30plus21k':'each lowers Δ','n57_candidate_threshold':.0236965118743,'other_records_without_n30':'unaffected'}}
with open(os.path.join(OUT,'01_n30_theory.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
