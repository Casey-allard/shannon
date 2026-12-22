#!/usr/bin/env python3
"""Phase 82: n24 D23163 gauge equivalence invariants + rowGL/sign/perm/scaling/single-column replacement/shear probes full kernel."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'));path=os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py');import importlib.util
spec=importlib.util.spec_from_file_location('n21lib',path);lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
U=lib.U1;LN=lib.LN1U;P=7;n=24;rank=8
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K=np.vstack([np.hstack([K21,np.zeros((7,3),dtype=np.int64)]),np.array([[0]*21+[1,2,3]],dtype=np.int64)])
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
# factor D24 direct product
rec21=lib.evaluate(K21,use_cache=False);D21,wt21=lib.buildD(rec21['K']);D3all=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int8);DL=D3all[np.all((D3all@np.array([[1,2,3]],dtype=np.int64).T)%7==0,axis=1)];wtL=np.sum(DL!=0,axis=1).astype(np.uint8)
Dbase=np.hstack([np.repeat(D21,len(DL),axis=0),np.tile(DL,(len(D21),1))]).astype(np.uint8);wtbase=(wt21[:,None].astype(np.int16)+wtL[None,:].astype(np.int16)).reshape(-1).astype(np.uint8)
def stats(D,wt,n):
 w=U**wt.astype(float);Z=float(w.sum());r=w/Z;Ea=float(np.sum(r*wt));target=Ea*LN;Cfull=float(np.sum(r*r));Dc=np.ascontiguousarray(D);idx=np.argsort(Dc.view(np.dtype((np.void,n))).ravel(),kind='stable');Ds=Dc[idx];wk=r[idx];EC=np.zeros(n);EC2=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC[i]=float(np.sum(gm*C));EC2[i]=float(np.sum(gm*C*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*lib.phi_fast(C)));prev=ch
 return {'D':len(D),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'EC2':EC2,'Elog':Eneg,'Ephi':Ephi,'Rphi':float(Ephi.sum()-target),'R2':float(Eneg.sum()-target),'RJ':float(-np.sum(np.log(EC))-target),'Rfull':float(-math.log(Cfull)-target)}
t0=time.time();base=stats(Dbase,wtbase,24);print('base',{k:base[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},'sec',round(time.time()-t0,2),flush=True)
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515];margin=float(beta[0]*24+beta[1]*(-base['Elog'].sum())+beta[2]*base['EC'].sum()+beta[3]*base['EC2'].sum()-base['target']);Iq=(24-8)*math.log(7)-math.log(base['Z'])-base['target'];print('margin',margin,'Iq',Iq,'ratio',Iq/base['Rphi'],flush=True)
# generic MITM / hit
D12=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int8);W12=(D12!=0).sum(axis=1).astype(np.int8);D12f=D12.astype(np.float32);POW8=(7**np.arange(7,-1,-1)).astype(np.int32)
def buildD24(Km):
 Kf=np.asarray(Km,dtype=np.float32)%7;sl=np.rint(D12f@Kf[:,:12].T).astype(np.int32)%7;kl=(sl*POW8).sum(axis=1);sr=np.rint(D12f@Kf[:,12:].T).astype(np.int32)%7;kr=((7-sr)%7*POW8).sum(axis=1);ol=np.argsort(kl,kind='stable');orr=np.argsort(kr,kind='stable');ksl=kl[ol];ksr=kr[orr];common=np.intersect1d(ksl,ksr);li0=np.searchsorted(ksl,common,'left');li1=np.searchsorted(ksl,common,'right');ri0=np.searchsorted(ksr,common,'left');ri1=np.searchsorted(ksr,common,'right');na=(li1-li0).astype(np.int64);nb=(ri1-ri0).astype(np.int64);counts=na*nb;tot=int(counts.sum());grp=np.repeat(np.arange(len(common)),counts);starts=np.cumsum(counts)-counts;pos=np.arange(tot,dtype=np.int64)-np.repeat(starts,counts);nbg=nb[grp];ai=ol[li0[grp]+pos//nbg];bi=orr[ri0[grp]+pos%nbg];D=np.hstack([D12[ai],D12[bi]]).astype(np.uint8);wt=(W12[ai].astype(np.int16)+W12[bi].astype(np.int16)).astype(np.uint8);return D,wt
idxall=np.arange(1,7**rank,dtype=np.int64);CO=np.empty((len(idxall),rank),dtype=np.int8);tmp=idxall.copy()
for k in range(rank-1,-1,-1):CO[:,k]=tmp%7;tmp//=7
COF=CO.astype(np.float32)
def hit24(Km,chunks=((0,6),(6,12),(12,18),(18,24))):
 Kf=np.asarray(Km,dtype=np.float32)%7;idx=None
 for a,b in chunks:
  V=(COF if idx is None else COF[idx])@Kf[:,a:b];V=np.rint(V).astype(np.int32)%7;keep=~np.any((V==3)|(V==4),axis=1);idx=np.flatnonzero(keep) if idx is None else idx[keep]
  if len(idx)==0:return 0
 return int(len(idx))
def full_eval(Km):
 bad=hit24(Km);out={'hitting_bad':bad}
 if bad!=0:return out
 Dm,wtm=buildD24(Km);st=stats(Dm,wtm,24);out.update({k:st[k] for k in ['D','Rphi','R2','RJ','Rfull']});return out
rng=np.random.default_rng(82);res={'rowGL':[],'sign':[],'perm':[],'scaling_nonpm1':[],'replace_line':[],'replace_n21':[],'shears':[]}
# row GL random invertible
t=time.time()
for it in range(3):
 while True:
  A=rng.integers(0,7,size=(8,8));rr=rref(A)
  if len(rr[1])==8:break
 Km=(A@K)%7;ev=full_eval(Km);ev.update({'trial':it,'A':A.tolist()});res['rowGL'].append(ev);print('rowGL',it,{k:ev[k] for k in ['D','Rphi','R2','RJ','Rfull']},flush=True)
# sign gauge
for it in range(2):
 eps=[int(x) for x in rng.choice([1,6],size=24)];Km=(K*np.array(eps))%7;ev=full_eval(Km);ev.update({'trial':it,'eps':eps});res['sign'].append(ev);print('sign',it,{k:ev[k] for k in ['D','Rphi','R2','Rfull']},flush=True)
# column permutation order
for it in range(2):
 perm=rng.permutation(24);st=stats(Dbase[:,perm],wtbase,24);ev={k:st[k] for k in ['D','Rphi','R2','RJ','Rfull']};ev.update({'trial':it,'perm':perm.tolist()});res['perm'].append(ev);print('perm',it,round(ev['Rphi'],9),flush=True)
# non-pm1 single column scalings
for it in range(4):
 j=int(rng.integers(24));a=int(rng.choice([2,3,4,5]));Km=K.copy();Km[:,j]=(Km[:,j]*a)%7;ev=full_eval(Km);ev.update({'trial':it,'col':j,'a':a});res['scaling_nonpm1'].append(ev);print('scale',it,j,a,'bad',ev['hitting_bad'],ev.get('Rphi'),flush=True)
# random single-column replacements line block, n21 block, shears
for group,cols,count in [('replace_line',[21,22,23],10),('replace_n21',list(range(21)),10)]:
 for it in range(count):
  j=int(rng.choice(cols));v=rng.integers(0,7,size=8);Km=K.copy();Km[:,j]=v;ev=full_eval(Km);ev.update({'trial':it,'col':j,'v':v.tolist()});res[group].append(ev);print(group,it,'col',j,'bad',ev['hitting_bad'],ev.get('Rphi'),flush=True)
for it in range(10):
 j=int(rng.integers(24));k=int(rng.integers(24));
 while k==j:k=int(rng.integers(24))
 c=int(rng.integers(1,7));Km=K.copy();Km[:,j]=(Km[:,j]+c*Km[:,k])%7;ev=full_eval(Km);ev.update({'trial':it,'dst':j,'src':k,'c':c});res['shears'].append(ev);print('shear',it,j,k,c,'bad',ev['hitting_bad'],ev.get('Rphi'),flush=True)
print('elapsed',round(time.time()-t,2),flush=True)
# summarize valid/hit rates and lower checks
summary={}
for k,v in res.items():
 valid=[x for x in v if x.get('hitting_bad')==0];lower=[x for x in valid if x.get('Rphi',9)<base['Rphi']-1e-10]
 summary[k]={'trials':len(v),'valid':len(valid),'invalid':len(v)-len(valid),'lower_Rphi':len(lower),'best_Rphi':min([x['Rphi'] for x in valid],default=None),'min_R2':min([x['R2'] for x in valid],default=None)}
print('summary',summary,flush=True)
out={'pivots':piv,'free_cols':free,'rref_degrees':128,'base':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in base.items()},'margin':margin,'Iq':Iq,'Iq_ratio':Iq/base['Rphi'],'probes':res,'summary':summary}
with open(os.path.join(OUT,'01_gauge.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
