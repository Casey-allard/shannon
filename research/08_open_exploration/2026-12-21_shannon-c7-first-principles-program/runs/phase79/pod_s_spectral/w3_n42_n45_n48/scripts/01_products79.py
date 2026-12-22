#!/usr/bin/env python3
"""Phase 79: verify n21 D7721, construct n24,n27 direct; n42,n45,n48 additive products + additive minima."""
import importlib.util,itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'));path=os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py');spec=importlib.util.spec_from_file_location('n21lib',path);lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
P=7;U=lib.U1;LN=lib.LN1U;ln7=math.log(7)
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64)
rec=lib.evaluate(K21,use_cache=False);print('n21',{k:rec[k] for k in ['D','Z','E_a','target','C_full','R_phi','R2','R_J','R_full','hit_bad','pivots']},flush=True)
D21,wt21=lib.buildD(rec['K'])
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
def smallD(rows,n):
 R=np.array(rows,dtype=np.int64);Dall=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int8);m=np.all((Dall@R.T)%7==0,axis=1);D=Dall[m];wt=np.sum(D!=0,axis=1).astype(np.int8);return D,wt
# L3
DL,wtL=smallD([[1,2,3]],3);stL=stats(DL,wtL,3);print('L',{k:stL[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},flush=True)
# F n6
DF,wtF=smallD(K6,6);stF=stats(DF,wtF,6);print('F',{k:stF[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},'hit_bad',int(np.sum(~np.any((np.array([a for a in itertools.product(range(7),repeat=2) if any(a)])@K6)%7==3,axis=1))) if False else 'n/a',flush=True)
# n24 direct product D21 x DL
D24=np.hstack([np.repeat(D21,len(DL),axis=0),np.tile(DL,(len(D21),1))]).astype(np.int8);wt24=(wt21[:,None].astype(int)+wtL[None,:].astype(int)).reshape(-1).astype(np.int8)
t0=time.time();st24=stats(D24,wt24,24);print('n24 direct D',len(D24),'sec',round(time.time()-t0,2),{k:st24[k] for k in ['Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},flush=True)
print('n24 addcheck',st24['Rphi']-(rec['R_phi']+stL['Rphi']),st24['R2']-(rec['R2']+stL['R2']),flush=True)
# n27 direct product D21 x DF
D27=np.hstack([np.repeat(D21,len(DF),axis=0),np.tile(DF,(len(D21),1))]).astype(np.int8);wt27=(wt21[:,None].astype(int)+wtF[None,:].astype(int)).reshape(-1).astype(np.int8)
t1=time.time();st27=stats(D27,wt27,27);print('n27 direct D',len(D27),'sec',round(time.time()-t1,2),{k:st27[k] for k in ['Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},flush=True)
print('n27 addcheck',st27['Rphi']-(rec['R_phi']+stF['Rphi']),st27['R2']-(rec['R2']+stF['R2']),flush=True)
# construct matrices and rank/canonical pivots via n21_lib.rref_mod7 (works any nr if rank=nr)
K24=np.vstack([np.hstack([K21,np.zeros((7,3),dtype=np.int64)]),np.array([[0]*21+[1,2,3]],dtype=np.int64)])
K27=np.vstack([np.hstack([K21,np.zeros((7,6),dtype=np.int64)]),np.hstack([np.zeros((2,21),dtype=np.int64),K6])])
for name,KK in [('K24',K24),('K27',K27)]:
 rr=lib.rref_mod7(KK);print(name,'shape',KK.shape,'rank',rr[0].shape[0] if rr else None,'pivots',rr[1] if rr else None,flush=True)
# additive products
def addprod(parts):
 n=sum(p['n'] for p in parts);rank=sum(p['rank'] for p in parts);D=1
 for p in parts:D*=p['D']
 Rphi=sum(p['Rphi'] for p in parts);R2=sum(p['R2'] for p in parts);RJ=sum(p['RJ'] for p in parts);Rfull=sum(p['Rfull'] for p in parts);Ea=sum(p['Ea'] for p in parts);target=sum(p['target'] for p in parts);Cfull=1
 for p in parts:Cfull*=p['Cfull']
 return {'n':n,'rank':rank,'D':D,'Rphi':Rphi,'R2':R2,'RJ':RJ,'Rfull':Rfull,'Ea':Ea,'target':target,'Cfull':Cfull,'gap':Rphi-R2,'per_symbol':Rphi/n,'EC':np.concatenate([p['EC'] for p in parts]).tolist(),'Elog':np.concatenate([p['Elog'] for p in parts]).tolist(),'Ephi':np.concatenate([p['Ephi'] for p in parts]).tolist(),'h':np.concatenate([p['h'] for p in parts]).tolist()}
N={'n':21,'rank':7,'D':len(D21),'Rphi':rec['R_phi'],'R2':rec['R2'],'RJ':rec['R_J'],'Rfull':rec['R_full'],'Ea':rec['E_a'],'target':rec['target'],'Cfull':rec['C_full'],'EC':np.array(stats(D21,wt21,21)['EC']),'Elog':np.array(stats(D21,wt21,21)['Elog']),'Ephi':np.array(stats(D21,wt21,21)['Ephi']),'h':np.array(stats(D21,wt21,21)['h'])}
# avoid repeated stats; build N from direct values
exN=stats(D21,wt21,21)
for k in ['EC','Elog','Ephi','h']:N[k]=exN[k]
L={'n':3,'rank':1,'D':3,'Rphi':stL['Rphi'],'R2':stL['R2'],'RJ':stL['RJ'],'Rfull':stL['Rfull'],'Ea':stL['Ea'],'target':stL['target'],'Cfull':stL['Cfull'],'EC':stL['EC'],'Elog':stL['Elog'],'Ephi':stL['Ephi'],'h':stL['h']}
F={'n':6,'rank':2,'D':len(DF),'Rphi':stF['Rphi'],'R2':stF['R2'],'RJ':stF['RJ'],'Rfull':stF['Rfull'],'Ea':stF['Ea'],'target':stF['target'],'Cfull':stF['Cfull'],'EC':stF['EC'],'Elog':stF['Elog'],'Ephi':stF['Ephi'],'h':stF['h']}
M24=addprod([N,L]);M27=addprod([N,F]);M42=addprod([N,N]);M45=addprod([M24,N]);M48=addprod([N,M27]);M45b=addprod([N,N,L]);M48b=addprod([N,N,F]);print('add products constructed',M42['Rphi'],M45['Rphi'],M48['Rphi'],flush=True)
# compare direct n27 arrays with additive M27
print('M27 vs direct Rphi',M27['Rphi']-st27['Rphi'],'M24 vs direct',M24['Rphi']-st24['Rphi'])
# b* margin helper
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515]
def margin(st,n):
 sumln=-float(np.sum(st['Elog']));return float(beta[0]*n+beta[1]*sumln+beta[2]*float(st['EC'].sum())+beta[3]*float(st['EC2'].sum())-st['target'])
# note addprod doesn't carry EC2 but margins additive using components known; compute N margin from exN
mN=float(beta[0]*21+beta[1]*(-exN['Elog'].sum())+beta[2]*exN['EC'].sum()+beta[3]*exN['EC2'].sum()-exN['target']);mL=0.15248512629195493;mF=0.296565517517303
# verify L margin directly
mLen=float(beta[0]*3+beta[1]*(-stL['Elog'].sum())+beta[2]*stL['EC'].sum()+beta[3]*stL['EC2'].sum()-stL['target']);mFen=float(beta[0]*6+beta[1]*(-stF['Elog'].sum())+beta[2]*stF['EC'].sum()+beta[3]*stF['EC2'].sum()-stF['target'])
print('margins N,L,F',mN,mLen,mFen,flush=True)
# Iq: for n21 rank7 (n-r)ln7-lnZ-target; L: (3-1)ln7-lnZ-target; F:(6-2)ln7-lnZ-target
IqN=(21-7)*ln7-math.log(rec['Z'])-rec['target'];IqL=(3-1)*ln7-math.log(stL['Z'])-stL['target'];IqF=(6-2)*ln7-math.log(stF['Z'])-stF['target']
# DP prior additive minima using known factors excluding new M(D7721)
factors=[('N18',18,.8201487036600299),('B15',15,.6874849560509868),('A12',12,.5590882802896164),('C9',9,.429682791149131),('F6',6,.2968474043413578),('L3',3,.1524906629536505),('Mold21',21,.9606797317418057)]
def bestcombo(target,fs):
 INF=1e9;dp=[INF]*(target+1);choice=[None]*(target+1);dp[0]=0
 for l,v in fs:
  for t in range(l,target+1):
   if dp[t-l]+v<dp[t]-1e-15:dp[t]=dp[t-l]+v;choice[t]=(l,v)
 # reconstruct not trivial with unbounded reuse; do BFS simple
 return dp[target]
def mincombo(target,fs):
 # unbounded integer combos by recursion lengths small
 best=(1e9,None)
 def rec(rem,start,val,names):
  nonlocal best
  if rem==0:
   if val<best[0]:best=(val,names[:])
   return
  for i in range(start,len(fs)):
   nm,l,v=fs[i]
   if l<=rem:rec(rem-l,i,val+v,names+[nm])
 rec(target,0,0,[]);return best
prior={}
for t in [42,45,48]:
 best=mincombo(t,factors);bestwith=mincombo(t,factors+[('Mnew21',21,.9468978101681191)]);prior[t]={'without_newM':best,'with_newM':bestwith};print('mincombo',t,prior[t],flush=True)
# prev known special min from task
out={'n21':{k:rec[k] for k in ['D','Z','E_a','target','C_full','R_phi','R2','R_J','R_full','hit_bad','pivots']},'n21_extra':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in exN.items()},'L':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in stL.items()},'F':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in stF.items()},'n24_direct':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in st24.items()},'n27_direct':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in st27.items()},'K24_pivots':list(lib.rref_mod7(K24)[1]) if lib.rref_mod7(K24) else None,'K27_pivots':list(lib.rref_mod7(K27)[1]) if lib.rref_mod7(K27) else None,'products':{'n42':M42,'n45':M45,'n48':M48,'n27_additive':M27,'n24_additive':M24,'n48_blocks':M48b},'margins':{'N':mN,'L':mLen,'F':mFen,'n42':2*mN,'n45':mN+mLen+mN,'n48':2*mN+mFen},'Iq':{'N':IqN,'L':IqL,'F':IqF,'n42':2*IqN,'n45':2*IqN+IqL,'n48':2*IqN+IqF},'prior_minima':prior}
with open(os.path.join(OUT,'01_products79.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
