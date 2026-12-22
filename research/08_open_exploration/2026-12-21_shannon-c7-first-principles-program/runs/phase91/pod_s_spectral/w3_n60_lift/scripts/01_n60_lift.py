#!/usr/bin/env python3
"""Phase 91: verify additive n60=n21^2⊕n18new D2069; direct n39=n21⊕n18 D15,974,749 additivity check."""
import importlib.util,itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True);ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
spec=importlib.util.spec_from_file_location('n21lib',os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py'));lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
spec18=importlib.util.spec_from_file_location('n18lib',os.path.join(ROOT,'runs/phase69/pod_e_entropy/members/c7-e-w2/scripts/n18_lib.py'));lib18=importlib.util.module_from_spec(spec18);spec18.loader.exec_module(lib18)
U=lib.U1;LN=lib.LN1U;P=7;ln7=math.log(7)
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K18=np.array(json.load(open(os.path.join(ROOT,'runs/phase79/pod_s_spectral/w2_n36_n39/outputs/01_lifts.json')))['factors']['n18new']['K_rows'],dtype=np.int64)
def stats(D,wt,n):
 w=U**wt.astype(float);Z=float(w.sum());r=w/Z;Ea=float(np.sum(r*wt));target=Ea*LN;Cfull=float(np.sum(r*r));Dc=np.ascontiguousarray(D);idx=np.argsort(Dc.view(np.dtype((np.void,n))).ravel(),kind='stable');Ds=Dc[idx];wk=r[idx];EC=np.zeros(n);EC2=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC[i]=float(np.sum(gm*C));EC2[i]=float(np.sum(gm*C*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*lib.phi_fast(C)));prev=ch
 return {'D':len(D),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'EC2':EC2,'Elog':Eneg,'Ephi':Ephi,'Rphi':float(Ephi.sum()-target),'R2':float(Eneg.sum()-target),'RJ':float(-np.sum(np.log(EC))-target),'Rfull':float(-math.log(Cfull)-target)}
rec21=lib.evaluate(K21,use_cache=False);D21,wt21=lib.buildD(rec21['K']);st21=stats(D21,wt21,21)
rec18=lib18.evaluate(K18,use_cache=False);D18,wt18=lib18.buildD(rec18['K']);st18=stats(D18,wt18,18)
print('n21',{k:st21[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},'hit',rec21['hit_bad'],flush=True)
print('n18',{k:st18[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},'hit',rec18['hit_bad'],flush=True)
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515]
def margin(st,n):return float(beta[0]*n+beta[1]*(-st['Elog'].sum())+beta[2]*st['EC'].sum()+beta[3]*st['EC2'].sum()-st['target'])
m21=margin(st21,21);m18=margin(st18,18);print('margin factors',m21,m18,flush=True)
def add(parts):
 return {'n':sum(p['n'] for p in parts),'rank':sum(p['rank'] for p in parts),'D':int(np.prod([p['D'] for p in parts])),'Z':float(np.prod([p['Z'] for p in parts])),'Rphi':sum(p['Rphi'] for p in parts),'R2':sum(p['R2'] for p in parts),'RJ':sum(p['RJ'] for p in parts),'Rfull':sum(p['Rfull'] for p in parts),'Ea':sum(p['Ea'] for p in parts),'target':sum(p['target'] for p in parts),'Cfull':float(np.prod([p['Cfull'] for p in parts]))}
M={'n':21,'rank':7,'D':st21['D'],'Z':st21['Z'],'Rphi':st21['Rphi'],'R2':st21['R2'],'RJ':st21['RJ'],'Rfull':st21['Rfull'],'Ea':st21['Ea'],'target':st21['target'],'Cfull':st21['Cfull']}
N={'n':18,'rank':6,'D':st18['D'],'Z':st18['Z'],'Rphi':st18['Rphi'],'R2':st18['R2'],'RJ':st18['RJ'],'Rfull':st18['Rfull'],'Ea':st18['Ea'],'target':st18['target'],'Cfull':st18['Cfull']}
M2=add([M,M]);n39=add([M,N]);n60=add([M,M,N]);n60['gap']=n60['Rphi']-n60['R2'];n60['per_symbol']=n60['Rphi']/60;n60['bstar_margin']=2*m21+m18;n39['gap']=n39['Rphi']-n39['R2'];n39['per_symbol']=n39['Rphi']/39;n39['bstar_margin']=m21+m18
Iq21=(21-7)*ln7-math.log(st21['Z'])-st21['target'];Iq18=(18-6)*ln7-math.log(st18['Z'])-st18['target'];n60['Iq']=2*Iq21+Iq18;n60['Iq_ratio']=n60['Iq']/n60['Rphi'];n39['Iq']=Iq21+Iq18;n39['Iq_ratio']=n39['Iq']/n39['Rphi']
print('M2',M2);print('n39 additive',n39);print('n60 additive',n60,flush=True)
# DP min length60 over known factors including new n9
factors=[('M21',21,.9468978101681191),('N18',18,.8201487036600299),('n9new',9,.4189652872167102),('B15',15,.6874849560509868),('A12',12,.5590882802896155),('F6',6,.2968474043413578),('L3',3,.15249066295365005)]
def mincombo(target):
 best=[1e9,None]
 def rec(rem,start,val,names):
  nonlocal best
  if rem==0:
   if val<best[0]:best=[val,names[:]]
   return
  for i in range(start,len(factors)):
   nm,l,v=factors[i]
   if l<=rem:rec(rem-l,i,val+v,names+[nm])
 rec(target,0,0,[]);return best
print('mincombo 60',mincombo(60),flush=True)
out={'factors':{k:{kk:(vv.tolist() if hasattr(vv,'tolist') else vv) for kk,vv in st.items()} for k,st in [('n21',st21),('n18',st18)]},'hitting_factors':{'n21':rec21['hit_bad'],'n18':rec18['hit_bad']},'M2':M2,'n39_additive':n39,'n60':n60,'margins':{'n21':m21,'n18':m18,'n60':2*m21+m18,'n39':m21+m18},'Iq':{'n21':Iq21,'n18':Iq18,'n60':2*Iq21+Iq18,'n39':Iq21+Iq18},'mincombo60':mincombo(60),'prior_status':'no explicit n60 record/lift found in earlier outputs (phase89 ledger says n60+ not targeted); refreshed DP min at60 is M21+M21+N18 (same as new n60); newly recorded additive min not improvement over recorded prior'}
with open(os.path.join(OUT,'01_n60_lift.json'),'w') as f:json.dump(out,f,indent=2)
print('additive saved',flush=True)
# Direct n39 = M21 x D18 (D15,974,749) validation of additivity
try:
 t0=time.time();d39len=len(D21)*len(D18);D39=np.empty((d39len,39),dtype=np.uint8)
 # fill per row of D21: D39[i*len18:(i+1)*len18, :21]=D21[i];[:,21:]=D18
 for i in range(len(D21)):
  s=i*len(D18);D39[s:s+len(D18),:21]=D21[i];D39[s:s+len(D18),21:]=D18
 wt39=np.empty(d39len,dtype=np.uint8);basew=wt21[:,None].astype(np.int16)+wt18[None,:].astype(np.int16);wt39[:] = basew.reshape(-1).astype(np.uint8)
 print('D39 built',D39.shape,'sec',round(time.time()-t0,2),flush=True)
 t1=time.time();st39=stats(D39,wt39,39);print('direct n39',{k:st39[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},'sec',round(time.time()-t1,2),flush=True)
 print('additivity diffs',st39['Rphi']-n39['Rphi'],st39['R2']-n39['R2'],st39['RJ']-n39['RJ'],st39['Rfull']-n39['Rfull'],flush=True)
 out['direct_n39']={k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in st39.items()};out['direct_n39_additivity_diffs']={'Rphi':st39['Rphi']-n39['Rphi'],'R2':st39['R2']-n39['R2'],'RJ':st39['RJ']-n39['RJ'],'Rfull':st39['Rfull']-n39['Rfull']};out['direct_n39_seconds']=round(time.time()-t1,2)
 with open(os.path.join(OUT,'01_n60_lift.json'),'w') as f:json.dump(out,f,indent=2)
 print('direct saved',flush=True)
except Exception as e:
 print('DIRECT_N39_FAILED',repr(e),flush=True);out['direct_n39_error']=repr(e)
 with open(os.path.join(OUT,'01_n60_lift.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
