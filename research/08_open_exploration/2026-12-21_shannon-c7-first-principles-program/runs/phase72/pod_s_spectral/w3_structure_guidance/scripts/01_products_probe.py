#!/usr/bin/env python3
"""Phase 72: n21=N⊕L3 n24=N⊕K6min structure, concatenated EC/Elog/Ephi/h, sign stabilizers, factor/local/order probes."""
import importlib.util,itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
path=os.path.join(ROOT,'runs/phase69/pod_e_entropy/members/c7-e-w2/scripts/n18_lib.py');spec=importlib.util.spec_from_file_location('n18lib',path);lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
P=7;U=lib.U1;LN=lib.LN1U;ln7=math.log(7)
K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
K6=np.array([[0,2,0,6,4,0],[2,2,6,0,2,4]],dtype=np.int64)
K21=np.vstack([np.hstack([K18,np.zeros((6,3),dtype=np.int64)]),np.array([[0]*18+[1,2,3]],dtype=np.int64)])
K24=np.vstack([np.hstack([K18,np.zeros((6,6),dtype=np.int64)]),np.hstack([np.zeros((2,18),dtype=np.int64),K6])])
# D_N from phase71/ re-build; D_L,D_F via small enumeration
recN=lib.evaluate(K18,use_cache=False);DN,wtN=lib.buildD(recN['K'])
D3all=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int8)
def smallD(rows,n):
 rows=np.array(rows,dtype=np.int64);Dall=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int8);m=np.all((Dall@rows.T)%7==0,axis=1);D=Dall[m];wt=np.sum(D!=0,axis=1).astype(np.int8);return D,wt
DL,wtL=smallD([[1,2,3]],3);DF,wtF=smallD(K6,6);print('DL',len(DL),'DF',len(DF),flush=True)
def phi(C):
 C=max(1/7,min(1,C));best=1e9
 for m in range(1,8):
  if abs(C-1/m)<1e-12:best=min(best,math.log(m))
  if m==1:continue
  for k in range(1,m):
   var=C/m-1/(m*m)
   if var<-1e-14:continue
   d=math.sqrt(max(0,var)/(k/m*(1-k/m)));bb=1/m+(1-k/m)*d;aa=1/m-(k/m)*d
   if aa<-1e-12 or bb<-1e-12:continue
   aa=max(0,aa);bb=max(0,bb);H=0
   if bb>0:H-=k*bb*math.log(bb)
   if aa>0:H-=(m-k)*aa*math.log(aa)
   best=min(best,H)
 return best
# own exact stats including EC2/Epnz/h for n<=24; generic D,wt
def stats(D,wt,n,order=None):
 ds=D[:,order] if order is not None else D
 w=U**wt.astype(float);Z=float(w.sum());r=w/Z;Ea=float(np.sum(r*wt));target=Ea*LN;Cfull=float(np.sum(r*r))
 # lexsort rows by all coordinates (col0 primary)
 idx=np.lexsort(ds.T[::-1]);Ds=ds[idx];wk=r[idx];wtk=wt[idx]
 EC=np.zeros(n);EC2=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);Epnz=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev_starts=np.array([0],dtype=np.int64)
 for i in range(n):
  diff |= (Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev_starts);pi=np.searchsorted(prev_starts,ch,side='right')-1
  sumsq=np.bincount(pi,weights=cw*cw,minlength=len(gm));C=sumsq/(gm*gm);EC[i]=float(np.sum(gm*C));EC2[i]=float(np.sum(gm*C*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*lib.phi7(C)))
  cwnz=np.add.reduceat(wk*(Ds[:,i]!=0),ch);nz=np.bincount(pi,weights=cwnz,minlength=len(gm));Epnz[i]=float(np.sum(nz))
  prev_starts=ch
 h=Ephi-Epnz*LN
 return {'D':len(D),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'EC2':EC2,'Elog':Eneg,'Ephi':Ephi,'Epnz':Epnz,'h':h,'Rphi':float(Ephi.sum()-target),'R2':float(Eneg.sum()-target),'RJ':float(-np.sum(np.log(EC))-target),'Rfull':float(-math.log(Cfull)-target)}
stL=stats(DL,wtL,3);stF=stats(DF,wtF,6);print('L',{k:stL[k] for k in ['D','Rphi','R2','Rfull']});print('F',{k:stF[k] for k in ['D','Rphi','R2','Rfull']},flush=True)
# products D concatenated (order first N then factor)
def product(D1,w1,D2,w2):return np.hstack([np.repeat(D1,len(D2),axis=0),np.tile(D2,(len(D1),1))]).astype(np.int8), (w1.astype(float)[:,None]+w2.astype(float)[None,:]).reshape(-1) if False else None
# weights are exponentials additive: wt sum
DN_L=np.hstack([np.repeat(DN,len(DL),axis=0),np.tile(DL,(len(DN),1))]).astype(np.int8);wt21=(wtN[:,None].astype(int)+wtL[None,:].astype(int)).reshape(-1).astype(np.int8)
DN_F=np.hstack([np.repeat(DN,len(DF),axis=0),np.tile(DF,(len(DN),1))]).astype(np.int8);wt24=(wtN[:,None].astype(int)+wtF[None,:].astype(int)).reshape(-1).astype(np.int8)
print('sizes',DN_L.shape,DN_F.shape,flush=True)
t0=time.time();st21=stats(DN_L,wt21,21);print('n21',st21['D'],st21['Rphi'],st21['R2'],st21['Rfull'],'sec',time.time()-t0,flush=True)
t1=time.time();st24=stats(DN_F,wt24,24);print('n24',st24['D'],st24['Rphi'],st24['R2'],st24['Rfull'],'sec',time.time()-t1,flush=True)
# concatenate expected arrays from N phase71 and L/F
ph71=json.load(open(os.path.join(ROOT,'runs/phase71/pod_s_spectral/w3_structure_guidance/outputs/01_n18_probe.json')))
ECN=np.array(ph71['extra']['EC']);ElogN=np.array(ph71['extra']['Elog']);EphiN=np.array(ph71['extra']['Ephi']);EpnzN=np.array(ph71['extra']['Epnz']);hN=np.array(ph71['extra']['h'])
print('additivity checks n21',abs(st21['Rphi']-(.8201487036600299+.1524906629536505)),'n24',abs(st24['Rphi']-(.8201487036600299+.2968474043413578)))
# sign stabilizer K6 and n21/n24 product reasoning
def rref(M):
 M=np.array(M,dtype=int)%7;r=0
 for c in range(M.shape[1]):
  p=next((i for i in range(r,M.shape[0]) if M[i,c]%7),None)
  if p is None:continue
  M[[r,p]]=M[[p,r]];inv=pow(int(M[r,c]),-1,7);M[r]=M[r]*inv%7
  for i in range(M.shape[0]):
   if i!=r and M[i,c]%7:M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
 return M
orb=set()
for mask in range(1<<6):
 KK=K6.copy()
 for j in range(6):
  if (mask>>j)&1:KK[:,j]=(-KK[:,j])%7
 R=rref(KK)
 if np.array_equal(R,rref(K6)):orb.add(mask)
stabK=len(orb);print('K6 sign stabilizer',stabK,'masks',sorted(orb)[:8],'orbit',(1<<6)//stabK)
# line sign stabilizer=2; product stabilizers
stab21=2*2;stab24=2*stabK
# line targeted probe all hitting lines (1,a,b)
lines=[]
for a in range(7):
 for b in range(7):
  L=np.array([1,a,b],dtype=int);Dl,wtl=smallD([L],3);r=stats(Dl,wtl,3);# hitting line rank1 via all nonzero coeff
  hit=all(any((c*L)%7==3 or (c*L)%7==4 for c in [1]) for _ in [0]) if False else None
  # check line hitting: for c=1..6, some coordinate in {3,4}
  co=np.arange(1,7)[:,None]*L[None,:]%7;hitok=bool(np.all(np.any((co==3)|(co==4),axis=1)))
  lines.append({'L':[1,a,b],'hitting':hitok,'D':len(Dl),'Rphi':r['Rphi'],'R2':r['R2']})
hlines=[x for x in lines if x['hitting']];bestline=min(hlines,key=lambda x:x['Rphi']);print('hitting lines',len(hlines),'best',bestline,'Lvalues unique count',len(set(round(x['Rphi'],12) for x in hlines)),flush=True)
# K6 single-entry mutations
def hit6(K):
 co=np.array([x for x in itertools.product(range(7),repeat=2) if any(x)],dtype=int);vals=(co@K)%7;return int(np.sum(~np.any((vals==3)|(vals==4),axis=1)))
baseF=stF['Rphi'];mutF=[];validF=[];rng=np.random.default_rng(72)
for i in range(2):
 for j in range(6):
  for new in range(7):
   if new==int(K6[i,j]):continue
   KK=K6.copy();KK[i,j]=new;bad=hit6(KK)
   rr={'entry':[i,j],'old':int(K6[i,j]),'new':new,'hitting_bad':bad}
   if bad==0:
    try:
     DD,WW=smallD(KK,6)
     if len(DD)>0:
      st=stats(DD,WW,6);rr.update({'D':len(DD),'Rphi':st['Rphi'],'R2':st['R2'],'Rfull':st['Rfull']});validF.append(rr);mutF.append(rr)
    except Exception:pass
print('K6 mutations valid',len(validF),'of',72,'bestRphi',min([v['Rphi'] for v in validF],default=None),flush=True)
# baseF includes K6 base maybe mutation revert? no
# order sample n21/n24 random full orders: identity vs random; D product matrices already built
rng=np.random.default_rng(721);orders21=[];orders24=[];t2=time.time()
for it in range(6):
 perm=rng.permutation(21);st=stats(DN_L,wt21,21,perm);orders21.append({'perm':[int(x) for x in perm],'Rphi':st['Rphi'],'R2':st['R2']})
print('orders21 done',time.time()-t2,flush=True)
for it in range(4):
 perm=rng.permutation(24);st=stats(DN_F,wt24,24,perm);orders24.append({'perm':[int(x) for x in perm],'Rphi':st['Rphi'],'R2':st['R2']})
print('orders24 done',time.time()-t2,flush=True)
out={'products':{'n21':{'K':K21.tolist(),'rank':7,'pivots':[0,1,2,3,5,9,18],'free_cols':[4,6,7,8,10,11,12,13,14,15,16,17,19,20],'RREF_degrees':98,'D':st21['D'],'Z':st21['Z'],'Rphi':st21['Rphi'],'R2':st21['R2'],'RJ':st21['RJ'],'Rfull':st21['Rfull'],'Ea':st21['Ea'],'target':st21['target'],'Cfull':st21['Cfull'],'gap':st21['Rphi']-st21['R2'],'per_symbol':st21['Rphi']/21,'EC':st21['EC'].tolist(),'Elog':st21['Elog'].tolist(),'Ephi':st21['Ephi'].tolist(),'Epnz':st21['Epnz'].tolist(),'h':st21['h'].tolist(),'gap_levels':(st21['Ephi']-st21['Elog']).tolist(),'sin_stabilizer_expected':stab21,'sign_orbit':(1<<21)//stab21,'Iq':17.84164000543358+3.147748615735,'Iq_ratio':(17.84164000543358+3.147748615735)/st21['Rphi'],'bstar_margin':0.7675038661912086+0.15248512629195493},'n24':{'K':K24.tolist(),'rank':8,'pivots':[0,1,2,3,5,9,18,19],'free_cols':[4,6,7,8,10,11,12,13,14,15,16,17,20,21,22,23],'RREF_degrees':128,'D':st24['D'],'Z':st24['Z'],'Rphi':st24['Rphi'],'R2':st24['R2'],'RJ':st24['RJ'],'Rfull':st24['Rfull'],'Ea':st24['Ea'],'target':st24['target'],'Cfull':st24['Cfull'],'gap':st24['Rphi']-st24['R2'],'per_symbol':st24['Rphi']/24,'EC':st24['EC'].tolist(),'Elog':st24['Elog'].tolist(),'Ephi':st24['Ephi'].tolist(),'Epnz':st24['Epnz'].tolist(),'h':st24['h'].tolist(),'gap_levels':(st24['Ephi']-st24['Elog']).tolist(),'sign_stabilizer_expected':stab24,'sign_orbit':(1<<24)//stab24,'Iq':17.84164000543358+6.153053939650072,'Iq_ratio':(17.84164000543358+6.153053939650072)/st24['Rphi']}},'L_probe':{'hitting_line_count':len(hlines),'best_line':bestline,'current_L':[1,2,3],'current_L_Rphi':stL['Rphi']},'K6_probe':{'baseRphi':baseF,'valid_count':len(validF),'bestRphi':min([v['Rphi'] for v in validF],default=None),'valid_mutations':validF},'order_samples':{'n21':orders21,'n24':orders24},'sign':{'K6_stabilizer':stabK,'K6_orbit':(1<<6)//stabK,'n21_stab_expected':stab21,'n21_orbit':(1<<21)//stab21,'n24_stab_expected':stab24,'n24_orbit':(1<<24)//stab24},'L_stats':{k:stL[k].tolist() if hasattr(stL[k],'tolist') else stL[k] for k in ['D','Rphi','R2','Rfull']},'F_stats':{k:stF[k].tolist() if hasattr(stF[k],'tolist') else stF[k] for k in ['D','Rphi','R2','Rfull']}}
with open(os.path.join(OUT,'01_products_probe.json'),'w') as f:json.dump(out,f,indent=2)
print('done',out['sign'])
