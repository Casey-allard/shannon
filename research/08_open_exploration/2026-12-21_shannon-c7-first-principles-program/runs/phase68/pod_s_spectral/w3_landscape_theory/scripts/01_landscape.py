#!/usr/bin/env python3
"""Phase 68 CORRECTED: D563 final n15 structure, additive factor-lattice records n15..n30, per-symbol/bounds."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U=1/(2*math.cos(math.pi/7));LN=math.log(1/U);ln7=math.log(7)
K=np.array([[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]],dtype=np.int64)
K=K[[0,1,2,4,3]]
piv=[0,1,2,5,14];free=[3,4,6,7,8,9,10,11,12,13];assert np.array_equal(K[:,piv],np.eye(5,dtype=int))
rows=[];ws=[]
for vals in itertools.product((0,1,6),repeat=10):
 rhs=(-(K[:,free]@np.array(vals)))%7
 if np.any((rhs!=0)&(rhs!=1)&(rhs!=6)):continue
 d=np.zeros(15,dtype=np.int16);d[piv]=rhs.astype(np.int16);d[free]=vals;rows.append(d);ws.append(U**int(np.sum(d!=0)))
rows=np.array(rows,dtype=np.int16);ws=np.array(ws,float);print('D',len(rows),'Z',ws.sum())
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
def metrics(order=None):
 ds=rows[:,order] if order is not None else rows;Z=float(ws.sum());pr=ws/Z;Cf=float((pr*pr).sum());a=np.sum(ds!=0,axis=1).astype(float);E=float((pr*a).sum());target=E*LN;EC=np.zeros(15);EC2=np.zeros(15);Elog=np.zeros(15);Ephi=np.zeros(15);Epnz=np.zeros(15)
 def rec(ids,l):
  by={}
  for i in ids:by.setdefault(int(ds[i,l]),[]).append(i)
  tot=sum(float(pr[i]) for i in ids);Cc=sum((sum(float(pr[i]) for i in arr)/tot)**2 for arr in by.values());EC[l]+=tot*Cc;EC2[l]+=tot*Cc*Cc;Elog[l]+=tot*(-math.log(Cc));Ephi[l]+=tot*phi(Cc);Epnz[l]+=tot*sum(sum(float(pr[i]) for i in arr)/tot for sym,arr in by.items() if sym!=0)
  if l+1<15:
   for arr in by.values():rec(arr,l+1)
 rec(list(range(len(ds))),0);RJ=float(-np.sum(np.log(EC))-target);R2=float(np.sum(Elog)-target);Rphi=float(np.sum(Ephi)-target);Rfull=-math.log(Cf)-target
 return {'EC':EC.tolist(),'EC2':EC2.tolist(),'Elog':Elog.tolist(),'Ephi':Ephi.tolist(),'Epnz':Epnz.tolist(),'gap_phi_minus_neglog':(Ephi-Elog).tolist(),'h_levels':(Ephi-Epnz*LN).tolist(),'E_a':E,'target':target,'C_full':Cf,'R2':R2,'R_phi':Rphi,'R_J':RJ,'R_full':Rfull,'sumln':float(np.sum(np.log(EC)))}
idm=metrics();print('identity',{k:idm[k] for k in ['R2','R_phi','R_J','R_full','E_a','target','C_full']});print('EC',idm['EC']);print('Elog',idm['Elog']);print('Ephi',idm['Ephi']);print('gap',idm['gap_phi_minus_neglog']);print('h',idm['h_levels']);print('sums',sum(idm['Elog']),sum(idm['Ephi']),idm['R_phi']-idm['R2'])
def rank7(M):
 M=np.array(M,dtype=int)%7;r=0
 for c in range(M.shape[1]):
  p=next((i for i in range(r,M.shape[0]) if M[i,c]%7),None)
  if p is None:continue
  M[[r,p]]=M[[p,r]];inv=pow(int(M[r,c]),-1,7);M[r]=M[r]*inv%7
  for i in range(M.shape[0]):
   if i!=r and M[i,c]%7:M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
 return r
pars=np.array([x for x in itertools.product(range(7),repeat=5) if any(x)],dtype=np.int64);vals=(pars@K)%7;bad=int(np.sum(~np.any((vals==3)|(vals==4),axis=1)))
ranks={'rank':rank7(K),'rankA9':rank7(K[:,:9]),'rankB6':rank7(K[:,9:]),'hitting_nonzero':len(pars),'hitting_bad':bad,'zero_columns':int(np.sum(np.all(K==0,axis=0))),'column_nonzero_counts':[int(x) for x in np.sum(K!=0,axis=0)]};print('ranks',ranks)
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515]
margin=float(beta[0]*15+beta[1]*idm['sumln']+beta[2]*sum(idm['EC'])+beta[3]*sum(idm['EC2'])-idm['target']);print('b* margin',margin)
Iq=10*ln7-math.log(float(ws.sum()))-idm['target'];print('Iq',Iq,'ratio',Iq/idm['R_phi'])
rng=np.random.default_rng(68);ords=[];t0=time.time()
for it in range(40):
 perm=rng.permutation(15);mm=metrics(perm);ords.append({'perm':[int(x) for x in perm],'R2':mm['R2'],'R_phi':mm['R_phi']})
ords.sort(key=lambda x:x['R_phi']);ordsR2=sorted(ords,key=lambda x:x['R2']);print('orders sec',time.time()-t0,'bestRphi',ords[0],'minR2',ordsR2[0])
hist={str(a):int(np.sum(np.sum(rows!=0,axis=1)==a)) for a in sorted(set(np.sum(rows!=0,axis=1).tolist()))}
# factors
A={'name':'n12new','n':12,'Rphi':0.5590882802896164,'R2':0.3340663669789663,'D':153,'Rfull':-0.1444046802902026}
B={'name':'n15D563final','n':15,'Rphi':idm['R_phi'],'R2':idm['R2'],'D':len(rows),'Rfull':idm['R_full']}
F={'name':'n6min','n':6,'Rphi':0.2968474043413578,'R2':0.17195478994956304,'D':11}
C={'name':'n9C1','n':9,'Rphi':0.429682791149131,'R2':0.2614514876514813,'D':41,'Rfull':-0.047144442520558}
L={'name':'H3','n':3,'Rphi':0.1524906629536501,'R2':0.08125121108865319,'D':3,'Rfull':0.08125121108865319}
factors={'A':A,'B':B,'F':F,'C':C,'L':L}
def add(names):
 r={'name':'+'.join(names),'n':0,'D':1,'Rphi':0.0,'R2':0.0,'Rfull':0.0}
 for nm in names:
  f=factors[nm];r['n']+=f['n'];r['D']*=f['D'];r['Rphi']+=f['Rphi'];r['R2']+=f['R2'];r['Rfull']+=f.get('Rfull',0)
 r['per_symbol']=r['Rphi']/r['n'];return r
combos=[];seen=set()
# enumerate multisets up to total30 from A,B,F,C,L (and Bold)
for kA in range(0,4):
 for kB in range(0,3):
  for kF in range(0,3):
   for kC in range(0,2):
    for kL in range(0,4):
      if kA+kB+kF+kC+kL==0:continue
      n=12*kA+15*kB+6*kF+9*kC+3*kL
      if n<15 or n>30:continue
      names=[]
      if kA:names+=['A']*kA
      if kB:names+=['B']*kB
      if kF:names+=['F']*kF
      if kC:names+=['C']*kC
      if kL:names+=['L']*kL
      key=(kA,kB,kF,kC,kL)
      if key in seen:continue
      seen.add(key);combos.append(add(names))
combos.sort(key=lambda r:r['Rphi'])
out={'D':len(rows),'Z':float(ws.sum()),'hist':hist,'identity':idm,'ranks':ranks,'bstar_margin':margin,'Iq':Iq,'Iq_ratio':Iq/idm['R_phi'],'order_scan_40':{'best_Rphi':ords[0],'min_R2':ordsR2[0],'max_Rphi':ords[-1]},'factors':factors,'combos_sorted':combos}
with open(os.path.join(OUT,'01_landscape.json'),'w') as f:json.dump(out,f,indent=2)
print('top combos');[print(c['n'],c['name'],round(c['Rphi'],9),c['D'],round(c['per_symbol'],9)) for c in combos[:25]]
