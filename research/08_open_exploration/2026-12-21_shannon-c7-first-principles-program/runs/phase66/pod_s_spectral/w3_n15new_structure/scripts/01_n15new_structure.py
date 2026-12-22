#!/usr/bin/env python3
"""Phase 66: new n15 rank5 D539 structure via pivot solve, metrics/EC/Elog/Ephi/h, ranks/hitting, orders, products/bounds."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U=1/(2*math.cos(math.pi/7));LN=math.log(1/U);ln7=math.log(7)
K=np.array([[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]],dtype=np.int64)
# pivot columns [0,1,2,4,5] identity rows0..4; free columns [3]+6..14
piv=[0,1,2,4,5];free=[3]+list(range(6,15));assert np.array_equal(K[:,piv],np.eye(5,dtype=int))
rows=[];ws=[]
for vals in itertools.product((0,1,6),repeat=10):
 d=np.zeros(15,dtype=np.int16);d[free]=vals
 rhs=(-(K[:,free]@d[free]))%7
 if np.any((rhs!=0)&(rhs!=1)&(rhs!=6)):continue
 d[piv]=rhs.astype(np.int16);rows.append(d);ws.append(U**int(np.sum(d!=0)))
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
 ds=rows[:,order] if order is not None else rows
 Z=float(ws.sum());pr=ws/Z;Cf=float((pr*pr).sum());a=np.sum(ds!=0,axis=1).astype(float);E=float((pr*a).sum());target=E*LN;EC=np.zeros(15);EC2=np.zeros(15);Elog=np.zeros(15);Ephi=np.zeros(15);Epnz=np.zeros(15)
 def rec(ids,l):
  by={}
  for i in ids:by.setdefault(int(ds[i,l]),[]).append(i)
  tot=sum(float(pr[i]) for i in ids);Cc=sum((sum(float(pr[i]) for i in arr)/tot)**2 for arr in by.values());EC[l]+=tot*Cc;EC2[l]+=tot*Cc*Cc;Elog[l]+=tot*(-math.log(Cc));Ephi[l]+=tot*phi(Cc);Epnz[l]+=tot*sum(sum(float(pr[i]) for i in arr)/tot for sym,arr in by.items() if sym!=0)
  if l+1<15:
   for arr in by.values():rec(arr,l+1)
 rec(list(range(len(ds))),0)
 RJ=float(-np.sum(np.log(EC))-target);R2=float(np.sum(Elog)-target);Rphi=float(np.sum(Ephi)-target);Rfull=-math.log(Cf)-target
 return {'EC':EC.tolist(),'EC2':EC2.tolist(),'Elog':Elog.tolist(),'Ephi':Ephi.tolist(),'Epnz':Epnz.tolist(),'gap_phi_minus_neglog':(Ephi-Elog).tolist(),'h_levels':(Ephi-Epnz*LN).tolist(),'E_a':E,'target':target,'C_full':Cf,'R2':R2,'R_phi':Rphi,'R_J':RJ,'R_full':Rfull,'sumln':float(np.sum(np.log(EC)))}
idm=metrics();print('identity',{k:idm[k] for k in ['R2','R_phi','R_J','R_full','E_a','target','C_full']});print('EC',idm['EC']);print('Elog',idm['Elog']);print('Ephi',idm['Ephi']);print('gap',idm['gap_phi_minus_neglog']);print('h',idm['h_levels']);print('sumElog',sum(idm['Elog']),'sumEphi',sum(idm['Ephi']),'gapR',idm['R_phi']-idm['R2'])
def rank7(M):
 M=np.array(M,dtype=int)%7;r=0
 for c in range(M.shape[1]):
  piv=next((i for i in range(r,M.shape[0]) if M[i,c]%7),None)
  if piv is None:continue
  M[[r,piv]]=M[[piv,r]];inv=pow(int(M[r,c]),-1,7);M[r]=M[r]*inv%7
  for i in range(M.shape[0]):
   if i!=r and M[i,c]%7:M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
 return r
pars=np.array([x for x in itertools.product(range(7),repeat=5) if any(x)],dtype=np.int64);vals=(pars@K)%7;bad=int(np.sum(~np.any((vals==3)|(vals==4),axis=1)))
ranks={'rank':rank7(K),'rankA9':rank7(K[:,:9]),'rankB6':rank7(K[:,9:]),'hitting_nonzero':len(pars),'hitting_bad':bad,'zero_columns':int(np.sum(np.all(K==0,axis=0))),'column_nonzero_counts':[int(x) for x in np.sum(K!=0,axis=0)]};print('ranks',ranks)
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515]
margin=float(beta[0]*15+beta[1]*idm['sumln']+beta[2]*sum(idm['EC'])+beta[3]*sum(idm['EC2'])-idm['target']);print('bstar margin',margin)
# Iq n15new: logM=(15-5)*ln7=10ln7; Iq=logM-logZ-target
Iq=10*ln7-math.log(float(ws.sum()))-idm['target'];print('Iq',Iq,'ratio',Iq/idm['R_phi'])
# order sample 60 random
rng=np.random.default_rng(66);ords=[];t0=time.time()
for it in range(60):
 perm=rng.permutation(15);mm=metrics(perm);ords.append({'perm':[int(x) for x in perm],'R2':mm['R2'],'R_phi':mm['R_phi'],'R_J':mm['R_J']})
ords.sort(key=lambda x:x['R_phi']);ordsR2=sorted(ords,key=lambda x:x['R2']);print('orders sec',time.time()-t0,'bestRphi',ords[0],'minR2',ordsR2[0])
hist={str(a):int(np.sum(np.sum(rows!=0,axis=1)==a)) for a in sorted(set(np.sum(rows!=0,axis=1).tolist()))}
# products/baselines
H3={'Rphi':0.1524906629536501,'R2':0.08125121108865319,'Rfull':0.08125121108865319,'D':3,'n':3,'target':0.450037047374}
n6={'Rphi':0.296847404346,'R2':0.17195478995,'D':11,'n':6}
n9={'Rphi':0.429682791149129,'R2':0.261451487651,'D':41,'n':9}
n12new={'Rphi':0.5590882802896164,'R2':0.3340663669789663,'D':153,'n':12}
new={'Rphi':idm['R_phi'],'R2':idm['R2'],'D':len(rows),'n':15}
def add(a,b):return {'n':a['n']+b['n'],'D':a['D']*b['D'],'Rphi':a['Rphi']+b['Rphi'],'R2':a['R2']+b['R2'],'per_symbol':(a['Rphi']+b['Rphi'])/(a['n']+b['n'])}
prods={'n18_new_H3':add(new,H3),'n21_new_n6min':add(new,n6),'n24_new_n9':add(new,n9),'n21_new_2H3':{'n':21,'D':new['D']*9,'Rphi':new['Rphi']+2*H3['Rphi'],'R2':new['R2']+2*H3['R2'],'per_symbol':(new['Rphi']+2*H3['Rphi'])/21},'n30_new2':{'n':30,'D':new['D']**2,'Rphi':2*new['Rphi'],'R2':2*new['R2'],'per_symbol':2*new['Rphi']/30},'n27_new_n12new':add(new,n12new)}
print('products',prods)
out={'K':K.tolist(),'D':len(rows),'Z':float(ws.sum()),'weight_hist':hist,'identity':idm,'ranks':ranks,'bstar_margin':margin,'Iq':Iq,'Iq_ratio':Iq/idm['R_phi'],'order_scan_60':{'best_Rphi':ords[0],'min_R2':ordsR2[0],'max_Rphi':ords[-1],'seconds':round(time.time()-t0,2)},'products':prods,'compare_product_old':{'old_product_Rphi':0.7115789432432665,'delta':idm['R_phi']-0.7115789432432665,'old_R2':0.4153175780676195,'delta_R2':idm['R2']-0.4153175780676195,'old_target':2.8225862049045234,'target_delta':idm['target']-2.8225862049045234,'old_Ephi':3.5341651481477903,'Ephi_delta':sum(idm['Ephi'])-3.5341651481477903,'old_Elog':3.2379037829721424,'Elog_delta':sum(idm['Elog'])-3.2379037829721424}}
with open(os.path.join(OUT,'01_n15new_structure.json'),'w') as f:json.dump(out,f,indent=2)
print('hist',hist);print('compare',out['compare_product_old'])
