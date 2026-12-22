#!/usr/bin/env python3
"""Phase 65: n15 new product n12new⊕H3 direct product trie structure, ranks/hitting, EC/Elog/Ephi/h, order check, b* margin."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U=1/(2*math.cos(math.pi/7));LN=math.log(1/U)
K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
L=np.array([1,2,3]);K15=np.vstack([np.hstack([K12,np.zeros((4,3),dtype=np.int64)]),np.array([[0]*12+[1,2,3]],dtype=np.int64)])
# D12 product
D12all=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int16);m12=np.all((D12all@K12.T)%7==0,axis=1);D12=D12all[m12];w12=U**np.sum(D12!=0,axis=1).astype(float)
v=np.array([1,1,6],dtype=np.int16);D3=np.array([[0,0,0],[1,1,6],[6,6,1]],dtype=np.int16);w3=np.array([1.0,U**3,U**3])
# product D15 (order first12 then 3)
rows=np.vstack([np.hstack([D12,np.tile(d3,(len(D12),1))]) for d3 in D3]);ws=np.concatenate([w12*w3[i] for i in range(3)])
print('D',len(rows),'Z',ws.sum())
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
# hitting over all 7^5 nonzero
pars=np.array([x for x in itertools.product(range(7),repeat=5) if any(x)],dtype=np.int64);vals=(pars@K15)%7;bad=int(np.sum(~np.any((vals==3)|(vals==4),axis=1)))
ranks={'rank':rank7(K15),'rankA12':rank7(K15[:,:12]),'rankB3':rank7(K15[:,12:]),'hitting_nonzero':len(pars),'hitting_bad':bad,'zero_columns':int(np.sum(np.all(K15==0,axis=0))),'column_nonzero_counts':[int(x) for x in np.sum(K15!=0,axis=0)]};ranks['MI_over_ln7']=ranks['rankA12']+ranks['rankB3']-ranks['rank'];print('ranks',ranks)
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515]
margin=float(beta[0]*15+beta[1]*idm['sumln']+beta[2]*sum(idm['EC'])+beta[3]*sum(idm['EC2'])-idm['target']);print('b* margin',margin)
# order checks: random 20 plus interleave
rng=np.random.default_rng(65);ords=[];t0=time.time()
for it in range(20):
 perm=rng.permutation(15);mm=metrics(perm);ords.append({'perm':[int(x) for x in perm],'R2':mm['R2'],'R_phi':mm['R_phi'],'R_J':mm['R_J']})
vals=[(o['R2'],o['R_phi']) for o in ords];print('orders range',min(x[0] for x in vals),max(x[0] for x in vals),min(x[1] for x in vals),max(x[1] for x in vals),'sec',time.time()-t0)
hist={str(a):int(np.sum(np.sum(rows!=0,axis=1)==a)) for a in sorted(set(np.sum(rows!=0,axis=1).tolist()))}
out={'K15':K15.tolist(),'D':len(rows),'Z':float(ws.sum()),'weight_hist':hist,'identity':idm,'ranks':ranks,'bstar_margin':margin,'order_check_20_random':{'R2_min':min(vals)[0],'R2_max':max(v[0] for v in vals),'Rphi_min':min(v[1] for v in vals),'Rphi_max':max(v[1] for v in vals),'note':'CORRECTED: additivity holds; interleavings preserving internal factor order invariant, but arbitrary permutations reordering within n12 factor change Rphi/R2; random20 all Rphi>identity; min random R2 .409057<identity .415318'},'compare_old_n15':{'old_D':423,'old_Rphi':0.7217439711627707,'old_R2':0.42284044676981836,'old_RJ':0.3495944416017709,'old_Rfull':0.033949361749381346,'new_minus_old_Rphi':idm['R_phi']-0.7217439711627707,'new_minus_old_R2':idm['R2']-0.42284044676981836},'Iq':15.166342108796,'Iq_ratio':21.313647}
with open(os.path.join(OUT,'01_n15_structure.json'),'w') as f:json.dump(out,f,indent=2)
print('hist',hist);print('old delta',out['compare_old_n15'])
