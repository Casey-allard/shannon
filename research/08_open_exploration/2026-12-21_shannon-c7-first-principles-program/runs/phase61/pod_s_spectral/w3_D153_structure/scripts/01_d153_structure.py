#!/usr/bin/env python3
"""Phase 61: D153 direct D/trie structure, ranks, EC/Elog/Ephi/h, order sample, Phase54 scalar bound margin."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U=1/(2*math.cos(math.pi/7));LN=math.log(1/U)
K=np.array([[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]],dtype=np.int64)
D12all=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int16);mask=np.all((D12all@K.T)%7==0,axis=1);D=D12all[mask];wt=np.sum(D!=0,axis=1);w=U**wt.astype(float);print('D',len(D),'Z',w.sum())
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
 ds=D[:,order] if order is not None else D
 Z=float(w.sum());pr=w/Z;C=float((pr*pr).sum());a=np.sum(ds!=0,axis=1).astype(float);E=float((pr*a).sum());target=E*LN;EC=np.zeros(12);EC2=np.zeros(12);Elog=np.zeros(12);Ephi=np.zeros(12);Epnz=np.zeros(12)
 def rec(ids,l):
  by={}
  for i in ids:by.setdefault(int(ds[i,l]),[]).append(i)
  tot=sum(float(pr[i]) for i in ids);Cc=sum((sum(float(pr[i]) for i in arr)/tot)**2 for arr in by.values());EC[l]+=tot*Cc;EC2[l]+=tot*Cc*Cc;Elog[l]+=tot*(-math.log(Cc));Ephi[l]+=tot*phi(Cc);Epnz[l]+=tot*sum(sum(float(pr[i]) for i in arr)/tot for sym,arr in by.items() if sym!=0)
  if l+1<12:
   for arr in by.values():rec(arr,l+1)
 rec(list(range(len(ds))),0)
 RJ=float(-np.sum(np.log(EC))-target);R2=float(np.sum(Elog)-target);Rphi=float(np.sum(Ephi)-target);Rfull=-math.log(C)-target
 return {'EC':EC.tolist(),'EC2':EC2.tolist(),'Elog':Elog.tolist(),'Ephi':Ephi.tolist(),'Epnz':Epnz.tolist(),'gap_phi_minus_neglog':(Ephi-Elog).tolist(),'h_levels':(Ephi-Epnz*LN).tolist(),'E_a':E,'target':target,'C_full':C,'R2':R2,'R_phi':Rphi,'R_J':RJ,'R_full':Rfull,'sumln':float(np.sum(np.log(EC)))}
idm=metrics();print('identity',{k:idm[k] for k in ['R2','R_phi','R_J','R_full','E_a','target','C_full']});print('EC',idm['EC']);print('Elog',idm['Elog']);print('Ephi',idm['Ephi']);print('gap',idm['gap_phi_minus_neglog']);print('h',idm['h_levels'])
# ranks/columns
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
ranks={'rank':rank7(K),'rankA9':rank7(K[:,:9]),'rankB3':rank7(K[:,9:]),'rankA12':rank7(K[:,:12]),'zero_columns':int(np.sum(np.all(K==0,axis=0))),'column_nonzero_counts':[int(x) for x in np.sum(K!=0,axis=0)]};ranks['MI_over_ln7']=ranks['rankA9']+ranks['rankB3']-ranks['rank'];print('ranks',ranks)
# Phase54 b* margin
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515]
margin=float(beta[0]*12+beta[1]*idm['sumln']+beta[2]*sum(idm['EC'])+beta[3]*sum(idm['EC2'])-idm['target']);print('b* margin',margin)
# order sample 300
rng=np.random.default_rng(61);ords=[];t0=time.time()
for it in range(300):
 perm=rng.permutation(12);mm=metrics(perm);ords.append({'perm':[int(x) for x in perm],'R2':mm['R2'],'R_phi':mm['R_phi'],'R_J':mm['R_J']})
ords.sort(key=lambda x:x['R_phi']);ordsR2=sorted(ords,key=lambda x:x['R2']);print('orders sec',time.time()-t0,'bestRphi',ords[0],'minR2',ordsR2[0])
hist={str(a):int(np.sum(wt==a)) for a in sorted(set(wt.tolist()))}
out={'K':K.tolist(),'D':len(D),'Z':float(w.sum()),'weight_hist':hist,'identity':idm,'ranks':ranks,'bstar_margin':margin,'order_scan_300':{'best_Rphi':ords[0],'min_R2':ordsR2[0],'max_Rphi':ords[-1],'seconds':round(time.time()-t0,2)},'lineage_note':'Phase60 w2 anneal2 K6r2 lineage: seed K6r2 block diag rows [[0,2,0,6,4,0],[2,2,6,0,2,4]] repeated, seed Rphi .593695,R2 .34391,D121; anneal2 reached .56640757 then .565016543(D153); single-entry/column-swap hitting-rejection SA.'}
with open(os.path.join(OUT,'01_d153_structure.json'),'w') as f:json.dump(out,f,indent=2)
print('hist',hist)
