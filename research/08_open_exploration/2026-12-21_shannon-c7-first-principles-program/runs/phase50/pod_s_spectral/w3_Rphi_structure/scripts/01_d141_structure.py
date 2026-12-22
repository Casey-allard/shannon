#!/usr/bin/env python3
"""Phase 50: D141 low-Rphi n12 seed structure, order, ranks/MI, EC/Elog/Ephi/gaps."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U=1/(2*math.cos(math.pi/7));TH=7/(1+2*U);LN=math.log(1/U)
K=np.array([[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]],dtype=np.int64)
PERM=[0,1,8,4,5,3,6,7,2,9,10,11]
# direct D
D12=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int16);mask=np.all((D12@K.T)%7==0,axis=1);D=D12[mask];wt=np.sum(D!=0,axis=1);w=U**wt.astype(float)
print('D',len(D),'Z',w.sum())
def phi(C):
 C=max(1/7,min(1,C));best=1e9
 for m in range(1,8):
  if abs(C-1/m)<1e-12:best=min(best,math.log(m))
  if m==1:continue
  for k in range(1,m):
   var=C/m-1/(m*m)
   if var<-1e-14:continue
   d=math.sqrt(max(0,var)/(k/m*(1-k/m)));b=1/m+(1-k/m)*d;a=1/m-(k/m)*d
   if a<-1e-12 or b<-1e-12:continue
   a=max(0,a);b=max(0,b);H=0
   if b>0:H-=k*b*math.log(b)
   if a>0:H-=(m-k)*a*math.log(a)
   best=min(best,H)
 return best
def metrics(order=None):
 if order is not None:ds=D[:,order]
 else:ds=D
 Z=float(w.sum());pr=w/Z;C=float((pr*pr).sum());a=np.sum(ds!=0,axis=1).astype(float);E=float((pr*a).sum());target=E*LN;EC=np.zeros(12);Elog=np.zeros(12);Ephi=np.zeros(12);Epnz=np.zeros(12)
 def rec(ids,lev):
  by={}
  for i in ids:by.setdefault(int(ds[i,lev]),[]).append(i)
  tot=sum(float(pr[i]) for i in ids);Cc=sum((sum(float(pr[i]) for i in arr)/tot)**2 for arr in by.values());EC[lev]+=tot*Cc;Elog[lev]+=tot*(-math.log(Cc));Ephi[lev]+=tot*phi(Cc);Epnz[lev]+=tot*sum(sum(float(pr[i]) for i in arr)/tot for sym,arr in by.items() if sym!=0)
  if lev+1<12:
   for arr in by.values():rec(arr,lev+1)
 rec(list(range(len(ds))),0)
 RJ=float(-np.sum(np.log(EC))-target);R2=float(np.sum(Elog)-target);Rphi=float(np.sum(Ephi)-target);Rfull=-math.log(C)-target
 return {'EC':EC.tolist(),'Elog':Elog.tolist(),'Ephi':Ephi.tolist(),'Epnz':Epnz.tolist(),'gap_phi_minus_neglog':(Ephi-Elog).tolist(),'h_levels':(Ephi-Epnz*LN).tolist(),'E_a':E,'target':target,'C_full':C,'R2':R2,'R_phi':Rphi,'R_J':RJ,'R_full':Rfull}
idm=metrics();pm=metrics(PERM);print('identity',{k:idm[k] for k in ['R2','R_phi','R_J','R_full','E_a','target','C_full']});print('perm',{k:pm[k] for k in ['R2','R_phi','R_J','R_full','E_a','target','C_full']})
print('EC id',idm['EC']);print('Elog id',idm['Elog']);print('Ephi id',idm['Ephi']);print('gap id',idm['gap_phi_minus_neglog']);print('h id',idm['h_levels']);print('EC perm',pm['EC']);print('Elog perm',pm['Elog']);print('Ephi perm',pm['Ephi']);print('gap perm',pm['gap_phi_minus_neglog'])
# ranks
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
rA=rank7(K[:,:9]);rB=rank7(K[:,9:]);k=rank7(K);MI=(rA+rB-k)*math.log(7)
# random order sample 200
rng=np.random.default_rng(50);orders=[];t0=time.time()
for it in range(200):
 perm=rng.permutation(12);mm=metrics(perm);orders.append({'perm':[int(x) for x in perm],'R2':mm['R2'],'Rphi':mm['R_phi']})
orders.sort(key=lambda x:x['Rphi']);ordersR2=sorted(orders,key=lambda x:x['R2'])
hist={str(a):int(np.sum(wt==a)) for a in sorted(set(wt.tolist()))}
print('order sec',time.time()-t0,'bestRphi random',orders[0],'minR2',ordersR2[0])
out={'K':K.tolist(),'perm':PERM,'D':len(D),'Z':float(w.sum()),'weight_hist':hist,'identity_order':idm,'perm_order':pm,'order_scan_200':{'min_Rphi':orders[0],'min_R2':ordersR2[0],'max_Rphi':orders[-1]},'ranks_MI':{'rankK':k,'rank_first9':rA,'rank_last3':rB,'MI_over_ln7':rA+rB-k,'MI':MI},'gaps':{'Rphi_minus_R2_identity':idm['R_phi']-idm['R2'],'Rphi_minus_R2_perm':pm['R_phi']-pm['R2']}}
with open(os.path.join(OUT,'01_d141_structure.json'),'w') as f:json.dump(out,f,indent=2)
print('hist',hist,'ranks',out['ranks_MI']);print('gaps',out['gaps'])
