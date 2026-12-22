#!/usr/bin/env python3
"""Phase 46: D171 n12 record structure; row3=a e_j+L scans, EC/MI comparison."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U=1/(2*math.cos(math.pi/7));TH=7/(1+2*U);LN=math.log(1/U)
K9orig=np.array([[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]])
swap=[0,1,2,4,3,5,6,7,8];K9=K9orig[:,swap];s=[4,2,2];L=np.array([1,2,3])
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16);a9=np.sum(D9!=0,axis=1);w9=U**a9
D3=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int16);a3=np.sum(D3!=0,axis=1)
# group by functional f=d.K9 rows
fvals=[tuple(int((row@d)%7) for row in K9) for d in D9]
groups={}
for idx,f in enumerate(fvals):groups.setdefault(f,[]).append(idx)
# cache indices by f and coordinate value
gcoord={}
for f,idxs in groups.items():
 for j in range(9):
  for val in (0,1,6):
   arr=[i for i in idxs if int(D9[i,j])==val]
   if arr:gcoord[(f,j,val)]=arr
# d3 data
d3list=[tuple(int(x) for x in d) for d in D3];ldot=[sum(d[i]*int(L[i]) for i in range(3))%7 for d in d3list];a3list=[int(a) for a in a3]
print('groups sizes random',len(groups),len(gcoord))

def metrics(ds,weights,n=12):
 ds=np.asarray(ds);weights=np.asarray(weights,float);Z=float(weights.sum());prob=weights/Z;C=float(np.sum(prob*prob));aa=np.sum(ds!=0,axis=1).astype(float);E=float(np.sum(prob*aa));target=E*LN;EC=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n)
 def phi(Cc):
  Cc=max(1/7,min(1.0,Cc));best=float('inf')
  for m in range(1,8):
   if abs(Cc-1/m)<1e-12:best=min(best,math.log(m))
   if m==1:continue
   for k in range(1,m):
    var=Cc/m-1/(m*m)
    if var<-1e-14:continue
    d=math.sqrt(max(0,var)/(k/m*(1-k/m)));A=1/m-(k/m)*d;B=1/m+(1-k/m)*d
    if A<-1e-12 or B<-1e-12:continue
    A=max(0,A);B=max(0,B);H=0
    if B>0:H-=k*B*math.log(B)
    if A>0:H-=(m-k)*A*math.log(A)
    best=min(best,H)
  return best
 def rec(ids,lev):
  bysym={}
  for ii in ids:
   sym=int(ds[ii,lev]);bysym.setdefault(sym,[]).append(ii)
  tot=sum(float(prob[ii]) for ii in ids);Cc=sum((sum(float(prob[ii]) for ii in arr)/tot)**2 for arr in bysym.values());EC[lev]+=tot*Cc;Elog[lev]+=tot*(-math.log(Cc));Ephi[lev]+=tot*phi(Cc)
  if lev+1<n:
   for arr in bysym.values():rec(arr,lev+1)
 rec(list(range(len(ds))),0)
 RJ=float(-np.sum(np.log(EC))-target);R2=float(np.sum(Elog)-target);Rphi=float(np.sum(Ephi)-target);Rfull=-math.log(C)-target
 return {'D':len(ds),'Z':Z,'E_a':E,'target':target,'C_full':C,'R2':R2,'R_phi':Rphi,'R_J':RJ,'R_full':Rfull,'EC':EC.tolist(),'Elog':Elog.tolist(),'Ephi':Ephi.tolist()}

def build_D(a,j,b=None,k=None):
 rows=[];ws=[]
 inva=pow(a%7,-1,7) if a%7 else None
 for di,d in enumerate(d3list):
  ld=ldot[di];d30=d[0];f=tuple((-d30*s[t])%7 for t in range(3))
  if b is None:
   if a%7==0:
    if ld!=0:continue
    for idx in groups.get(f,[]):rows.append(list(D9[idx])+[int(x) for x in d]);ws.append(w9[idx]*(U**a3list[di]))
   else:
    vd=(-ld*inva)%7
    if vd not in (0,1,6):continue
    for idx in gcoord.get((f,j,vd),[]):rows.append(list(D9[idx])+[int(x) for x in d]);ws.append(w9[idx]*(U**a3list[di]))
  else:
   for vj in (0,1,6):
    for vk in (0,1,6):
     if (a*vj+b*vk+ld)%7!=0:continue
     ids=gcoord.get((f,j,vj),[])
     if k is not None:ids=[i for i in ids if int(D9[i,k])==vk]
     for idx in ids:rows.append(list(D9[idx])+[int(x) for x in d]);ws.append(w9[idx]*(U**a3list[di]))
 return np.array(rows,dtype=np.int16),np.array(ws)

# base and controls
D0,w0=build_D(0,6);m0=metrics(D0,w0);print('pure shear/swapped base',m0['D'],m0['Z'],m0['R2'],m0['R_phi'],m0['E_a'],m0['target'])
Db,wb=build_D(5,6);mb=metrics(Db,wb);print('edit base a5 j6',mb['D'],mb['Z'],mb['R2'],mb['R_phi'],mb['E_a'],mb['target'],mb['R_J'],mb['R_full'],mb['C_full'])
# single-entry scan a,j
single=[];t0=time.time()
for j in range(9):
 for a in range(1,7):
  D,w=build_D(a,j);r=metrics(D,w);single.append({'a':a,'j':j,'D':r['D'],'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'E_a':r['E_a'],'target':r['target']})
single.sort(key=lambda x:x['R2']);print('single scan',len(single),'sec',time.time()-t0,'top6',single[:6])
# two-entry additional entries b,k around a=5,j=6
double=[];t1=time.time()
for k in range(9):
 if k==6:continue
 for b in range(1,7):
  D,w=build_D(5,6,b,k);r=metrics(D,w);double.append({'a':5,'j':6,'b':b,'k':k,'D':r['D'],'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J']})
double.sort(key=lambda x:x['R2']);print('double scan',len(double),'sec',time.time()-t1,'top6',double[:6])
# MI/ranks K12
K12=np.array([[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]])
def rank7(M):
 M=np.array(M,dtype=int)%7;r=0
 for c in range(M.shape[1]):
  piv=None
  for i in range(r,M.shape[0]):
   if M[i,c]%7:piv=i;break
  if piv is None:continue
  M[[r,piv]]=M[[piv,r]];inv=pow(int(M[r,c]),-1,7);M[r]=M[r]*inv%7
  for i in range(M.shape[0]):
   if i!=r and M[i,c]%7:M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
  if r==M.shape[0]:break
 return r
rA=rank7(K12[:,:9]);rB=rank7(K12[:,9:]);k=rank7(K12);Ksw=np.array([list(K9[0])+[4,0,0],list(K9[1])+[2,0,0],list(K9[2])+[2,0,0],[0]*9+[1,2,3]])
rswA=rank7(Ksw[:,:9]);rswB=rank7(Ksw[:,9:]);ksw=rank7(Ksw)
hist=lambda D: {str(a):int(np.sum(np.sum(D!=0,axis=1)==a)) for a in sorted(set(np.sum(D!=0,axis=1).tolist()))}
out={'base_pure_shear_swapped':m0,'D171_base':mb,'single_scan':single,'double_scan':double,'rankMI':{'K12_rank':k,'rank_first9':rA,'rank_last3':rB,'MI_over_ln7':rA+rB-k,'swapped_before_rank':ksw,'before_rankA':rswA,'before_rankB':rswB,'before_MI_over_ln7':rswA+rswB-ksw},'hist_base':hist(Db),'hist_pure':hist(D0),'seconds':round(time.time()-t0,2)}
with open(os.path.join(OUT,'01_d171_structure.json'),'w') as f:json.dump(out,f,indent=2)
print('ranks',out['rankMI']);print('hist base',out['hist_base']);print('hist pure',out['hist_pure'])
