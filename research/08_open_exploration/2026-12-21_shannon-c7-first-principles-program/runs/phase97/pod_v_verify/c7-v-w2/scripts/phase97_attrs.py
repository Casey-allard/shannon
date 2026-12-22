from decimal import Decimal,getcontext
import numpy as np,json,itertools,sys,time
getcontext().prec=180; sys.setrecursionlimit(20000)
r='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/'
D=json.load(open('outputs/exact_closure_eps10000.json')); nodes=D['nodes']; sb=D['states_best']
ext=json.load(open(r+'phase95/pod_v_verify/c7-v-w2/outputs/cand8_extract.json')); KB={int(e['B']):np.array(e['K_B'],dtype=np.int64)%7 for e in ext.values()}
def enum(K):
 n=K.shape[1]; X=np.array(list(itertools.product((-1,0,1),repeat=n)),dtype=np.int8); return X[np.all((X.astype(np.int64)@K.T)%7==0,axis=1)]
def mitm(K):
 K=np.asarray(K,dtype=np.int64)%7; rr,n=K.shape; nL=n//2; nR=n-nL; XL=np.array(list(itertools.product((-1,0,1),repeat=nL)),dtype=np.int8); XR=np.array(list(itertools.product((-1,0,1),repeat=nR)),dtype=np.int8); SL=(XL.astype(np.int64)@K[:,:nL].T)%7; SR=(XR.astype(np.int64)@K[:,nL:].T)%7; pows=7**np.arange(rr,dtype=np.int64); codeR=SR@pows; need=(((-SL)%7)@pows); order=np.argsort(codeR); cRs=codeR[order]; XRs=XR[order]; uq,starts,cnts=np.unique(cRs,return_index=True,return_counts=True); pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); li=np.nonzero(valid)[0]; cr=cnts[pv[li]]; total=int(cr.sum()); repL=np.repeat(li,cr); off=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); st=np.repeat(starts[pv[li]],cr); return np.concatenate([XL[repL],XRs[st+off]],axis=1).astype(np.int8)
K12=np.array(json.load(open(r+'phase95/pod_s_spectral/w2_n12_coset_spectrum/outputs/01_n12_coset_spectrum.json'))['K12_rows'],dtype=np.int64)
D21=np.load(r+'phase94/pod_v_verify/c7-v-w2/outputs/cand_coset_zero_indep.npy'); D21p=np.load(r+'phase94/pod_v_verify/c7-v-w2/outputs/cand_coset_plus_indep.npy'); D21m=np.load(r+'phase94/pod_v_verify/c7-v-w2/outputs/cand_coset_minus_indep.npy')
D3=enum(KB[3]); D15=mitm(KB[15]); D18=mitm(KB[18]); D9=enum(KB[27][6:,18:]); X12=np.array(list(itertools.product((-1,0,1),repeat=12)),dtype=np.int8); S12=(X12.astype(np.int64)@K12.T)%7; codes12=S12@(7**np.arange(4,dtype=np.int64)); D12z=X12[codes12==0]; D12p=X12[codes12==686]; D12m=X12[codes12==1715]
fa=json.load(open(r+'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json')); D6=enum(np.array(fa['n6_K6min_D11']['K_rows'],dtype=np.int64))
D={3:D3,6:D6,9:D9,12:D12z,15:D15,18:D18,21:D21}; Acos={'n21':[D21,D21p,D21m],'n12':[D12z,D12p,D12m]}
u=Decimal("0.5549581320873711914221948")
for _ in range(150):
 f=u*u*u-2*u*u-u+1; fp=3*u*u-4*u-1; nx=u-f/fp
 if nx==u: break
 u=nx
w=[u**k for k in range(61)]
def qvec(arr):
 wt=np.count_nonzero(arr,axis=1); Z=sum((w[int(k)] for k in wt),Decimal(0)); return [sum((w[int(k)] for k in wt[arr[:,j]!=0]),Decimal(0))/Z for j in range(arr.shape[1])]
q={'n21':(qvec(D21),qvec(D21p)),'n12':(qvec(D12z),qvec(D12p))}
attrs={}
for n in [3,6,9,12,15,18,21]:
 arr=D[n]; wt=np.count_nonzero(arr,axis=1); Z=sum((w[int(k)] for k in wt),Decimal(0)); pnzs=[sum((w[int(k)] for k in wt[arr[:,j]!=0]),Decimal(0))/Z for j in range(arr.shape[1])]; j=int(max(range(len(pnzs)),key=lambda k:pnzs[k])); col=arr[:,j]
 attrs[n]={'n':n,'rank':{3:1,6:2,9:3,12:4,15:5,18:6,21:7}[n],'Dlen':int(len(arr)),'j':j,'c0':int(np.sum(col==0)),'cp':int(np.sum(col==1)),'cm':int(np.sum(col==-1)),'pmax':pnzs[j],'op':'atom'}
cc={}
for A in ['n21','n12']:
 cc[A]=[]
 for arr in Acos[A]:
  sts=[]
  for k in range(arr.shape[1]):
   col=arr[:,k]; sts.append({'c0':int(np.sum(col==0)),'cp':int(np.sum(col==1)),'cm':int(np.sum(col==-1))})
  cc[A].append(sts)
sizes={'n21':(7721,7517,7517),'n12':(153,149,149)}
def H(A,p):
 q0,qt=q[A]; best=Decimal(-1); arg=-1
 for k in range(len(q0)):
  v=(Decimal(1)-p)*q0[k]+p*qt[k]
  if v>best: best=v; arg=k
 return (best if best>p else p),arg,best
memo={0:None}
def rec(i):
 if i in memo: return memo[i]
 op=nodes[i]
 if op[0]=='atom':
  a=dict(attrs[int(op[1])]); a['node_id']=i; memo[i]=a; return a
 if op[0]=='add':
  id1,id2=int(op[1]),int(op[2]); a1=rec(id1); a2=rec(id2)
  if a1['pmax']>=a2['pmax']: chosen=a1; other=a2; j=a1['j']
  else: chosen=a2; other=a1; j=a1['n']+a2['j']
  a={'n':a1['n']+a2['n'],'rank':a1['rank']+a2['rank'],'Dlen':a1['Dlen']*a2['Dlen'],'j':j,'c0':chosen['c0']*other['Dlen'],'cp':chosen['cp']*other['Dlen'],'cm':chosen['cm']*other['Dlen'],'pmax':chosen['pmax'],'node_id':i,'op':'add','children':[id1,id2]}; memo[i]=a; return a
 if op[0]=='f2':
  A=op[1]; cid=int(op[2]); b=rec(cid); p=b['pmax']; pnew,arg,bestx=H(A,p); sizesA=sizes[A]
  if bestx<=p:
   c0=b['c0']*sizesA[0]; cp=b['cp']*sizesA[1]; cm=b['cm']*sizesA[2]; j=b['j']; pm=b['pmax']; chosen='B'
  else:
   j=b['n']+arg; c0=cp=cm=0; sts=cc[A]
   for key,ic in [('c0',0),('cp',1),('cm',2)]:
    cnt=b[key]; st=sts[ic][arg]; c0+=cnt*st['c0']; cp+=cnt*st['cp']; cm+=cnt*st['cm']
   pm=pnew; chosen='A'
  Dlen=c0+cp+cm; expected=b['c0']*sizesA[0]+(b['cp']+b['cm'])*sizesA[1]
  a={'n':b['n']+int(A[1:]),'rank':b['rank']+{21:7,12:4}[int(A[1:])],'Dlen':Dlen,'j':j,'c0':c0,'cp':cp,'cm':cm,'pmax':pm,'node_id':i,'op':'f2','children':[cid],'A':A,'argk':arg,'chosen':chosen,'Dcheck':Dlen==expected}; memo[i]=a; return a
 raise ValueError(op)
bad=[]; outbest={}; t0=time.time()
for n,st in sb.items():
 a=rec(int(st['node_id'])); outbest[n]={'R':st['R'],'pmax':str(a['pmax']),'rank':st['rank'],'D':a['Dlen'],'j':a['j'],'c0':a['c0'],'cp':a['cp'],'cm':a['cm'],'op':a['op'],'node_id':int(st['node_id']),'chosen':a.get('chosen'),'Dcheck':a.get('Dcheck',True)}
 if abs(Decimal(st['pmax'])-a['pmax'])>Decimal('1e-100') or a['rank']!=st['rank'] or a.get('Dcheck') is False: bad.append((n,str(st['pmax'])[:40],str(a['pmax'])[:40],a.get('Dcheck')))
print('attrs sec',time.time()-t0,'bad',bad[:10],'nbad',len(bad))
for n,exp in [(45,172312299),(54,8791677369),(57,32345284499),(60,118867596917),(63,443581757513),(66,1330745272539),(69,5586777055099),(72,20466715513399),(24,22755),(33,1158705)]: print('known D',n,outbest[str(n)]['D'],exp,outbest[str(n)]['D']==exp)
with open('outputs/phase97_all_record_attrs_10000.json','w') as f: json.dump(outbest,f,indent=2)
with open('outputs/phase97_new_records_gt300_attrs.json','w') as f: json.dump({str(n):outbest[str(n)] for n in range(303,10001,3)},f,indent=2)
for n in [303,600,900,1200,3000,6000,9000,9999]: print('NEWATTR',n,outbest[str(n)])
