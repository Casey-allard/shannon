#!/usr/bin/env python3
"""Phase 45: n12 witness K9gap shear s=[4,2,2]: D/trie metrics, all343 shears, order scan, block MI."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U1=1/(2*math.cos(math.pi/7));TH=7/(1+2*U1);LN=math.log(1/U1);U=U1
K9=np.array([[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]])
K12=np.array([[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]])
D9all=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16);a9=np.sum(D9all!=0,axis=1);w9=(U**a9)
D3=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int16);a3=np.sum(D3!=0,axis=1);L=np.array([1,2,3]);v=np.array([1,1,6])
B3=[tuple(x) for x in D3 if sum(int(x[i])*L[i] for i in range(3))%7==0]
print('D3capLperp',B3)

def phi_vals(ds):
    # functional values d.K9 rows mod7
    return tuple(int((row@ds)%7) for row in K9)

def metrics(ds,weights,n,order=None):
    ds=np.asarray(ds);weights=np.asarray(weights,float)
    if order is not None:ds=ds[:,order]
    Z=float(weights.sum());prob=weights/Z
    C=float(np.sum(prob*prob));aa=np.sum(ds!=0,axis=1).astype(float);E=float(np.sum(prob*aa));target=E*LN
    EC=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n)
    # recursive prefix trie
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
        tot=sum(float(prob[ii]) for ii in ids)
        Cc=sum((sum(float(prob[ii]) for ii in arr)/tot)**2 for arr in bysym.values())
        EC[lev]+=tot*Cc;Elog[lev]+=tot*(-math.log(Cc));Ephi[lev]+=tot*phi(Cc)
        if lev+1<n:
            for arr in bysym.values():rec(arr,lev+1)
    rec(list(range(len(ds))),0)
    RJ=float(-np.sum(np.log(EC))-target);R2=float(np.sum(Elog)-target);Rphi=float(np.sum(Ephi)-target);Rfull=-math.log(C)-target
    return {'D':len(ds),'Z':Z,'C_full':C,'E_a':E,'target':target,'R_J':RJ,'R2':R2,'R_phi':Rphi,'R_full':Rfull,'EC':EC.tolist(),'Elog':Elog.tolist(),'Ephi':Ephi.tolist()}
# K9gap D9zero and functional groups
fvals=np.array([phi_vals(d) for d in D9all]) # tuple to array
zero_mask=np.all((D9all@K9.T)%7==0,axis=1);print('D9zero size',zero_mask.sum())
D9zero=D9all[zero_mask];w9zero=w9[zero_mask];a9zero=a9[zero_mask]
# group by functional f for all D9
groups={f:[] for f in itertools.product(range(7),repeat=3)}
for idx,f in enumerate(map(tuple,fvals.tolist())):groups[f].append(idx)
def D12_for_s(s):
    rows=[];ws=[]
    # d3=0 with D9zero
    for d,w in zip(D9zero,w9zero):rows.append(list(d)+[0,0,0]);ws.append(w)
    # d3=+v for f=-s ; d3=-v for f=s
    for sign,f in [(1,tuple((-x)%7 for x in s)),(-1,tuple(s))]:
        for idx in groups[f]:
            rows.append(list(D9all[idx])+[int(sign*x) for x in v]);ws.append(w9[idx]*(U**3))
    return np.array(rows,dtype=np.int16),np.array(ws)
# verify witness s
t0=time.time();D12,w12=D12_for_s((4,2,2));print('witness D',len(D12),'Z',w12.sum())
res=metrics(D12,w12,12);print('witness metrics',{k:res[k] for k in ['R2','R_phi','R_J','R_full','E_a','target','C_full','Z']})
# K9gap metrics
K9res=metrics(D9zero,w9zero,9);print('K9gap metrics',{k:K9res[k] for k in ['R2','R_phi','R_J','R_full','E_a','target','D']})
# H3 split product D3capLperp
D3L=np.array(B3,dtype=np.int16);w3L=(U**np.sum(D3L!=0,axis=1))
Hres=metrics(D3L,w3L,3);print('H3 metrics',{k:Hres[k] for k in ['R2','R_phi','R_J','R_full','D']},'EC',Hres['EC'])
# all343 shears
allres=[];t1=time.time()
for s in itertools.product(range(7),repeat=3):
    Ds,ws=D12_for_s(s);rr=metrics(Ds,ws,12);allres.append({'s':list(s),'D':rr['D'],'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full'],'EC':rr['EC']})
allres_sorted=sorted(allres,key=lambda x:x['R2']);print('scan sec',time.time()-t1,'best5',[(x['s'],x['D'],x['R2'],x['R_phi']) for x in allres_sorted[:8]])
minphi=min(allres,key=lambda x:x['R_phi']);print('minphi',minphi['s'],minphi['R2'],minphi['R_phi'],minphi['D'])
# neighbors of s422
neigh=[]
for i in range(3):
 for d in range(1,7):
  ss=[4,2,2];ss[i]=(ss[i]+d)%7
  rec=next(x for x in allres if x['s']==ss);neigh.append({'s':ss,'delta':d,'axis':i,'R2':rec['R2'],'R_phi':rec['R_phi'],'D':rec['D']})
print('neighbor min R2',min(x['R2'] for x in neigh))
# order scan: random 500 permutations of witness D12 order
rng=np.random.default_rng(45);orders=[];t2=time.time()
base=metrics(D12,w12,12)
for it in range(500):
    perm=rng.permutation(12);rr=metrics(D12,w12,12,order=perm);orders.append({'perm':[int(x) for x in perm],'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J']})
orders.sort(key=lambda x:x['R2']);best_order=orders[0];minphi_order=min(orders,key=lambda x:x['R_phi']);print('order sec',time.time()-t2,'best R2 order',best_order,'minphi',minphi_order['R_phi'],minphi_order['R2'])
# MI/ranks blocks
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
rankA=rank7(K12[:,:9]);rankB=rank7(K12[:,9:]);k=rank7(K12);MI=(rankA+rankB-k)*math.log(7)
print('rank K12',k,'rankA9',rankA,'rankB3',rankB,'MI',MI,'ln7',math.log(7))
# D weight hist witness and split product
def hist(D):return {str(a):int(np.sum(np.sum(D!=0,axis=1)==a)) for a in sorted(set(np.sum(D!=0,axis=1).tolist()))}
splitD=np.array([list(d)+list(e) for d in D9zero for e in D3L]);splitw=np.array([w*ww for w in w9zero for ww in w3L])
print('hist witness',hist(D12),'split',hist(splitD),'Dsplit',len(splitD))
out={'witness':res,'K9gap_metrics':K9res,'H3_split_metrics':Hres,'split_product':{'D':len(splitD),'Z':float(splitw.sum()),'R2_sum':K9res['R2']+Hres['R2'],'Rphi_sum':K9res['R_phi']+Hres['R_phi'],'EC':K9res['EC']+Hres['EC']},
 'weight_hist_witness':hist(D12),'weight_hist_split':hist(splitD),'D_witness':len(D12),'D_split':len(splitD),
 'all_shears_scan':{'count':len(allres),'seconds':round(time.time()-t1,2),'min_R2':allres_sorted[0],'top10_R2':allres_sorted[:10],'min_Rphi':minphi,'s422_record':next(x for x in allres if x['s']==[4,2,2]),'neighbors':neigh},
 'order_scan':{'count':500,'base':base,'min_R2':best_order,'min_Rphi':minphi_order,'top5':orders[:5]},
 'block_structure':{'rankK12':k,'rank_first9':rankA,'rank_last3':rankB,'dimK':k,'MI_first9_last3':MI,'MI_coeff_ln7':rankA+rankB-k},'seconds':round(time.time()-t0,2)}
with open(os.path.join(OUT,'01_witness_structure.json'),'w') as f:json.dump(out,f,indent=2)
print('total sec',time.time()-t0)
