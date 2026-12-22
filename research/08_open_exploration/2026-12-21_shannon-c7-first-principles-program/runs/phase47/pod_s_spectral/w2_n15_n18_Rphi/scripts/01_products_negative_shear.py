#!/usr/bin/env python3
r"""Phase47 Rphi n15/n18 products, orders, negative n12->n15 shear scan."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def evald(D,w,n):
    w=np.asarray(w,float); w=w/w.sum(); mlen=len(w); code=np.zeros(mlen,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
    for i in range(n):
        pref=code; digit=D[:,i]; pair=pref*7+digit
        upref,invpref=np.unique(pref,return_inverse=True); masspref=np.bincount(invpref,weights=w)
        upair,invpair=np.unique(pair,return_inverse=True); masspair=np.bincount(invpair,weights=w)
        jpair=np.searchsorted(upref,upair//7)
        grp=(masspair/np.maximum(masspref[jpair],1e-300))**2
        Csum=np.bincount(jpair,weights=grp,minlength=len(upref)); Csum=np.clip(Csum,1.0/7.0,1.0)
        EC.append(float(np.sum(masspref*Csum))); Eneg.append(float(np.sum(masspref*(-np.log(Csum)))))
        ph=np.array([T.phi(round(float(c),11)) for c in Csum]); Ephi.append(float(np.sum(masspref*ph)))
        code=pair
    target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); eC=np.array(EC)
    return {'Dsize':mlen,'R2':float(np.sum(Eneg)-target),'R_phi':float(np.sum(Ephi)-target),'R_J':-float(np.sum(np.log(eC)))-target,'R_full':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'C_full':float(np.sum(w*w))}
def kern(rows,n):
    # enumerate ternary kernel of rows via mask
    D=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int64); mask=np.ones(len(D),bool)
    for r in rows: mask &= ((D@np.array(r,dtype=np.int64))%P)==0
    return D[mask]
n6min=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64)  # Rphi-min orbit1 basis
n9phi=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
K12neg=np.array(json.load(open(root/'phase46/pod_s_spectral/w2_K9_mut_shears/outputs/02_verified_negative.json'))['verified_negative_R2']['K12_rows'],dtype=np.int64)
D6=kern(n6min,6); D9=kern(n9phi,9); D12n=kern(K12neg,12)
out={'validated':{}}
for nm,K,D in [('n6_Rphimin',n6min,D6),('n9_bestRphi',n9phi,D9),('n12_negative_R2',K12neg,D12n)]:
    w=U1**np.sum(D!=0,axis=1); rr=evald(D,w,K.shape[1]); out['validated'][nm]={'D':len(D),'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full'],'Ea':rr['Ea']}; print(nm,len(D),rr['R2'],rr['R_phi'],flush=True)
def productD(A,B):
    return np.array([np.concatenate([a,b]) for a in A for b in B],dtype=np.int64)
# n15 n6min x n9phi
D15=productD(D6,D9); w15=U1**np.sum(D15!=0,axis=1); r15=evald(D15,w15,15)
print('n15 product D',len(D15),'R2',r15['R2'],'Rphi',r15['R_phi'],flush=True)
out['n15_product']={'D':len(D15),**{k:r15[k] for k in ['R2','R_phi','R_J','R_full','Ea','target','C_full']},'expected_Rphi_sum':.296847404346+.429682791149,'expected_R2_sum':.171954789949563+.2614514876514804}
# n18 products
D6cube=productD(productD(D6,D6),D6); w=U1**np.sum(D6cube!=0,axis=1); r6c=evald(D6cube,w,18)
D9sq=productD(D9,D9); w=U1**np.sum(D9sq!=0,axis=1); r9s=evald(D9sq,w,18)
Dneg6=productD(D12n,D6); w=U1**np.sum(Dneg6!=0,axis=1); rn6=evald(Dneg6,w,18)
print('n18 D6^3',len(D6cube),r6c['R2'],r6c['R_phi'],'D9^2',len(D9sq),r9s['R2'],r9s['R_phi'],'n12neg+n6',len(Dneg6),rn6['R2'],rn6['R_phi'],flush=True)
out['n18_products']={'n6min_cubed':{'D':len(D6cube),**{k:r6c[k] for k in ['R2','R_phi','R_J','R_full','Ea']}},'n9phi_squared':{'D':len(D9sq),**{k:r9s[k] for k in ['R2','R_phi','R_J','R_full','Ea']}},'n12negative_plus_n6min':{'D':len(Dneg6),**{k:rn6[k] for k in ['R2','R_phi','R_J','R_full','Ea']}}}
# order single-swap hillclimb on n18 n9phi^2 and n15 product (track Rphi & R2)
def order_search(D,n,obj,maxsteps=4,label=''):
    w=U1**np.sum(D!=0,axis=1); base=evald(D,w,n); cur=base; perm=list(range(n)); best=(base[obj],perm,base); ev=0; t0=time.time()
    for step in range(maxsteps):
        b=(cur[obj],None,None)
        for a in range(n):
            for bb in range(a+1,n):
                pp=perm[:]; pp[a],pp[bb]=pp[bb],pp[a]; rr=evald(D[:,pp],w,n); ev+=1
                if rr[obj]<b[0]-1e-14: b=(rr[obj],pp,rr)
                if rr[obj]<best[0]-1e-14: best=(rr[obj],pp,rr)
        if b[1] is None: break
        perm=b[1]; cur=b[2]
    return base,{'evals':ev,'seconds':round(time.time()-t0,2),'best_value':best[0],'best_perm':best[1],'R2_at_best':best[2]['R2'],'Rphi_at_best':best[2]['R_phi']}
b15,o15=order_search(D15,15,'R_phi',4)
b18,o18=order_search(D9sq,18,'R_phi',3)
print('orders n15',o15,'n18',o18,flush=True)
out['order_searches']={'n15_product_Rphi':o15,'n18_n9phi2_Rphi':o18}
json.dump(out,open(OUT/'01_products.json','w'),indent=2)
# shear scan negative n12 -> n15 all2401 s
D12box=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int64); syn=np.zeros(len(D12box),dtype=np.int64)
for r in K12neg: syn=syn*P+((D12box@np.array(r,dtype=np.int64))%P)
orderidx=np.argsort(syn,kind='stable'); ss=syn[orderidx]; bounds=np.searchsorted(ss,np.arange(P**4+1)); S=[D12box[orderidx[bounds[c]:bounds[c+1]]] for c in range(P**4)]
v=np.array([1,1,6],dtype=np.int64); d3vals=[np.zeros((1,3),dtype=np.int64),v[None,:],((-v)%P)[None,:]]; baseD=np.concatenate([S[0],np.zeros((len(S[0]),3),dtype=np.int64)],axis=1)
t0=time.time(); bestR2=(1e9,None); bestPhi=(1e9,None); rows=[]
for idx,s in enumerate(itertools.product(range(P),repeat=4)):
    cneg=0;cpos=0
    for d in s: cneg=cneg*P+((-d)%P)
    for d in s: cpos=cpos*P+d
    A1=S[cneg]; A2=S[cpos]; D=np.concatenate([baseD,np.concatenate([A1,np.tile(d3vals[1],(len(A1),1))],axis=1),np.concatenate([A2,np.tile(d3vals[2],(len(A2),1))],axis=1)],axis=0)
    w=U1**np.sum(D!=0,axis=1); rr=evald(D,w,15)
    if rr['R2']<bestR2[0]: bestR2=(rr['R2'],list(s),rr['R_phi'],rr['R_J'],rr['R_full'],len(D))
    if rr['R_phi']<bestPhi[0]: bestPhi=(rr['R_phi'],list(s),rr['R2'],rr['R_J'],rr['R_full'],len(D))
    rows.append((rr['R_phi'],rr['R2'],list(s),len(D)))
    if idx%800==0: print('shear neg',idx,'Rphi',rr['R_phi'],'R2',rr['R2'],'bestPhi',bestPhi[0],'sec',round(time.time()-t0,1),flush=True)
rows.sort(key=lambda z:z[0]); out['neg_n12_shear_scan']={'tested':len(rows),'seconds':round(time.time()-t0,1),'best_Rphi':bestPhi,'best_R2':bestR2,'top_Rphi':[{'R_phi':a,'R2':b,'s':s,'D':d} for a,b,s,d in rows[:10]]}
json.dump(out,open(OUT/'01_products.json','w'),indent=2); print('SHEAR NEG bestPhi',bestPhi,'bestR2',bestR2,'DONE',flush=True)
