#!/usr/bin/env python3
r"""Phase44: n15 (a) all2401 rank-1 shears of n12bestR2 to n15, (c) direct K6bestR2+K9bestR2 order swaps."""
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
# bases
n6=[[0,1,0,1,2,3],[1,2,2,0,5,3]]; n9=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
Kstar_ordered=[[0,2,3,1,1,0],[1,5,3,2,0,2]]; base=[Kstar_ordered[0]+[0]*6,Kstar_ordered[1]+[0]*6,[0]*6+Kstar_ordered[0],[0]*6+Kstar_ordered[1]]; order=[6,9,7,0,8,3,4,5,2,11,10,1]
n12=[[r[i] for i in order] for r in base]
D12=T.D_kernel(n12,12); ev12=T.eval_D(D12); print('n12 validate D',len(D12),'R2',ev12['R2'],'Rphi',ev12['R_phi'],flush=True)
out={'n12_validate':{k:ev12[k] for k in ['Dsize','R2','R_phi','R_J']}}
# direct K6bestR2+K9bestR2 rows
rows15=[[0]*9+r if False else None]*0
rows15=[n6[0]+[0]*9,n6[1]+[0]*9,[0]*6+n9[0],[0]*6+n9[1],[0]*6+n9[2]]
D6=T.D_kernel(n6,6); D9=T.D_kernel(n9,9); D15=[]
for a in D6:
    for b in D9: D15.append(tuple(a)+tuple(b))
D15=np.array(D15,dtype=np.int64); w15=U1**np.sum(D15!=0,axis=1); r15=evald(D15,w15,15); print('direct base D',len(D15),'R2',r15['R2'],'Rphi',r15['R_phi'],'RJ',r15['R_J'],'Rfull',r15['R_full'],flush=True); out['direct_base']={'D':len(D15),**{k:r15[k] for k in ['R2','R_phi','R_J','R_full','Ea','C_full','target']}}
# order permutation single-swap hillclimb on direct
t0=time.time(); bestR2=(r15['R2'],list(range(15)),r15); bestPhi=(r15['R_phi'],list(range(15)),r15); curperm=list(range(15)); cur=r15; evals=1
for step in range(6):
    best=(cur['R2'],None,None); bestp=(cur['R_phi'],None,None)
    for a in range(15):
        for b in range(a+1,15):
            pp=curperm[:]; pp[a],pp[b]=pp[b],pp[a]; rr=evald(D15[:,pp],w15,15); evals+=1
            if rr['R2']<best[0]-1e-14: best=(rr['R2'],pp,rr)
            if rr['R_phi']<bestp[0]-1e-14: bestp=(rr['R_phi'],pp,rr)
            if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],pp,rr)
            if rr['R_phi']<bestPhi[0]-1e-14: bestPhi=(rr['R_phi'],pp,rr)
    # choose best R2 improvement; if none break (don't separately hill Rphi)
    if best[1] is None: break
    curperm=best[1]; cur=best[2]; print('perm step',step,'R2',cur['R2'],'Rphi',cur['R_phi'],flush=True)
out['direct_perm']={'evals':evals,'seconds':round(time.time()-t0,1),'best_R2':bestR2[0],'best_R2_perm':bestR2[1],'best_R2_Rphi':bestR2[2]['R_phi'],'best_Rphi':bestPhi[0],'best_Rphi_perm':bestPhi[1],'best_Rphi_R2':bestPhi[2]['R2']}
json.dump(out,open(OUT/'01_partial.json','w'),indent=2)
print('DIRECT PERM DONE',out['direct_perm'],flush=True)
# Family (a): n12 shear box syndrome map
D12box=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int64); wtbox=np.sum(D12box!=0,axis=1); print('D12box',len(D12box),flush=True)
# syndrome code base7 of 4 row dots
syn=np.zeros(len(D12box),dtype=np.int64)
for r in n12: syn=syn*P+((D12box@np.array(r,dtype=np.int64))%P)
groups={}
orderidx=np.argsort(syn,kind='stable'); ss=syn[orderidx]
bounds=np.searchsorted(ss,np.arange(P**4+1))
S=[D12box[orderidx[bounds[c]:bounds[c+1]]] for c in range(P**4)]
Sker=S[0]; print('S sizes kernel',len(Sker),'avg',len(D12box)/(P**4),flush=True)
v=np.array([1,1,6],dtype=np.int64); d3vals=[np.zeros((1,3),dtype=np.int64),v[None,:],((-v)%P)[None,:]]
# prebuild base component d3=0
baseD=Sker.copy(); baseD=np.concatenate([baseD,np.zeros((len(baseD),3),dtype=np.int64)],axis=1); basew=U1**np.sum(baseD!=0,axis=1)
# scan all s in F7^4
t0=time.time(); bestA={'R2':(1e9,None),'R_phi':(1e9,None),'R_J':(1e9,None),'R_full':(1e9,None)}; hist=[]
allres=[]
for idx,s in enumerate(itertools.product(range(P),repeat=4)):
    code_neg=0;code_pos=0
    for d in s: code_neg=code_neg*P+((-d)%P)
    for d in s: code_pos=code_pos*P+d
    A1=S[code_neg]; A2=S[code_pos]
    D=np.concatenate([baseD,np.concatenate([A1,np.tile(d3vals[1],(len(A1),1))],axis=1),np.concatenate([A2,np.tile(d3vals[2],(len(A2),1))],axis=1)],axis=0)
    w=U1**np.sum(D!=0,axis=1); rr=evald(D,w,15)
    allres.append((rr['R2'],rr['R_phi'],rr['R_J'],rr['R_full'],len(D),s))
    for k in bestA:
        if rr[k]<bestA[k][0]: bestA[k]=(rr[k],s,rr[len(D) if False else 'Dsize'])
    if idx%500==0: print('shear',idx,'s',s,'D',len(D),'R2',rr['R2'],'Rphi',rr['R_phi'],'bestR2',bestA['R2'][0],'sec',round(time.time()-t0,1),flush=True)
    if time.time()-t0>60: print('shear time budget60 reached at',idx,flush=True); break
out['n12_shear_scan']={'tested':len(allres),'best':bestA,'seconds':round(time.time()-t0,1),'samples':[(a,b,c,d,e,list(s)) for a,b,c,d,e,s in allres[:0]]}
# keep best witness s and full top few
allres.sort(key=lambda z:z[0]); out['n12_shear_scan']['top_R2']=[{'R2':z[0],'R_phi':z[1],'R_J':z[2],'R_full':z[3],'D':z[4],'s':list(z[5])} for z in allres[:10]]
allres.sort(key=lambda z:z[1]); out['n12_shear_scan']['top_Rphi']=[{'R2':z[0],'R_phi':z[1],'R_J':z[2],'R_full':z[3],'D':z[4],'s':list(z[5])} for z in allres[:5]]
json.dump(out,open(OUT/'01_partial.json','w'),indent=2); print('SHEAR best',bestA,'DONE',flush=True)
