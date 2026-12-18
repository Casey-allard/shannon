import numpy as np, os, itertools
import w3_search as ws, w3_mixed as wm
words=ws.load_words()
d,k=5,4
# my blurred init pidx=0
p0_my=ws.blurred_init(np.array(words[d]),d,k,0,blur=0.04)

# exact copy of record build_blurred_IS
def coords_to_vec(coords,d,q=7):
    p=np.zeros(q**d); idx=np.zeros(len(coords),dtype=np.int64)
    for ax in range(d): idx=idx*q+(coords[:,ax]%q)
    p[idx]=1.0/len(coords); return p
def build_blurred_IS(coords,d,k,perm_idx):
    all_axes=list(range(d)); combos=list(itertools.combinations(all_axes,k))
    q_axes=combos[perm_idx]; l_axes=[a for a in all_axes if a not in q_axes]
    perm=l_axes+list(q_axes); c_perm=coords[:,perm]
    p_base=coords_to_vec(c_perm,d); p_blur=p_base.copy()
    for pt in c_perm:
        for ax in range(d-k):
            for dx in (-1,1):
                nb=pt.copy(); nb[ax]=(nb[ax]+dx)%7
                flat=0
                for a in range(d): flat=flat*7+int(nb[a])
                p_blur[flat]+=0.04/(len(c_perm)*(d-k))
    p_blur/=p_blur.sum(); return p_blur
p0_rec=build_blurred_IS(np.array(words[d]),d,k,0)
print("init same?",np.max(np.abs(p0_my-p0_rec)), p0_my.sum(),p0_rec.sum())
# check apply_mixed roll vs tensordot
L=np.zeros((7,7)); Q=np.zeros((7,7))
for i in range(7):
    L[i,i]=1; L[i,(i+1)%7]=wm.U1; L[i,(i-1)%7]=wm.U1
    Q[i,i]=1; Q[i,(i+1)%7]=1.0; Q[i,(i-1)%7]=1.0
def apply_td(p,d,k):
    X=p.reshape((7,)*d)
    for ax in range(d):
        M=L if ax<d-k else Q
        X=np.tensordot(M,X,axes=([1],[ax])); X=np.moveaxis(X,0,ax)
    return X.reshape(-1)
rng=np.random.default_rng(0); pr=rng.random(7**d); pr/=pr.sum()
print("apply compare",np.max(np.abs(apply_td(pr,d,k)-wm.apply_mixed(pr.reshape((7,)*d),d,k).reshape(-1))))
# record polish code copy
def polish_rec(p0,d,k,beta=1.0,max_iter=1500):
    p=np.maximum(p0.copy(),0); p/=p.sum(); N=7**d
    for it in range(max_iter):
        g=apply_td(p,d,k); E=float(np.dot(p,g)); gmin=float(g.min())
        if E-gmin<1e-15: break
        if it%25==0 and it>0:
            j=int(np.argmin(g)); num=E-g[j]; den=E-2*g[j]+1
            if num>0 and den>0:
                t=min(1.0,num/den); p=(1-t)*p; p[j]+=t; continue
        sh=max(0.0,-gmin+1e-9); p=p*(E+sh)/(g+sh); p/=p.sum()
    return 1/E,p
v,p=polish_rec(p0_rec,d,k)
print("record-style polish from pidx0:",v)
v2,p2=ws.local_solve(p0_my,d,k)[:2]
print("my local_solve from pidx0:",1/v2)
