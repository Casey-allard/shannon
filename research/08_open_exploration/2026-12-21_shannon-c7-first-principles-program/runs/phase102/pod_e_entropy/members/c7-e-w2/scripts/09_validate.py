#!/usr/bin/env python3
"""p102-w2 independent validation: factor formula vs direct D30 row sums; physical coordinates."""
import json, numpy as np, struct
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
P100=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase100/pod_e_entropy/members/c7-e-w2/outputs')
m=json.load(open(OUT/'n30_factor_meta.json')); Z=m['Z']
D30=np.load(P100/'D_n30new.npz')['D'].astype(np.int64)%7; wt=np.load(P100/'D_n30new.npz')['wt'].astype(np.int64)
u=m['u']; B21=np.array(m['B21'],dtype=np.int64)%7
f=open(OUT/'n30_factor.bin','rb'); Zb,ub,ps=struct.unpack('<3d',f.read(24)); M0,M1,K0,K1=struct.unpack('<4i',f.read(16))
c0=np.frombuffer(f.read(M0*13),dtype=np.int8).reshape(M0,13)%7; w0=np.frombuffer(f.read(M0*8),dtype=np.float64).copy()
c1=np.frombuffer(f.read(M1*13),dtype=np.int8).reshape(M1,13)%7; w1=np.frombuffer(f.read(M1*8),dtype=np.float64).copy()
y0=np.frombuffer(f.read(K0*6),dtype=np.int8).reshape(K0,6)%7; wy0=np.frombuffer(f.read(K0*8),dtype=np.float64).copy()
y1=np.frombuffer(f.read(K1*6),dtype=np.int8).reshape(K1,6)%7; wy1=np.frombuffer(f.read(K1*8),dtype=np.float64).copy()
w30=u**wt.astype(float)
def factor_num(c,t):
    N0=np.bincount((c0.astype(np.int64)@c)%7,weights=w0,minlength=7)
    N1=np.bincount((c1.astype(np.int64)@c)%7,weights=w1,minlength=7)
    Q0=np.array([N0[(1-s)%7]+N0[(6-s)%7] for s in range(7)]); Q1=np.array([N1[(1-s)%7]+N1[(6-s)%7] for s in range(7)])
    return float(wy0@Q0[(y0@t)%7]+2*wy1@Q1[(y1@t)%7])
def direct_num(c,t):
    v=np.array(m['v'],dtype=np.int64)
    Y=D30[:,:9]; X=D30[:,9:]; y5=Y[:,5]
    Xt=(X-(y5%7)[:,None]*v[None,:])%7
    res=((Xt[:,:13]@c)+(Y[:,:6]@t))%7
    return float(w30[(res==1)|(res==6)].sum())
rng=np.random.default_rng(1020099); checks=[]
maxdiff=0
for it in range(8):
    c=rng.integers(0,7,size=13).astype(np.int64); t=rng.integers(0,7,size=6).astype(np.int64)
    a=factor_num(c,t); b=direct_num(c,t); diff=abs(a-b); maxdiff=max(maxdiff,diff)
    checks.append(dict(it=it,c=c.tolist(),t=t.tolist(),factor=a/Z,direct=b/Z,absdiff=diff))
# all 30 physical coordinates, tau optimized in eval binary (if present) not needed; check direct factor vs direct D30 for physical coords with their tau representation
# physical x coord j (ambient 9..29): c=B21[:,j-9], tau= v_j * y5 -> tvec [0,0,0,0,0,v_j]
# physical y coord j<9: c=0, tau(y)=y_j = y[:6] @ B9[:,j] -> tvec=B9[:,j]
B9=np.array(m['B9'],dtype=np.int64)%7; v=np.array(m['v'],dtype=np.int64)
phys=[]
for j in range(30):
    if j<9:
        c=np.zeros(13,dtype=np.int64); t=B9[:,j]%7
    else:
        k=j-9; c=B21[:,k]%7; t=np.zeros(6,dtype=np.int64); t[5]=v[k]%7
    a=factor_num(c,t); b=direct_num(c,t); d=abs(a-b); maxdiff=max(maxdiff,d)
    phys.append(dict(j=j,P1=a/Z,absdiff=d))
out=dict(note='factor_num uses factorized tables; direct_num sums all 355543 D30 rows; both use float64; normalized by Z.',Z=Z,max_absdiff=maxdiff,random=checks,physical=phys,
         physical_best=max(phys,key=lambda r:r['P1']))
(OUT/'09_validate.json').write_text(json.dumps(out,indent=1))
print('max_absdiff',maxdiff,'physical best',out['physical_best'])
