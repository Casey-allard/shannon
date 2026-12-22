#!/usr/bin/env python3
"""Coset-only BnB data for C_+ (weight u^{wt x}), reduced mod minimal polynomial identity Cw=Z21.
If max_{t,sigma} good_C/Cw <= p*, then n24new p_+ <= p* (using n21 D21 bound <=p*).
Rows depth in coords [sigma,t0..t12]; q = u^{wt x}/Cw = 2u^w/(2 Cw): pass Z=2*Cw."""
exec(open(__file__.replace('03_coset_bnb.py','02_build_bnb24.py')).read().split("# extended rows")[0])
# prefix up to before adding rows; we have Np,z,lamD,wtp,B,Lf,Xc,wc,lamC,x0 etc.
Zarg=2*float(Cw) if False else None
# exact Decimal Cw = Z21
from decimal import Decimal,getcontext
getcontext().prec=120
import sys
sys.argv=[sys.argv[0]]
# recompute Cw float from Z21 identity
Zarg=2*Z21
rowsAt={k:[] for k in range(1,15)}
def addrow(ext,wt):
    nz=np.flatnonzero(ext); k=int(nz.max())+1 if len(nz) else 0
    rowsAt[k].append((ext[:k].tolist(),int(wt)))
for i in range(len(Xc)):
    ext=np.zeros(14,dtype=np.int64); ext[0]=1; ext[1:]=lamC[i]
    addrow(ext,wc[i])
with open(OUT/'bib_n24coset.txt','w') as fh:
    fh.write(f"n24coset 14 {len(Xc)} 0\n\n")
    fh.write(" ".join(str(len(rowsAt[k])) for k in range(1,15))+"\n")
    for k in range(1,15):
        for lam,w in rowsAt[k]: fh.write(" ".join(str(x) for x in lam)+" "+str(w)+"\n")
theta=1.0-0.526047541800843515323827385989659804076866996857
meta=dict(name='n24coset',d=14,N=len(Xc),theta=repr(theta),Zarg=repr(Zarg),Cw=repr(Z21),depth_counts=[len(rowsAt[k]) for k in range(1,15)],qsum=float(sum(2*float(f['u'])**int(w) for _,w in sum(rowsAt.values(),[]))/Zarg))
(OUT/'bib_n24coset_meta.json').write_text(json.dumps(meta,indent=1))
print('coset depth counts',meta['depth_counts'],'theta',theta,'qsum',meta['qsum'])
