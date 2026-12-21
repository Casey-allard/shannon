import math, numpy as np
import explore_local as E
rng=np.random.default_rng(777); E.rng=rng
worst1=1e9; worst2=1e9; worst3=1e9; cnt=0
for it in range(30000):
    H,As=E.sample_local()
    ok=np.linalg.eigvalsh(H).min()>=-1e-10
    for A in As:
        ok=ok and np.linalg.eigvalsh(E.herm(A)).min()>=-1e-9 and np.linalg.eigvalsh(E.herm(H-A)).min()>=-1e-8
    if not ok: continue
    Hh=E.psd_sqrt(H)
    for A in As:
        Ah=E.psd_sqrt(A)
        x=float(np.trace(Hh@Ah).real)
        norm2=float(np.linalg.norm(A,'fro'))
        # candidate x - norm2 >=0?
        worst1=min(worst1, x-norm2)
        # candidate x^2 - Tr(A^2) >=0
        worst2=min(worst2, x*x-norm2*norm2)
        # candidate x - Tr(A)=?
        worst3=min(worst3, x-float(np.trace(A).real))
        cnt+=1
print("count",cnt,"worst x-||A||_2",worst1,"worst x^2-TrA2",worst2,"worst x-TrA",worst3)
# also test F^2-u more broadly including block Schur sampler from old? current sampler general enough
w=1e9; wf=1e9
for it in range(30000):
    H,As=E.sample_local(); 
    ok=np.linalg.eigvalsh(H).min()>=-1e-10
    for A in As:
        ok=ok and np.linalg.eigvalsh(E.herm(A)).min()>=-1e-9 and np.linalg.eigvalsh(E.herm(H-A)).min()>=-1e-8
    if not ok: continue
    z=E.quant(H,As)
    w=min(w,z['F']*z['F']-z['u'])
    # candidate F >= sqrt(s)? no. F^2 >= s*? ; test F^2 >= u + (s-u)^2/rho?
print("min F^2-u",w)
