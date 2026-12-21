import sys, os, numpy as np, json, math
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from fast_entropy import energy, features, U1
CAMPAIGN = [q for q in HERE.parents if (q/'runs'/'phase8').is_dir()][0]
sys.path.insert(0, str(CAMPAIGN/'runs/phase8/pod_e_entropy/members/c7-e-w1/scripts'))
import entropy_lib as EL
rng = np.random.default_rng(0)
for n,s in [(1,U1),(2,0.58),(3,0.6)]:
    p = rng.random(7**n); p/=p.sum()
    Wd = EL.tensor_W(s,n)
    e_dense = float(p @ Wd @ p)
    e_fast = energy(p,s,n)
    f_fast = features(p,s,n,m=e_fast)
    f_dense = EL.features(p,s,n)
    print(f"n={n} s={s}: energy dense={e_dense:.12f} fast={e_fast:.12f} diff={abs(e_dense-e_fast):.3e}")
    print("   fast keys m,H,qx,E,c:", f_fast['m'],f_fast['H'],f_fast['qx'],f_fast['E'],f_fast['c'])
    print("   dense     m,H,qx,E,Delta:", f_dense['m'],f_dense['H'],f_dense['qx'],f_dense['E'],f_dense['Delta'])
    print("   E diff", abs(f_fast['E']-f_dense['E']), "Iq diff", abs(f_fast['Iq']-f_dense['Iq']))
