import sys, math
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier')
import numpy as np
import importlib.util
spec=importlib.util.spec_from_file_location("bck","/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier/w1_bck_type_lp.py")
bck=importlib.util.module_from_spec(spec); spec.loader.exec_module(bck)
THETA=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))

# exact-size-Delsarte min P_pass from previous script (recompute via qpsi_cert)
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert')
from qpsi_lib import build_K, edge_mask
from scipy.optimize import linprog
ALPHA={1:3,2:10,3:33,4:108}
def minPpass(d):
    ex=build_K(d, exact=True); ty=ex['types']; N=np.array(ex['N'],float); ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0)
    K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty); n=len(ty)
    Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
    passband=np.array([t[3]==0 for t in ty])
    c=np.zeros(n)
    for m in range(n):
        if passband[m]: c += N[m]*phi[m]/7**d
    A_ub=-phi[Drows]; b_ub=np.zeros(len(Drows))
    A_eq=np.vstack([np.eye(n)[i0], np.ones((1,n))]); b_eq=np.array([1.0,float(ALPHA[d])])
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    res=linprog(c,A_ub=A_ub,b_ub=b_ub,A_eq=A_eq,b_eq=b_eq,bounds=bounds,method='highs')
    return res.fun
epsgrid=[0,1e-6,1e-5,1e-4,1e-3,3e-3,1e-2,3e-2,0.1,0.3,1.0,3.0]
for d in (1,2,3,4):
    th=THETA**d
    p1=minPpass(d); Pb=1-p1
    vals=[]
    for ep in epsgrid:
        M,_ ,_ = bck.max_fhat0(d, ep, Q=7) if ep>0 else (bck.max_fhat0(d,0.0,Q=7)[0],None,None)
        V=7**d*(1+ep*Pb)/M
        vals.append((V,ep))
    Vb=min(vals)
    print('d',d,'LP minPpass=%.8g ratio=%.4f  Pb=%.8g  LV bound V=%.6f  V/theta^d=%.6f eps=%s'%(p1,p1/(THETA/7)**d,Pb,Vb[0],Vb[0]/th,Vb[1]))
