#!/usr/bin/env python3
"""Round-2 cross checks for geometry-fourier.
 (a) type_lp_beyond r2_passband_attack h1[0] bug: sum hhat p at the Q-psi LP optimum.
 (b) P_pass over the 980 optimal C7^2 codes (stat_mech 980_optima.npy) and by |S+S| class.
 (c) recompute coding_hierarchy profile bound optimum (their json) - reported in r2_check_coding_profile.
"""
import sys, os, json, math, collections
import numpy as np
from scipy.optimize import linprog
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier'
QDIR='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert'
sys.path.insert(0,QDIR)
from qpsi_lib import build_K, edge_mask
THETA=3.3176672073940954
out={}

# (a) h1 bug
a_res={}
for d in [2,3]:
    ex=build_K(d, exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2*math.pi/7)
    K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d,0,0,0])); em=edge_mask(ty)
    Drows=np.array([m for m in range(len(ty)) if m!=i0],dtype=int)
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(len(ty))]
    res=linprog(-np.ones(len(ty)), A_ub=-phi[Drows], b_ub=np.zeros(len(Drows)),
                A_eq=np.eye(len(ty))[i0][None,:], b_eq=np.array([1.0]), bounds=bounds, method='highs')
    a=res.x; ahat=phi@a
    LAM_bad={0:1.0,1:2*math.cos(2*math.pi/7),2:2*math.cos(4*math.pi/7),3:2*math.cos(6*math.pi/7)}
    lmin=min(LAM_bad.values())
    h1_bad=[1.0-LAM_bad[k]/lmin for k in range(4)]
    h1_ok=[2.1099162641747427,1.6920214716300959,0.753020396282533,0.0]
    hhb=np.array([np.prod([h1_bad[i]**t[i] for i in range(4)]) for t in ty])
    hho=np.array([np.prod([h1_ok[i]**t[i] for i in range(4)]) for t in ty])
    a_res[d]={'h1_bad':h1_bad,'sumhhp_bad':float((hhb*N*ahat).sum()/7**d),
              'h1_ok':h1_ok,'sumhhp_ok':float((hho*N*ahat).sum()/7**d),
              'LP_value':float(res.fun)}
    print('d',d,'sumhhp_bad',a_res[d]['sumhhp_bad'],'sumhhp_ok',a_res[d]['sumhhp_ok'])
out['h1bug']=a_res

# (b) P_pass over 980 optima
A=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.npy')
verts=[(a,b) for a in range(7) for b in range(7)]
def cls(v): return min(v%7, (-v)%7)
u=[(a,b) for a in range(7) for b in range(7)]
null=np.array([(cls(a)==3 or cls(b)==3) for a,b in u])
vals=[]; bycls=collections.defaultdict(list)
for m in A:
    S=[verts[i] for i in range(49) if int(m)>>i & 1]
    f=np.zeros((7,7)); f[tuple(np.array(S).T)]=1.0
    F=np.fft.fftn(f); P=np.abs(F).ravel()**2; M=len(S)
    p=P/(49*M); pp=float(p[~null].sum()); vals.append(pp)
    ss=set()
    for x in S:
        for y in S: ss.add(((x[0]+y[0])%7,(x[1]+y[1])%7))
    bycls[len(ss)].append(pp)
vals=np.array(vals); bres={}
for k,v in bycls.items():
    v=np.array(v); bres[str(k)]={'n':len(v),'mean':float(v.mean()),'min':float(v.min()),'max':float(v.max())}
out['p_pass_980']={'mean':float(vals.mean()),'min':float(vals.min()),'max':float(vals.max()),
                   'threshold':float((THETA/7)**2),'below_threshold':int((vals<=(THETA/7)**2).sum()),'by_sumset':bres}
print(json.dumps(out['p_pass_980'], indent=1))
json.dump(out, open(os.path.join(HERE,'r2_cross_checks.json'),'w'), indent=1)
print('saved r2_cross_checks.json')