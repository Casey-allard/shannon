"""Corrected rank-7 d=2 fitting manifold random search (all 14 unordered nonedges zero)."""
import numpy as np, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gp_rank7_manifold import constraints, jac, pack, M_of, svals
from scipy.optimize import least_squares
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
rng=np.random.default_rng(2026)
found=[]
for t in range(60):
    scale=rng.choice([0.3,1.0,2.0,5.0])
    U=rng.normal(0,scale,size=(14,7)); V=rng.normal(0,scale,size=(14,7))
    z=pack(U,V)
    try:
        sol=least_squares(constraints,z,jac=jac,method='trf',max_nfev=250,ftol=1e-12,xtol=1e-12,gtol=1e-12)
        cn=float(np.max(np.abs(constraints(sol.x))))
        if cn<1e-8:
            M=M_of(sol.x); sv=np.sort(svals(M))[::-1]; nz=sv[sv>1e-8]
            if len(nz)==7:
                P=float(np.prod(nz[:7])); m2=float(np.max(np.abs(M@M-2*M)))
                found.append({'trial':t,'constraint_max':cn,'P':P,'M2_minus_2M_max':m2,'svals':[float(x) for x in sv[:8]],
                              'G_p':{str(p):float(np.sum(sv**p)/2) for p in [0.005,0.02,0.1,0.5]}})
    except Exception: pass
found.sort(key=lambda r:r['P'])
print('corrected rank7 solutions:',len(found))
if found:
    print('P min/max',found[0]['P'],found[-1]['P'],'M2-2M max among',max(r['M2_minus_2M_max'] for r in found))
    print('worst P example:',found[0])
    best={p:min(r['G_p'][p] for r in found) for p in ['0.005','0.02','0.1','0.5']}
    print('best G_p per p',best)
    with open(os.path.join(OUT,'gp_rank7_random_solutions_corrected.json'),'w') as f:
        json.dump({'n_solutions':len(found),'min_P':found[0]['P'],'max_P':found[-1]['P'],
                   'max_M2_minus_2M':max(r['M2_minus_2M_max'] for r in found),
                   'lowest_P_example':found[0],'best_G_p_per_p':best},f,indent=1)
# mark old flawed output invalid
old=os.path.join(OUT,'gp_rank7_random_solutions.json')
if os.path.exists(old):
    with open(old) as f: d=json.load(f)
    d['INVALID']='Lead script NONEDGES omitted cyclic differences 4 and 5; these points violate missing nonedge blocks and are not C7 representations.'
    with open(old,'w') as f: json.dump(d,f,indent=1)
