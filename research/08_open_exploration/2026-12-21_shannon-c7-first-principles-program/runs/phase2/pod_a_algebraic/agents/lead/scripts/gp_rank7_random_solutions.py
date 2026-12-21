"""Random-start rank-7 d=2 fitting matrices (M=UV^T, diag blocks I2, nonedge blocks 0),
recording pseudo-determinants and G_p to test the P>=128 conjecture."""
import numpy as np, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gp_rank7_manifold import constraints, jac, pack, M_of, svals
from scipy.optimize import least_squares
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
TH=3.3176672073940954
rng=np.random.default_rng(42)
found=[]
for t in range(160):
    scale=rng.choice([0.3,1.0,2.0,5.0])
    U=rng.normal(0,scale,size=(14,7)); V=rng.normal(0,1.0,size=(14,7))
    z=pack(U,V)
    try:
        sol=least_squares(constraints,z,jac=jac,method='trf',max_nfev=250,ftol=1e-12,xtol=1e-12,gtol=1e-12)
        cn=float(np.max(np.abs(constraints(sol.x))))
        if cn<1e-7:
            M=M_of(sol.x); sv=np.sort(svals(M))[::-1]; nz=sv[sv>1e-8]
            if len(nz)>=7 and np.sum(sv>1e-8)==7:
                P=float(np.prod(nz[:7])); prof={str(p):float(np.sum(sv**p)/2) for p in [0.005,0.01,0.02,0.05,0.1,0.2,0.5]}
                found.append({'P':P,'svals':[float(x) for x in sv[:8]],'G_p':prof})
    except Exception: pass
found.sort(key=lambda r:r['P'])
print('solutions rank7:',len(found),'P min/max:',found[0]['P'] if found else None, found[-1]['P'] if found else None)
if found:
    print('lowest P:',found[0])
    # best G_p per p across found
    best={p:min(r['G_p'][str(p)] for r in found) for p in [0.005,0.01,0.02,0.05,0.1,0.2,0.5]}
    print('best G_p per p:',best,'all above theta?',all(v>=TH for v in best.values()))
    out={'n_rank7_solutions':len(found),'min_P':found[0]['P'],'max_P':found[-1]['P'],
         'lowest_P_example':found[0],'best_G_p_per_p':best,
         'any_P_below_128':any(r['P']<128-1e-4 for r in found),
         'P_below_128_count':sum(1 for r in found if r['P']<128-1e-4)}
    with open(os.path.join(OUT,'gp_rank7_random_solutions.json'),'w') as f: json.dump(out,f,indent=1)
