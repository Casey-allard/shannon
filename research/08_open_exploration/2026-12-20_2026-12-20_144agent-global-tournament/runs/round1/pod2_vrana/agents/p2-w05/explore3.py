import sys, time, math, json
sys.path.insert(0, '../../shared')
import graphlib as G
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
import cvxpy as cp
exec(open('explore2.py').read().split("if __name__=='__main__':")[0])

GATE=G.gate_graphs()
rows={}
for name,A in GATE.items():
    t=time.time()
    d={'n':int(A.shape[0])}
    Ac=G.complement(A)
    d['theta']=theta(A); d['theta_bar']=theta(Ac)
    d['alpha']=float(alpha(A)); d['alpha_bar']=float(alpha(Ac))
    d['omega']=float(omega(A)); d['omega_bar']=float(omega(Ac))
    d['chibarf']=chibar_f(A); d['chibarf_bar']=chibar_f(Ac)
    rows[name]=d
    print(name, {k:round(v,6) if isinstance(v,float) else v for k,v in d.items()}, 'time %.2f'%(time.time()-t))
json.dump(rows, open('gate_invariants.json','w'), indent=1)
# also minimal poset complement invariants
MG=minimal_graphs()
rows2={}
for name,A in MG.items():
    Ac=G.complement(A)
    rows2[name]={'n':int(A.shape[0]),'theta':theta(A),'theta_bar':theta(Ac),'alpha':float(alpha(A)),'alpha_bar':float(alpha(Ac)),'chibarf':chibar_f(A),'chibarf_bar':chibar_f(Ac),'omega':float(omega(A)),'omega_bar':float(omega(Ac))}
json.dump(rows2, open('poset_invariants.json','w'), indent=1)
print('saved')
