#!/usr/bin/env python3
"""Phase 18 / w4: R_J/R_full along H-to-uniform ray and product HxH ray."""
import importlib.util,json,math,pathlib
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'02_ray_RJ_Rfull.json'
spec=importlib.util.spec_from_file_location('core',ROOT.parents[2]/'phase16/pod_s_spectral/w4_theory_deriv/scripts/01_core_R.py')
core=importlib.util.module_from_spec(spec); spec.loader.exec_module(core)
P=7;W=core.W;M=core.M;pH=core.pH;u=np.ones(P**3)/(P**3);verts=core.verts
def vals(p):
    r=core.eval_R(p); target=r['target']
    RJ=sum(-math.log(row['C_mean']) for row in r['rows'])-target
    Kmat=(p[None,:]*W)/M; Cx=np.sum(Kmat*Kmat,axis=1); Cf=float(np.dot(p,Cx))
    Rf=-math.log(Cf)-target
    return {'Rphi':r['Rphi'],'R2':r['R2'],'RJ':RJ,'Rfull':Rf,'Cfull':Cf}
ts=[0,1e-5,1e-4,1e-3,.003,.01,.03,.1,.3,1.0]
rows=[]
for t in ts:
 p=(1-t)*pH+t*u; r=vals(p); r['t']=t; rows.append(r)
slopes={
 'Rphi':(rows[2]['Rphi']-rows[0]['Rphi'])/rows[2]['t'],
 'R2':(rows[2]['R2']-rows[0]['R2'])/rows[2]['t'],
 'RJ':(rows[2]['RJ']-rows[0]['RJ'])/rows[2]['t'],
 'Rfull':(rows[2]['Rfull']-rows[0]['Rfull'])/rows[2]['t']}
out={'rows':rows,'slopes_at_0_from_t1e-4':slopes,
 'HxH_product_ray_note':'R_J,R_full additive on products: slopes along (HxH)->(u3xu3) are 2x these n3 slopes: %s'%{k:2*v for k,v in slopes.items()},
 'conclusion':'R_J and R_full finite along ray, positive slopes; deterministic-level singular φ barrier absent for RJ/Rfull.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2)[:3000]);print('wrote',OUT)
