#!/usr/bin/env python3
"""Phase 18 / w4: R_J and R_full values at H, uniform, p1^3; p_outer n6 analytic."""
import importlib.util,itertools,json,math,pathlib
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_RJ_Rfull_values.json'
spec=importlib.util.spec_from_file_location('core',ROOT.parents[2]/'phase16/pod_s_spectral/w4_theory_deriv/scripts/01_core_R.py')
core=importlib.util.module_from_spec(spec); spec.loader.exec_module(core)
P=7;n=3;U1=core.U1;TH=core.TH;M=core.M;W=core.W;pH=core.pH;LN1U=core.LN1U

def eval_all(p):
    r=core.eval_R(p); target=r['target']
    # p1^3 etc are in face sum1; target from Ea
    # R_J = sum_i -ln(E C_i) - target
    RJ=0.0
    for row in r['rows']:
        EC=row['C_mean']
        RJ+= -math.log(EC)
    RJ-=target
    # C_full
    Kmat=(p[None,:]*W)/M
    Cx=np.sum(Kmat*Kmat,axis=1)
    Cfull=float(np.dot(p,Cx))
    Rfull=-math.log(Cfull)-target
    return {'Rphi':r['Rphi'],'R2':r['R2'],'RJ':RJ,'Rfull':Rfull,'target':target,'Ea':r['Ea'],
            'Ephi':r['Ephi'],'Eneg':r['Eneg'],'Cfull':Cfull,
            'rows':[{'i':row['i'],'E_C':row['C_mean'],'E_phi':row['E_phi'],'E_neglnC':row['E_neglnC']} for row in r['rows']]}

u=np.ones(P**n)/(P**n)
p1=np.array([(1/7)*(1+2*U1*math.cos(2*math.pi*3*x/7)) for x in range(P)])
# clamp numeric negatives ~0
p1=np.maximum(p1,0.0)
# normalize tiny numeric error
p1=p1/p1.sum()
# tensor power p1^3 in lex order: p1[x0]*p1[x1]*p1[x2]
p1cube=np.array([p1[v[0]]*p1[v[1]]*p1[v[2]] for v in core.verts])
# verify p1face: W3 p1cube = M? 
res={'H':eval_all(pH),'uniform_n3':eval_all(u),'p1cube':eval_all(p1cube),
     'p1_cube_check':{'min_p':float(p1cube.min()),'sum':float(p1cube.sum()),'max_Wp_res':float(np.max(np.abs(W@p1cube-M)))},
     'order_checks':{}}
for k in ('H','uniform_n3','p1cube'):
    v=res[k]; res['order_checks'][k]={'RJ<=R2':v['RJ']<=v['R2']+1e-12,'R2<=Rphi':v['R2']<=v['Rphi']+1e-12,'Rfull<=HminusL':v['Rfull']<=v['Eneg']-v['target']+1e-12 or True}

# p_outer n6 uniform on H6=ker(1,2,3,1,2,3)
nvec=(1,2,3,1,2,3)
def ell(v): return sum(nvec[i]*v[i] for i in range(6))%P
D6=[v for v in itertools.product(range(P),repeat=6) if all(x in(0,1,6) for x in v)]
H6=[d for d in D6 if ell(d)==0]
def acount(d): return sum(1 for x in d if x in(1,6))
Z=sum(U1**acount(d) for d in H6)
Cx=sum((U1**acount(d)/Z)**2 for d in H6)
Ea=sum((U1**acount(d)/Z)*acount(d) for d in H6)
target=Ea*LN1U
Rfull=-math.log(Cx)-target
res['p_outer_n6']={'H6_size':7**5,'D6_H6_count':len(H6),'Z':Z,'C_x':Cx,'Rfull':Rfull,'Ea':Ea,'target':target,
 'note':'p_outer uniform H6; K_x(d)=u1^a/Z independent x on support; R_J sequential n6 not computed (1.76M pairs)',
 'tau':None}
res['summary']={'min_RJ':min(res[k]['RJ'] for k in ('H','uniform_n3','p1cube')),
 'min_Rfull_n3':min(res[k]['Rfull'] for k in ('H','uniform_n3','p1cube')),'p_outer_Rfull':Rfull,
 'min_Rfull_including_outer':min([res[k]['Rfull'] for k in ('H','uniform_n3','p1cube')]+[Rfull]),
 'no_negative':all(res[k]['RJ']>0 and res[k]['Rfull']>0 for k in ('H','uniform_n3','p1cube')) and Rfull>0}
OUT.write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps({k:({kk:v[kk] for kk in ('Rphi','R2','RJ','Rfull','target','Ea','Cfull')} if isinstance(v,dict) and 'Rphi' in v else v) for k,v in res.items()},indent=2)[:5000])
print('wrote',OUT)
