#!/usr/bin/env python3
r"""Phase31: sharp bounded-variable Jensen-gap envelope G(mu,var) and baseline tests.
Y=-ln C in [0,L], L=ln7; G(mu,v)=mu+ln min E[e^-Y] under E[Y]=mu,Var= v.
At baseline points minimum is two-point {a,L}, a=mu-v/(L-mu); dual quadratic q<=e^-y
tangent at a and equal at L certifies sharpness."""
import json,math,sys,itertools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
p=HERE.parents[3]/"phase29/pod_s_spectral/w2_n12_shears/scripts"; sys.path.insert(0,str(p)); import trie_lib as T
L=math.log(7); n=9
rows=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
D=T.D_kernel(rows,9); weights=[T.U1**sum(1 for x in d if x!=0) for d in D]; Z=sum(weights); r=[w/Z for w in weights]
levels=[]
for i in range(n):
    groups={}
    for d,w in zip(D,r):
        key=(d[:i],d[i]); groups[key]=groups.get(key,0.0)+w
    prefs=set(k[0] for k in groups); EC=0; EY=0; EY2=0; cs={}
    for pref in prefs:
        mass=sum(v for (pp,a),v in groups.items() if pp==pref)
        C=sum((v/mass)**2 for (pp,a),v in groups.items() if pp==pref)
        y=-math.log(C); EC+=mass*C; EY+=mass*y; EY2+=mass*y*y; cs[round(C,12)]=cs.get(round(C,12),0)+mass
    var=max(0.0,EY2-EY*EY)
    rec={'i':i,'EC':EC,'mu':EY,'EY2':EY2,'var':var,'Cdist':{str(k):v for k,v in cs.items()}}
    if var>1e-15:
        a=EY-var/(L-EY); pL=(EY-a)/(L-a); pA=1-pL; M=pA*math.exp(-a)+pL*math.exp(-L); G=EY+math.log(M)
        fa=math.exp(-a); fL=math.exp(-L); h=L-a; c2=(fL-fa+fa*h)/(h*h); c0=fa+fa*a+c2*a*a; c1=-fa-2*c2*a
        ys=np.linspace(0,L,50001); q=c0+c1*ys+c2*ys*ys; minfq=float(np.min(np.exp(-ys)-q))
        actual=EY+math.log(EC)
        rec.update({'G':G,'actual_gap':actual,'two_point':{'a':a,'p_a':pA,'p_L':pL,'M_min':M},'dual_q':[float(c0),float(c1),float(c2)],'dual_min_f_minus_q':minfq,'G_ge_0':G>=-1e-15,'G_le_actual':G<=actual+1e-12})
    else:
        rec.update({'G':0.0,'actual_gap':0.0,'note':'deterministic Y=0'})
    levels.append(rec)
target=T.eval_D(D)['target']; sum_mu=sum(z['mu'] for z in levels); R2=sum_mu-target; RJ=-sum(math.log(z['EC']) for z in levels)-target
SG=sum(z['G'] for z in levels); R2b=0.006290758767103055; RJb=-0.020822570099732207; c0=R2b/n
out={'L':L,'baseline':{'R2':R2,'R_J':RJ,'target':target,'sum_mu':sum_mu,'sum_G':SG,'sum_actual_gaps':sum(z['actual_gap'] for z in levels),'c_env':(SG+RJ)/n},
     'levels':levels,
     'tests':{'a_sumG_ge_minusRJ':{'lhs':SG,'rhs':-RJ,'margin':SG+RJ,'pass':bool(SG>=-RJ)},
              'b_sumG_ge_minusRJ_plus_R2':{'lhs':SG,'rhs':-RJ+R2,'margin':SG+RJ-R2,'pass':bool(SG>=-RJ+R2)},
              'c0':c0,'c0_times_n':c0*n,'max_envelope_c':(SG+RJ)/n}}
with open(OUT/'02_envelope_baseline.json','w') as f: json.dump(out,f,indent=2)
print('R2',R2,'RJ',RJ,'sumG',SG,'sumactual',sum(z['actual_gap'] for z in levels),'c_env',(SG+RJ)/n,'testa margin',SG+RJ,'testb margin',SG+RJ-R2)
