#!/usr/bin/env python3
r"""L_C0* along Phase18 HxH-p_outer ray and for products of Phase19 P3 candidates."""
import itertools, json, math
from pathlib import Path
C0=0.40488174868787347
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
def L(C,T): return 1-math.log(C0)-C/C0-T
# ray
p18=HERE.parents[3]/"phase18/pod_s_spectral/w2_n6_rj_rfull/outputs/01_validate_ray.json"
r=json.load(open(p18)); ray=[]
for t,val in r['ray'].items():
    ray.append({'t':float(t),'C_full':val['C_full'],'target':val['target'],'R_full':val['R_full'],'L_C0':L(val['C_full'],val['target'])})
ray.sort(key=lambda z:z['t'])
# products from Phase19 points
p19=HERE.parents[3]/"phase19/pod_s_spectral/w2_sos_moment/outputs/01_tangent_q.json"
d=json.load(open(p19)); pts=d['points']
names=list(pts.keys()); prods=[]; best=None
for a,b in itertools.combinations_with_replacement(names,2):
    C=pts[a]['C_full']*pts[b]['C_full']; T=pts[a]['target']+pts[b]['target']
    rec={'a':a,'b':b,'C_full':C,'target':T,'R_full':-math.log(C)-T,'L_C0':L(C,T)}; prods.append(rec)
    if best is None or rec['L_C0']<best['L_C0']: best=rec
out={'ray':ray,'min_ray_L':min(ray,key=lambda z:z['L_C0']),'ray_all_positive':all(z['L_C0']>0 for z in ray),
     'products':{'n_pairs':len(prods),'best_min_L':best,'all_positive':all(z['L_C0']>0 for z in prods),'all_Rfull_positive':all(z['R_full']>0 for z in prods),'top5_lowest_L':sorted(prods,key=lambda z:z['L_C0'])[:5]}}
with open(OUT/'02_ray_products.json','w') as f: json.dump(out,f,indent=2)
print('ray'); [print(z) for z in ray]
print('best product L',best); print('ray min',out['min_ray_L'])
