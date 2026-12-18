import json, math, os, sys, importlib.util
import numpy as np

GF = '/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier'
spec = importlib.util.spec_from_file_location('gftlp', os.path.join(GF, 'w1_bck_type_lp.py'))
gftlp = importlib.util.module_from_spec(spec); spec.loader.exec_module(gftlp)
spec2 = importlib.util.spec_from_file_location('gfpmax', os.path.join(GF, 'w1_bck_pmax.py'))
gfpmax = importlib.util.module_from_spec(spec2); spec2.loader.exec_module(gfpmax)

THETA = 3.3176672073940954
stats = json.load(open(os.path.join(GF, 'w1_fourier_stats.json')))['results']
d1 = stats[0]
a = d1['P_pass']
print('a = P_pass(d=1 optimum) =', repr(a))
print('a^2 =', a*a, ' reported d=2 min P_pass 0.269517')

rows=[]
for d in [1,2,3,4,5,7,10]:
    ad = a**d
    thd = (THETA/7.0)**d
    r = stats[d-1] if d<=5 else None
    p_report = r['P_pass'] if r else (0.024845 if d==7 else 0.023044)
    rows.append(dict(d=d, a_d=ad, theta7_d=thd, delta_cap=ad-thd, reported_P_pass=p_report, reported_delta=p_report-thd))
    print(f'd={d:2d} a^d={ad:.6g} (theta/7)^d={thd:.6g} delta_cap={ad-thd:.6g} reportedP={p_report:.6g} reported_delta={p_report-thd:.6g}')

# Now V_d at P_null = 1 - a^d (a valid lower bound on P_max)
print()
out={'a':a, 'rows':rows, 'V_recomputed':[]}
epslist=[0,1e-6,1e-5,1e-4,1e-3,3e-3,1e-2,3e-2,0.1,0.2,0.3,0.5,0.7,1.0,1.5,2.0,3.0,5.0,10.0]
for d in [1,2,3,4,5,7]:
    P = 1.0 - a**d
    thd = THETA**d
    if d <= 5:
        M0 = gftlp.max_fhat0(d, 0.0, Q=7)[0]
        f = lambda e: gftlp.max_fhat0(d, e, Q=7)[0]
    else:
        M0 = gfpmax.max_fhat0(7, d, 0.0)
        f = lambda e: gfpmax.max_fhat0(7, d, e)
    best=(thd,0.0)
    for e in epslist:
        M = M0 if e==0 else f(e)
        V = 7**d*(1.0+e*P)/M
        if V<best[0]: best=(V,e)
    rec=dict(d=d, P_null_product=P, best_V_at_productP=best[0], best_eps=best[1], ratio=best[0]/thd, theta_d=thd)
    out['V_recomputed'].append(rec)
    print(f'd={d:2d} Pprod={P:.6f} bestV={best[0]:.6f} eps={best[1]} ratio={best[0]/thd:.6f}')

json.dump(out, open('r2_attack_passband_results.json','w'), indent=1)
print('saved')