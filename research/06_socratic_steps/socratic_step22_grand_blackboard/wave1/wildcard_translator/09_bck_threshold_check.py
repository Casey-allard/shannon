import sys, math
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier')
import numpy as np, importlib.util
spec=importlib.util.spec_from_file_location("bck","/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier/w1_bck_type_lp.py")
bck=importlib.util.module_from_spec(spec); spec.loader.exec_module(bck)
THETA=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
epsgrid=[0,1e-6,1e-5,1e-4,1e-3,3e-3,1e-2,3e-2,0.1,0.3,1.0,3.0,10.0]
for d in (1,2,3):
    th=THETA**d; z=(THETA/7)**d
    P0=1-z
    vals=[]
    for ep in epsgrid:
        M=bck.max_fhat0(d,ep,Q=7)[0]
        vals.append((7**d*(1+ep*P0)/M, ep))
    V=min(vals)
    print('d',d,'P0=1-threshold: Vmin=%.8f theta^d=%.8f ratio=%.8f eps=%s'%(V[0],th,V[0]/th,V[1]))
    # also with P=P0+delta (use measured P_max d=1,2? read from fourier_stats)
import json
fs=json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier/w1_fourier_stats.json'))
print(fs.keys())
print(fs['results'][0].keys())
