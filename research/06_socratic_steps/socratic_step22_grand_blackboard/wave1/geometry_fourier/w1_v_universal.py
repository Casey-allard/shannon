#!/usr/bin/env python3
import json, os, math, importlib.util
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier'
spec=importlib.util.spec_from_file_location('bp', os.path.join(HERE,'w1_bck_pmax.py'))
bp=importlib.util.module_from_spec(spec); spec.loader.exec_module(bp)
THETA=3.3176672073940954
epsgrid=[1e-6,1e-5,1e-4,1e-3,3e-3,1e-2,3e-2,0.1,0.2,0.3,0.5,0.7,1.0,1.5,2.0,3.0,5.0,10.0,20.0,50.0,100.0]
out={}
for d in [1,2,3,4,5,7]:
    th=THETA**d
    Pu=1-(THETA/7)**d   # universal Delsarte upper bound on P_null
    M0=bp.max_fhat0(7,d,0.0)
    best=(th,0.0); arr=[]
    for e in [0]+epsgrid:
        M=M0 if e==0 else bp.max_fhat0(7,d,e)
        V=7**d*(1+e*Pu)/M
        arr.append((e, M, V/th))
        if V<best[0]: best=(V,e)
    out[d]={'th':th,'Pu':Pu,'best':best[0],'eps':best[1],'ratio':best[0]/th}
    print(f'd={d}: Pu={Pu:.6f} best V={best[0]:.6f} ratio={best[0]/th:.6f} eps={best[1]}', flush=True)
    for e,M,r in arr[:10]: print('   ',e,round(M,3),round(r,6))
json.dump(out, open(os.path.join(HERE,'w1_v_universal.json'),'w'), indent=1)
print('saved')