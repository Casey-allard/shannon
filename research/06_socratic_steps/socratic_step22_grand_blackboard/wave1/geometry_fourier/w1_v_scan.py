#!/usr/bin/env python3
import json, os, math, importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('bp', os.path.join(HERE,'w1_bck_pmax.py'))
bp=importlib.util.module_from_spec(spec); spec.loader.exec_module(bp)
THETA=3.3176672073940954
if __name__=='__main__':
    out={}
    Pmax={1:0.4808492704306958, 2:0.730483, 3:0.8550691798440351, 4:0.8863807, 5:0.9199787}
    epsgrid=[1e-5,1e-4,3e-4,1e-3,3e-3,1e-2,3e-2,0.1,0.2,0.3,0.5,0.7,1.0,1.5,2.0,3.0,5.0,10.0,20.0,50.0]
    for d in range(1,6):
        M0=bp.max_fhat0(7,d,0.0)
        Ms=[M0]+[bp.max_fhat0(7,d,e) for e in epsgrid]
        th=THETA**d
        rec={}
        for name,P in [('P1',1.0),('Pthr',(THETA/7)**d),('Pmeas',Pmax[d])]:
            best=(th,0.0)
            for e,M in zip([0.0]+epsgrid, Ms):
                V=7**d*(1+e*P)/M
                if V<best[0]: best=(V,e)
            rec[name]={'ratio':best[0]/th,'eps':best[1]}
            print(f'd={d} {name}: V/theta^d={best[0]/th:.6f} eps={best[1]}')
        out[d]=rec
    json.dump(out, open(os.path.join(HERE,'w1_v_scan.json'),'w'), indent=1)
    print('saved')