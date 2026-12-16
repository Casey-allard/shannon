#!/usr/bin/env python3
import json, os, math, importlib.util
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('bp', os.path.join(HERE,'w1_bck_pmax.py'))
bp=importlib.util.module_from_spec(spec); spec.loader.exec_module(bp)
THETA=3.3176672073940954
if __name__=='__main__':
    d=7
    M0=bp.max_fhat0(7,d,0.0)
    Me=bp.max_fhat0(7,d,1e-5)
    slope=(Me-M0)/(1e-5*M0)
    print('d7 M0',M0,'theta^d',THETA**d,'theta bound',7**d/M0)
    print('slope',slope,'pred',1-(THETA/7)**d,'diff',slope-(1-(THETA/7)**d))
    r=json.load(open(os.path.join(HERE,'w1_stats_d7.json')))
    P=r['P_null']; th=THETA**d
    eps=[0,1e-5,1e-4,1e-3,3e-3,1e-2,3e-2,0.1,0.2,0.3,0.5,0.7,1.0,1.5,2.0,3.0,5.0,10.0]
    best=(th,0)
    for e in eps:
        M=M0 if e==0 else bp.max_fhat0(7,d,e)
        V=7**d*(1+e*P)/M
        if V<best[0]: best=(V,e)
    print('best V',best[0],'at eps',best[1],'ratio',best[0]/th)
    out={'d':7,'slope':slope,'pred':1-(THETA/7)**7,'M0':M0,'best_V':best[0],'best_eps':best[1],'ratio':best[0]/th,'P_null':P}
    json.dump(out, open(os.path.join(HERE,'w1_d7_type_lp.json'),'w'), indent=1)