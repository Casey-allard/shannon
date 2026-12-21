#!/usr/bin/env python3
"""Check whether any active X/E/T orbit expansion vanishes term-by-term via R2
(zero-product) beyond the 552 known zero columns."""
from __future__ import annotations
import sys, time, json
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import round2_common as RC

def main():
    t0=time.time()
    CL, orb, layout = RC.build_model()
    verts = [tuple(v) for v in CL.VERTICES]
    msg, vert = orb["msg"], orb["vert"]
    M = orb["M"]
    def conf_verts(u, v):
        dx = abs(verts[u][0]-verts[v][0]); dx=min(dx,7-dx)
        dy = abs(verts[u][1]-verts[v][1]); dy=min(dy,7-dy)
        return max(dx,dy)<=1
    # zero product pair of site indices
    def zero_pair(a, b):
        return msg[a] != msg[b] and conf_verts(vert[a], vert[b])
    Q0 = list(CL.QVERTS)
    Q0idx = [CL.VERT_INDEX[q] for q in Q0]
    Qset = set(Q0idx)
    # vertices NOT in Q0 etc.
    rep_s, rep_t = orb["rep_s"], orb["rep_t"]
    pairTE = orb["pairTE"]; pairX = orb["pairX"]
    # helpers to get representative (site a, site b) for orbit o
    def rep_pair(pairlist, o):
        ws, wt = pairlist[o]
        return int(ws[0]), int(wt[0])
    # X orbits: all 20 active
    x_nonzero = []; x_zero = []
    for o in range(20):
        b, c = rep_pair(pairX, o)
        cnt = 0
        for u in range(49):
            a1 = 0*49+u
            if zero_pair(b, a1): continue
            for v in range(49):
                a2 = 0*49+v
                # cyclic pairs: b-a1, a1-a2, a2-c, c-b
                if zero_pair(a1,a2) or zero_pair(a2,c) or zero_pair(c,b): continue
                cnt += 1
        (x_nonzero if cnt>0 else x_zero).append(o)
    print("X zero-expansion orbits",x_zero,"nonzero",len(x_nonzero),flush=True)
    # E/T active orbits: iterate over all with nonzero params
    e_zero_exp=[]; e_nonzero=0; t_zero_exp=[]; t_nonzero=0
    E_param=layout["E_param"]; T_param=layout["T_param"]
    nte=orb["nte"]
    for o in range(nte):
        # E
        if E_param.get(o):
            b,c = rep_pair(pairTE,o)
            cnt=0
            for w in Q0idx:
                a1=0*49+w
                if zero_pair(b,a1): continue
                for wp in Q0idx:
                    a2=0*49+wp
                    if zero_pair(a1,a2) or zero_pair(a2,c) or zero_pair(c,b): continue
                    cnt+=1
            if cnt>0: e_nonzero+=1
            else: e_zero_exp.append(o)
        if T_param.get(o):
            b,c = rep_pair(pairTE,o)
            cnt=0
            for u in range(49):
                a1=0*49+u
                if zero_pair(b,a1): continue
                for w in Q0idx:
                    a2=0*49+w
                    if zero_pair(a1,a2) or zero_pair(a2,c) or zero_pair(c,b): continue
                    cnt+=1
            if cnt>0: t_nonzero+=1
            else: t_zero_exp.append(o)
    print("E active nonzero-expansion",e_nonzero,"zero-expansion orbits",len(e_zero_exp),e_zero_exp[:30],flush=True)
    print("T active nonzero-expansion",t_nonzero,"zero-expansion orbits",len(t_zero_exp),t_zero_exp[:30],flush=True)
    print("time",time.time()-t0)
    # map T zero-expansion orbit params
    if e_zero_exp:
        print("E zero-exp cols",sorted({v for o in e_zero_exp for v,_ in E_param[o]}))
    if t_zero_exp:
        print("T zero-exp cols first20",sorted({v for o in t_zero_exp for v,_ in T_param[o]})[:20])
    (RC.OUT/"zero_expansion_scan.json").write_text(json.dumps({
        "X_zero_expansion_orbit_ids":x_zero,"E_zero_expansion_orbit_ids":e_zero_exp,
        "T_zero_expansion_orbit_ids":t_zero_exp,
        "counts":{"X":len(x_zero),"E":len(e_zero_exp),"T":len(t_zero_exp)},
        "note":"orbit value has zero expansion term-by-term under R2 with H=sum over message 0 and B0=sum over Q0"},indent=1))

if __name__=="__main__":
    main()
