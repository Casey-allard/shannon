#!/usr/bin/env python3
"""Independently reproduce mode-swap symmetries of the 9 remaining hard candidates."""
import json, itertools, os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.normpath(os.path.join(HERE,"..","outputs"))
ROOT=os.path.normpath(os.path.join(HERE,"..","..","..","..","..",".."))
e77=json.load(open(os.path.join(ROOT,"runs","phase2","pod_t_tensor","agents","c7-t-w4","outputs","escape77_milp.json")))
inv=json.load(open(os.path.join(ROOT,"runs","phase1","pod_t_tensor","agents","c7-t-w2","outputs","phase1_invariants.json")))
cands={}
for idx in [0,6,10,11,13,16,24,28]:
    cands[f"E77_{idx}"]={"O":[tuple(t) for t in e77["supports"][idx]["O"]],"swap":(1,0,2)}
cands["F567_O34"]={"O":[tuple(t) for t in inv["567"]["O34"]],"swap":(0,2,1)}
def perm(p,t): return tuple(t[p[i]] for i in range(3))
R={}
for name,c in cands.items():
    O=c["O"]; swap=c["swap"]; S=set(O)|{(v,v,v) for v in range(7)}
    inv_ok=all(perm(swap,t) in S for t in S)
    autos=[]
    for p in itertools.permutations(range(3)):
        if all(perm(p,t) in S for t in S): autos.append(p)
    # vertex translations/reflections preserving support
    vt=0
    for d in range(7):
        if all(((t[0]+d)%7,(t[1]+d)%7,(t[2]+d)%7) in S for t in S): vt+=1
    vr=0
    for sgn in (1,-1):
        for d in range(7):
            if all((((sgn*t[0]+d)%7,(sgn*t[1]+d)%7,(sgn*t[2]+d)%7) in S) for t in S): vr+=1
    orbits=set(frozenset([idx,perm(swap,idx)]) for idx in itertools.product(range(4),repeat=3))
    R[name]={"swap":list(swap),"invariant_under_swap":bool(inv_ok),"S3_mode_autos":[list(p) for p in autos],
             "num_S3_autos":len(autos),"translations_preserving":vt,"vertex_dihedral_preserving":vr,
             "num_equation_orbits":len(orbits),"num_rows":64,"num_duplicates":64-len(orbits)}
    print(name,R[name])
json.dump(R,open(os.path.join(OUT,"symmetry_reproduction.json"),"w"),indent=1)
print("ALL swap invariant:",all(v["invariant_under_swap"] for v in R.values()))
