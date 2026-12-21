#!/usr/bin/env python3
"""Baseline: exact alpha(C7^2), explicit Hales code, symmetry probes."""
import json, itertools
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
import structlib as S

def main():
    out = {}
    # exact integer independence number via HiGHS
    C = np.zeros((len(S.EDGES), S.NV))
    for k,(u,v) in enumerate(S.EDGES):
        C[k,u]=C[k,v]=1.0
    res = milp(-np.ones(S.NV), integrality=np.ones(S.NV), bounds=Bounds(0,1),
               constraints=LinearConstraint(C, -np.inf, 1.0))
    assert res.status == 0, res.message
    alpha = int(round(-res.fun))
    indep = sorted(int(i) for i in np.where(np.round(res.x)>0)[0])
    out["alpha"] = alpha
    out["indep_vertices"] = [list(S.VERT[u]) for u in indep]
    # verify zero conflicts
    conf = 0
    for u,v in itertools.combinations(indep,2):
        if S.M[u,v] > 0: conf += 1
    out["indep_conflicts"] = conf
    # 1D independent lines (subgroups) and their multiplicities
    lines = []
    for a in range(7):
        for b in range(7):
            if a==b==0: continue
            pts = sorted({( (t*a)%7, (t*b)%7 ) for t in range(7)})
            if len(pts) != 7: continue
            idx = [S.VERT.index(p) for p in pts]
            if all(S.M[u,v]==0 for u,v in itertools.combinations(idx,2)):
                lines.append((a,b))
    out["independent_subgroup_lines_directions"] = lines
    # count maximum independent sets containing 0 using MILP? (skip heavy); check symmetry of found set
    out["indep_has_origin"] = any(S.VERT[u]==(0,0) for u in indep)
    # stabilizer of the found set among translations
    trans_stab = []
    iset = set(indep)
    for a in range(7):
        for b in range(7):
            shifted = {S.VERT.index(((S.VERT[u][0]+a)%7,(S.VERT[u][1]+b)%7)) for u in indep}
            if shifted == iset: trans_stab.append((a,b))
    out["translation_stabilizer"] = trans_stab
    S.save_json("baseline_explore.json", out)
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
