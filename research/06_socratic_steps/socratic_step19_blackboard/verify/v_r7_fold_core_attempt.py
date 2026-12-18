import json, itertools
from ortools.sat.python import cp_model
def adj7(a,b): return (a-b)%7 in (1,6)
V=[(i,j) for i in range(7) for j in range(7)]          # index 7*i+j matches np.kron convention
def adjS(u,v):  # strong product C7 x C7, distinct
    return u!=v and all(a==b or adj7(a,b) for a,b in zip(u,v))
for seed in (0,1,2):
    core=json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r6_branchA/core_C7xC7_s%d.json'%seed))['core']
    W=[V[c] for c in core]
    m=cp_model.CpModel()
    x={(a,b):m.NewBoolVar('') for a in range(49) for b in range(len(W))}
    for a in range(49): m.AddExactlyOne(x[a,b] for b in range(len(W)))
    bad=[(b,c) for b in range(len(W)) for c in range(len(W)) if b==c or adjS(W[b],W[c])]
    for a in range(49):
        for a2 in range(a+1,49):
            if not adjS(V[a],V[a2]):   # distinct non-adjacent in source -> images distinct non-adjacent
                for b,c in bad: m.AddBoolOr([x[a,b].Not(),x[a2,c].Not()])
    s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=60; s.parameters.num_workers=8
    r=s.Solve(m); st=s.StatusName(r)
    out="seed %d core size %d: C7^2 <= core ? %s"%(seed,len(W),st)
    if st in("OPTIMAL","FEASIBLE"):
        f={a:next(b for b in range(len(W)) if s.Value(x[a,b])) for a in range(49)}
        ok=all(not(f[a]==f[a2] or adjS(W[f[a]],W[f[a2]])) for a in range(49) for a2 in range(a+1,49) if not adjS(V[a],V[a2]))
        out+="  independent re-check of map: %s"%ok
    print(out)
