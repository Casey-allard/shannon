#!/usr/bin/env python3
"""Audit all 11 w2 Phase-5 exact certificates from all_certificates_phase5.json."""
import sys, os, json, itertools
from fractions import Fraction
sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.normpath(os.path.join(HERE,"..","outputs"))
ROOT=os.path.normpath(os.path.join(HERE,"..","..","..","..","..",".."))
d=json.load(open(os.path.join(ROOT,"runs","phase5","pod_t_tensor","agents","c7-t-w2","outputs","all_certificates_phase5.json")))
p3=json.load(open(os.path.join(ROOT,"runs","phase2","pod_t_tensor","agents","c7-t-w4","outputs","escape_search_p3.json")))
e77=json.load(open(os.path.join(ROOT,"runs","phase2","pod_t_tensor","agents","c7-t-w4","outputs","escape77_milp.json")))
scan=json.load(open(os.path.join(ROOT,"runs","phase5","pod_t_tensor","agents","c7-t-w2","outputs","phase5_exact_scan.json")))
Ocoord={c["name"]:[tuple(t) for t in c["O"]] for c in scan["candidates"]}
def getO(name):
    if name.startswith("P3rec"): return [tuple(t) for t in p3["rank_drop_records"][int(name[5:])]["O"]]
    if name.startswith("E77_"): return [tuple(t) for t in e77["supports"][int(name[4:])]["O"]]
    if name in Ocoord: return Ocoord[name]
    raise ValueError(name)
R={}
for c in d["certificates"]:
    name=c["name"]; O=getO(name); cert=c["certificate"]
    T=[[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
    for v in range(7): T[v][v][v]=Fraction(1)
    for t in O: T[t[0]][t[1]][t[2]]=Fraction(1)
    maps=[[[Fraction(str(x)) for x in row] for row in cert[k]] for k in ("A_rows","B_rows","C_rows")]
    def check(A,B,C):
        res={(i,j,k):Fraction(0) for i in range(4) for j in range(4) for k in range(4)}
        for a in range(7):
            for b in range(7):
                for cc in range(7):
                    v=T[a][b][cc]
                    if v==0: continue
                    for i in range(4):
                        if A[i][a]==0: continue
                        for j in range(4):
                            if B[j][b]==0: continue
                            for k in range(4):
                                if C[k][cc]!=0: res[(i,j,k)]+=A[i][a]*B[j][b]*C[k][cc]*v
        ok=all(res[(i,i,i)]==1 for i in range(4)) and all(res[(i,j,k)]==0 for i in range(4) for j in range(4) for k in range(4) if not(i==j==k))
        return ok,[str(res[(i,i,i)]) for i in range(4)]
    ok,diag=check(*maps); permused=None
    if not ok:
        for perm in itertools.permutations(range(3)):
            ok2,diag2=check(maps[perm[0]],maps[perm[1]],maps[perm[2]])
            if ok2: ok,diag,permused=ok2,diag2,list(perm); break
    R[name]={"size":c["size"],"exact_equation":bool(ok),"diag":diag,"map_perm_used":permused,"kind":c.get("kind")}
json.dump(R,open(os.path.join(OUT,"audit_w2_all_phase5.json"),"w"),indent=1)
for k,v in R.items(): print(k,"exact",v["exact_equation"],"perm",v["map_perm_used"],"kind",v["kind"])
print("total",len(R),"all exact",all(v["exact_equation"] for v in R.values()))
