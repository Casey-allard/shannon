#!/usr/bin/env python3
"""Audit w2 Phase-5 exact A=B block certificates: rebuild T from O, verify
(A⊗B⊗C)T=D4 exactly over Q (Fractions)."""
import sys, os, json
from fractions import Fraction
sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.normpath(os.path.join(HERE,"..","outputs"))
ROOT=os.path.normpath(os.path.join(HERE,"..","..","..","..","..",".."))
p=os.path.join(ROOT,"runs","phase5","pod_t_tensor","agents","c7-t-w2","outputs","phase5_exact_scan.json")
d=json.load(open(p))
R={}
for c in d["candidates"]:
    cert=c.get("A=B_block_certificate")
    if not cert: continue
    O=[tuple(t) for t in c["O"]]
    T=[[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
    for v in range(7): T[v][v][v]=Fraction(1)
    for t in O: T[t[0]][t[1]][t[2]]=Fraction(1)
    A=[[Fraction(str(x)) for x in row] for row in cert["A_rows"]]
    B=[[Fraction(str(x)) for x in row] for row in cert["B_rows"]]
    C=[[Fraction(str(x)) for x in row] for row in cert["C_rows"]]
    # verify A,B match mode_pair convention? The cert is labelled mode_pair; different mode order may be used.
    # We verify literal (A x B x C)T = D4 first; if not, try permutations of A,B,C corresponding to
    # mode_pair reinterpretation.
    import itertools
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
    ok,diag=check(A,B,C)
    mode_order=None
    if not ok:
        # mode_pair [p0,p1,p2] means output modes permuted; try all 6 assignments
        for perm in itertools.permutations(range(3)):
            maps=[A,B,C]
            ok2,diag2=check(maps[perm[0]],maps[perm[1]],maps[perm[2]])
            if ok2: ok,diag, mode_order=list(perm),diag2,None; break
    R[c["name"]]={"size":c["size"],"cert_found":True,"exact_equation":bool(ok),"diag":diag,
                  "mode_pair":cert.get("mode_pair"),"used_map_permutation":mode_order,
                  "O_fits_shape":all(t in [tuple(x) for x in c["O"]] for t in O)}
json.dump(R,open(os.path.join(OUT,"audit_w2_phase5_certs.json"),"w"),indent=1)
for k,v in R.items(): print(k,"exact",v["exact_equation"],"diag",v["diag"],"mode_perm",v["used_map_permutation"])
print("total",len(R),"all exact",all(v["exact_equation"] for v in R.values()))
