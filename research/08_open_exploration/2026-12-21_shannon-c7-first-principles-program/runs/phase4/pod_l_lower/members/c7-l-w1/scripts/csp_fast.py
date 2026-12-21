"""AC-3 + MRV CSP: f:S -> Z7^2 with differences outside S0 on edges of Q[S]."""
import json, time, sys
from qh_common import *
B=B_LINES[0]; S0set=set(S0(B)); verts=verts2(); n=49
ALL=(1<<49)-1
# allowed_from[c]: bitmask of colors d such that d-c (coordinatewise) notin S0set
allowed_from=[0]*49
for c in range(49):
    m=0
    for d in range(49):
        dd=((verts[d][0]-verts[c][0])%7,(verts[d][1]-verts[c][1])%7)
        if dd not in S0set: m|=1<<d
    allowed_from[c]=m
ADJ=[[False]*49 for _ in range(49)]
for i in range(49):
    for j in range(49):
        if i!=j:
            dd=((verts[j][0]-verts[i][0])%7,(verts[j][1]-verts[i][1])%7)
            ADJ[i][j]= dd in S0set
nodes=0
def solve(S, fix0=True):
    global nodes
    nodes=0
    S=list(S); m=len(S)
    edges=[]; nbr=[[] for _ in range(m)]
    for a in range(m):
        for b in range(a+1,m):
            if ADJ[S[a]][S[b]]:
                edges.append((a,b)); nbr[a].append(b); nbr[b].append(a)
    dom=[ALL]*m
    def propagate(dom):
        changed=True
        while changed:
            changed=False
            for (u,v) in edges:
                du=dom[u]; dv=dom[v]
                nd=0; x=du
                while x:
                    lb=x&-x; c=lb.bit_length()-1
                    if allowed_from[c] & dv: nd|=lb
                    x^=lb
                if nd!=du:
                    dom[u]=nd; changed=True
                    if nd==0: return False
                # reverse direction
                du=dom[v]; dv=dom[u]
                nd=0; x=du
                while x:
                    lb=x&-x; c=lb.bit_length()-1
                    if allowed_from[c] & dv: nd|=lb
                    x^=lb
                if nd!=du:
                    dom[v]=nd; changed=True
                    if nd==0: return False
        return True
    if fix0:
        # fix color of vertex with highest induced degree to 0 (color-translation symmetry)
        r=max(range(m), key=lambda i: len(nbr[i]))
        dom[r]=1 # color 0 bit
        if not propagate(dom): return None
    def dfs(dom,assign):
        global nodes
        nodes+=1
        best=-1; bestc=100
        for i in range(m):
            if assign[i]<0:
                c=dom[i].bit_count()
                if c==0: return None
                if c<bestc: bestc=c; best=i
                if c==1: break
        if best<0:
            return assign[:]
        x=dom[best]; vals=[]
        while x:
            lb=x&-x; vals.append(lb.bit_length()-1); x^=lb
        for c in vals:
            na=assign[:]; na[best]=c
            nd=dom[:]; nd[best]=1<<c
            if not propagate(nd): continue
            res=dfs(nd,na)
            if res is not None: return res
        return None
    return dfs(dom,[-1]*m)
if __name__=='__main__':
    with open('outputs/size23_supports.json') as f: d=json.load(f)
    S=list(d['orbits'].values())[0][0]
    print("testing rep",S,flush=True)
    t=time.time(); res=solve(S); dt=time.time()-t
    print("result","SAT" if res is not None else "UNSAT","nodes",nodes,"time",round(dt,3),flush=True)
    if res is not None:
        pts=[(verts[S[i]],verts[res[i]]) for i in range(len(S))]
        ok=all(not ( ((pts[j][0][0]-pts[i][0][0])%7,(pts[j][0][1]-pts[i][0][1])%7) in S0set and ((pts[j][1][0]-pts[i][1][0])%7,(pts[j][1][1]-pts[i][1][1])%7) in S0set ) for i in range(len(pts)) for j in range(i+1,len(pts)))
        print("verified",ok,res)
        with open('outputs/size23_witness.json','w') as f: json.dump({'support':S,'assignment':res,'points':[[list(a),list(b)] for a,b in pts],'verified':ok},f,indent=1)
