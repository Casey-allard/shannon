"""General lift CSP: pattern m (49 row counts) sum N. Build H_m on N vertices (x,i);
edges between distinct copies when x==x' or Q-adjacent rows. Find hom H_m -> complement(Q).
AC-3 + MRV with 49-bit domains; returns assignment or None."""
import sys, time, json
from qh_common import *
B=B_LINES[0]; S0set=set(S0(B)); verts=verts2(); n=49
ALL=(1<<49)-1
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
def lift_adj(m):
    rows=[]; N=0
    for x,cnt in enumerate(m):
        for i in range(cnt): rows.append(x); N+=1
    edges=[]; nbr=[[] for _ in range(N)]
    for a in range(N):
        for b in range(a+1,N):
            xa,xb=rows[a],rows[b]
            if xa==xb or ADJ[xa][xb]:
                edges.append((a,b)); nbr[a].append(b); nbr[b].append(a)
    return rows,edges,nbr
def solve_pattern(m, limit_nodes=1000000):
    global nodes
    nodes=0
    m=list(m); N=sum(m)
    rows,edges,nbr=lift_adj(m)
    dom=[ALL]*N
    def propagate(dom,queue=None):
        changed=True
        while changed:
            changed=False
            for (u,v) in edges:
                du=dom[u]; dv=dom[v]
                nd=0; x=du
                while x:
                    lb=x&-x; c=lb.bit_length()-1
                    if allowed_from[c]&dv: nd|=lb
                    x^=lb
                if nd!=du:
                    dom[u]=nd; changed=True
                    if nd==0: return False
                du=dom[v]; dv=dom[u]; nd=0; x=du
                while x:
                    lb=x&-x; c=lb.bit_length()-1
                    if allowed_from[c]&dv: nd|=lb
                    x^=lb
                if nd!=du:
                    dom[v]=nd; changed=True
                    if nd==0: return False
        return True
    # color-translation symmetry: fix max-degree vertex to color0
    r=max(range(N), key=lambda i: len(nbr[i]))
    dom[r]=1
    if not propagate(dom): return None
    assign=[-1]*N; assign[r]=0
    def dfs(dom,assign):
        global nodes
        nodes+=1
        if nodes>limit_nodes: return 'LIMIT'
        best=-1; bestc=100
        for i in range(N):
            if assign[i]<0:
                c=dom[i].bit_count()
                if c==0: return None
                if c<bestc: bestc=c; best=i
                if c==1: break
        if best<0: return assign[:]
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
    return dfs(dom,assign), rows
def verify_pattern(m, rows, assign):
    pts=[]
    for idx,c in enumerate(assign):
        if c<0: return False,None
        x=rows[idx]
        pts.append((x,c))
    # independent in Q^2: no two distinct with row diff in S0 and color diff in S0; note row diff 0 for same row -> color diff must outside S0
    ok=True
    for i in range(len(pts)):
        for j in range(i+1,len(pts)):
            xa,ya=pts[i]; xb,yb=pts[j]
            dx=((verts[xb][0]-verts[xa][0])%7,(verts[xb][1]-verts[xa][1])%7)
            dy=((verts[yb][0]-verts[ya][0])%7,(verts[yb][1]-verts[ya][1])%7)
            if dx in S0set and dy in S0set: ok=False; break
        if not ok: break
    return ok,pts
if __name__=='__main__':
    tests=[
      [0]*49,
    ]
    with open('outputs/q2_meta.json') as f: meta=json.load(f)
    # test pattern from phase3 (21)
    pass
