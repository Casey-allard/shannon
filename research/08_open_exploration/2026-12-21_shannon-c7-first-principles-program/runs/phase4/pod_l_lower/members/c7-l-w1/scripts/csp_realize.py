"""CSP: given support S (rows), find f:S->Z7^2 with f(x)-f(y) not in S0 for every
edge xy of Q[S].  MRV + forward checking backtracking; returns assignment or None."""
import itertools, json, sys, time
from qh_common import *
B=B_LINES[0]; S0set=S0(B); verts=verts2(); idx={v:i for i,v in enumerate(verts)}; n=49
Sdiff=set(S0set)  # S union {0}, symmetric size27; nonallowed differences
allcols=list(range(49))
# adjacency matrix on Q indices
ADJ=[[False]*49 for _ in range(49)]
for i in range(49):
    for j in range(49):
        if i!=j:
            d=((verts[j][0]-verts[i][0])%7,(verts[j][1]-verts[i][1])%7)
            ADJ[i][j]= d in Sdiff
# allowed neighbors per color difference: c' such that c'-c not in Sdiff
allowed_after=[[j for j in range(49) if ((verts[j][0]-verts[i][0])%7,(verts[j][1]-verts[i][1])%7) not in Sdiff] for i in range(49)]
nodes=0
def solve_support(S):
    global nodes
    nodes=0
    S=list(S); m=len(S)
    # induced edges in local indices
    nbr=[[] for _ in range(m)]
    for a in range(m):
        for b in range(a+1,m):
            if ADJ[S[a]][S[b]]: nbr[a].append(b); nbr[b].append(a)
    # quick necessary: degree <=? colors 49, each neighbor forbids27; maybe
    dom=[list(allcols) for _ in range(m)]
    assign=[-1]*m
    def set_domain_reduce(dom2):
        # dom is list of lists/sets; we'll copy when recursing
        pass
    def dfs(dom,assign):
        global nodes
        nodes+=1
        # pick unassigned with min domain
        best=-1; bestd=None
        for i in range(m):
            if assign[i]<0:
                if len(dom[i])==0: return None
                if best<0 or len(dom[i])<len(bestd):
                    best=i; bestd=dom[i]
                    if len(bestd)<=1: break
        if best<0: return assign[:]
        var=best
        # order values by maybe degree heuristic random; try
        for c in bestd:
            newassign=assign[:]; newassign[var]=c
            ndom=[None]*m
            ok=True
            for z in range(m):
                if newassign[z]>=0: continue
                dz=dom[z]
                if ADJ[S[z]][S[var]]:
                    # allowed colors for z given var=c: c' in c + allowed_after offsets; compute intersection
                    ndom[z]=list(set(dz)&allowed_colors_set[c])
                    if not ndom[z]: ok=False; break
                else:
                    ndom[z]=dz
            if not ok: continue
            res=dfs(ndom,newassign)
            if res is not None: return res
        return None
    # precompute allowed_colors[c]
    res=dfs(dom,assign)
    return res
allowed_colors=[[j for j in range(49) if ((verts[j][0]-verts[c][0])%7,(verts[j][1]-verts[c][1])%7) not in Sdiff] for c in range(49)]
allowed_colors_set=[set(x) for x in allowed_colors]
if __name__=='__main__':
    with open('outputs/size23_supports.json') as f: d=json.load(f)
    supp=d['orbits']
    print("orbits in partial list",len(supp))
    for key,Slist in supp.items():
        S=Slist[0]
        print("testing rep",S,"size",len(S),flush=True)
        t=time.time(); res=solve_support(S); dt=time.time()-t
        print("result", "SAT" if res is not None else "UNSAT","nodes",nodes,"time",round(dt,2),flush=True)
        if res is not None:
            pts=[(verts[S[i]], verts[res[i]]) for i in range(len(S))]
            print("assignment",res)
            # verify pairwise nonconflict in Q^2
            ok=all(not ( ((verts[S[j]][0]-verts[S[i]][0])%7,(verts[S[j]][1]-verts[S[i]][1])%7) in Sdiff and ((verts[res[j]][0]-verts[res[i]][0])%7,(verts[res[j]][1]-verts[res[i]][1])%7) in Sdiff) for i in range(len(S)) for j in range(i+1,len(S)))
            print("verified Q^2 independent",ok)
            with open('outputs/size23_witness.json','w') as f: json.dump({'support':S,'assignment':res,'points':[[list(verts[S[i]]),list(verts[res[i]])] for i in range(len(S))],'verified':ok},f,indent=1)
