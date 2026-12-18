import numpy as np, json, sys
from ortools.sat.python import cp_model
SRC="/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/"
def adj(P):
    d=np.abs(P[:,None,:]-P[None,:,:]); d=np.minimum(d,7-d)
    A=np.all(d<=1,axis=2); np.fill_diagonal(A,False); return A
def reduce_dom(A):
    alive=np.ones(len(A),bool); removed=[]
    changed=True
    while changed:
        changed=False
        idx=np.nonzero(alive)[0]
        N=A[np.ix_(idx,idx)].copy(); np.fill_diagonal(N,True)   # closed nbhds
        # u dominated-by... v removable if exists u!=v with N[u] subset N[v]
        Ni=N.astype(np.int32)
        inter=Ni@Ni.T          # |N[u] ∩ N[v]|
        sz=Ni.sum(1)
        sub=(inter==sz[:,None])   # sub[u,v]: N[u] ⊆ N[v]
        np.fill_diagonal(sub,False)
        # twins: N[u]=N[v] -> remove only one
        for vloc in range(len(idx)):
            us=np.nonzero(sub[:,vloc])[0]
            if len(us)>0:
                u=us[0]
                if sub[vloc,u] and u>vloc: continue   # twin: keep lower index... remove the higher
                alive[idx[vloc]]=False; removed.append((int(idx[vloc]),int(idx[u]))); changed=True
                break
    return alive, removed
def bip(A):
    n=len(A); col=-np.ones(n,int)
    for s in range(n):
        if col[s]>=0: continue
        col[s]=0; st=[s]
        while st:
            v=st.pop()
            for w in np.nonzero(A[v])[0]:
                if col[w]<0: col[w]=1-col[v]; st.append(w)
                elif col[w]==col[v]: return False
    return True
def alpha(A):
    m=cp_model.CpModel(); x=[m.NewBoolVar("") for _ in range(len(A))]
    for i,j in zip(*np.nonzero(np.triu(A))): m.Add(x[i]+x[j]<=1)
    m.Maximize(sum(x)); s=cp_model.CpSolver(); s.parameters.num_workers=16; s.parameters.max_time_in_seconds=300
    s.Solve(m); return s.ObjectiveValue(), s.BestObjectiveBound()
for f in sys.argv[1:]:
    P=np.loadtxt(SRC+f,dtype=np.int64); A=adj(P)
    alive,rem=reduce_dom(A)
    R=A[np.ix_(alive,alive)]
    print(f, "n",len(A),"after domination reduction",alive.sum(),"removed",len(rem),"bipartite?",bip(R),"alpha(orig)",alpha(A),"alpha(red)",alpha(R))
    json.dump({"removed":rem,"alive":np.nonzero(alive)[0].tolist()},open(f.replace(".txt","_domred.json"),"w"))
