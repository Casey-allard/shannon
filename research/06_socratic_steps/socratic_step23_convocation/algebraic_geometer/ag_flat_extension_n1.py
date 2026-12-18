import numpy as np, itertools, cvxpy as cp, json

def indep_sets(n, maxsize):
    V=list(range(7**n))
    def conf(a,b):
        d=[((a//(7**k))%7-(b//(7**k))%7)%7 for k in range(n)]
        return all(x in (0,1,6) for x in d)
    out=[()]
    for k in range(1,maxsize+1):
        for T in itertools.combinations(V,k):
            ok=all(not conf(T[i],T[j]) for i in range(k) for j in range(i+1,k))
            if ok: out.append(T)
    return out

n=1
sets=indep_sets(n,4)
idx={s:i for i,s in enumerate(sets)}
print('n_vars',len(sets),'sizes',{k:sum(1 for s in sets if len(s)==k) for k in range(5)})
y=cp.Variable(len(sets))
states=[s for s in sets if len(s)<=2]
m=len(states)
M=cp.Variable((m,m), symmetric=True)
cons=[M>>0, y[0]==1]
for a in range(m):
    for b in range(a,m):
        u=tuple(sorted(set(states[a])|set(states[b])))
        if u in idx: cons.append(M[a,b]==y[idx[u]])
        else: cons.append(M[a,b]==0)
cons += [y>=0]
obj=sum(y[idx[(v,)]] for v in range(7))
p=cp.Problem(cp.Maximize(obj), cons)
p.solve(solver='CLARABEL', tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11, max_iter=800)
print('status',p.status,'val',p.value)
Mv=np.array(M.value); ev=np.linalg.eigvalsh(Mv)
print('mineig',ev.min(), 'rank>1e-6', int((ev>1e-6).sum()), 'rank>1e-4', int((ev>1e-4).sum()), 'rank>1e-3', int((ev>1e-3).sum()))
# M1 submatrix: states of size<=1
sub=[i for i,s in enumerate(states) if len(s)<=1]
ev1=np.linalg.eigvalsh(Mv[np.ix_(sub,sub)])
print('M1 mineig',ev1.min(),'rank>1e-6',int((ev1>1e-6).sum()),'rank>1e-4',int((ev1>1e-4).sum()))
with open('ag_flat_extension_n1.json','w') as f: json.dump(dict(val=float(p.value), status=p.status, mineig=float(ev.min()), r2=[int((ev>1e-6).sum()),int((ev>1e-4).sum()),int((ev>1e-3).sum())], r1=[int((ev1>1e-6).sum()),int((ev1>1e-4).sum()),int((ev1>1e-3).sum())], nstates=m), f, indent=1)
