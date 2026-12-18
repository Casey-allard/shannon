import numpy as np, cvxpy as cp, json, time, itertools
zeta = np.exp(2j*np.pi/7)

def solve_pattern(r, s):
    d = cp.Variable(r)
    cons = []
    for i in range(r):
        if s[i] == 1: cons.append(d[i] >= 0)
        else: cons.append(d[i] <= 0)
    cons.append(cp.sum(cp.multiply(np.array(s,float), d)) == 1)
    F0 = cp.diag(d)
    F1 = cp.Variable((r,r), complex=True)
    objs=[]
    for w in range(7):
        W = F0 + F1*(zeta**w) + F1.H*(zeta**(-w))
        P = cp.Variable((r,r), hermitian=True); N = cp.Variable((r,r), hermitian=True)
        cons += [P >> 0, N >> 0, W == P - N]
        objs.append(cp.real(cp.trace(P))+cp.real(cp.trace(N)))
    prob = cp.Problem(cp.Minimize(sum(objs)), cons)
    prob.solve(solver='CLARABEL')
    return prob.status, float(prob.value), np.round(d.value,5).tolist()

out=[]
for r in [1,2,3,4,5]:
    best=None
    pats = list(itertools.product([1,-1], repeat=r)) if r<=4 else [(1,)+(1,)*(r-1),(1,)+( -1,)*(r-1), tuple([1,-1]*(r//2)+[1]*(r%2))]
    # dedupe global sign: fix s[0]=1
    pats = [s for s in pats if s[0]==1]
    for s in pats:
        try:
            st,val,dv = solve_pattern(r, list(s))
            if best is None or val < best[0]: best=(val,s,st,dv)
        except Exception as e:
            print('ERR',r,s,repr(e))
    print(json.dumps(dict(r=r, val=round(best[0],6), sign=list(best[1]), status=best[2], d=best[3]))); out.append(dict(r=r,val=best[0],sign=list(best[1]),d=best[3]))
json.dump(out, open('block_trace_fit_results.json','w'), indent=1)