import numpy as np, cvxpy as cp

def c7_complement():
    def adj(i,j):
        d=(i-j)%7
        return d in (2,3,4,5)
    return list(range(7)), adj

def level2_complement(signed=False):
    V,adj=c7_complement()
    singles=[(i,) for i in range(7)]
    pairs=[(i,(i+1)%7) for i in range(7)]
    states=[()]+singles+pairs
    idx={s:k for k,s in enumerate(states)}
    y=cp.Variable(len(states))
    K=len(states)
    Mat=cp.Constant(np.zeros((K,K)))
    for a,S in enumerate(states):
        for b,T in enumerate(states):
            U=tuple(sorted(set(S)|set(T)))
            if U in idx:
                E=np.zeros((K,K)); E[a,b]=1.0
                Mat=Mat+cp.Constant(E)*y[idx[U]]
    cons=[Mat>>0, y[0]==1]
    if not signed:
        cons.append(y>=0)
    obj=cp.Maximize(cp.sum(y[idx[s]] for s in singles))
    prob=cp.Problem(obj,cons)
    prob.solve(solver='CLARABEL')
    return prob.value, y.value, prob.status

if __name__=='__main__':
    for signed in (False,True):
        v,y,st=level2_complement(signed)
        print('signed' if signed else 'plus', 'Las2(C7bar)=', v, st)
        print(np.round(y,6))
