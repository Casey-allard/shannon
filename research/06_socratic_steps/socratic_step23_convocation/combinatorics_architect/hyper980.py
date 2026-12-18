import numpy as np, json, collections
base='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/'
with open(base+'stat_mech/980_optima.txt') as f:
    S=[tuple(map(int,l.split())) for l in f if l.strip()]
S=sorted(set(S))
print('unique sets', len(S))
sets=[np.array([(v//7, v%7) for v in s]) for s in S]
dirs=[(1,t) for t in range(7)]+[(0,1)]
def maxline(A):
    best=0
    for u in dirs:
        c=np.bincount((A@np.array(u))%7,minlength=7).max()
        best=max(best,int(c))
    return best
def sumset(A):
    return len(set((int(a[0]+b[0])%7,int(a[1]+b[1])%7) for a in A for b in A))
ml=np.array([maxline(A) for A in sets]); ss=np.array([sumset(A) for A in sets])
print('maxline dist', collections.Counter(ml.tolist()))
print('sumset dist', collections.Counter(ss.tolist()))
print('cross', collections.Counter(zip(ml.tolist(),ss.tolist())))
def nlines(A):
    m=maxline(A); c=0
    for u in dirs:
        cc=np.bincount((A@np.array(u))%7,minlength=7).max()
        if cc==m: c+=1
    return c
nl=np.array([nlines(A) for A in sets])
print('nlines dist', collections.Counter(nl.tolist()))
print('cross nl,ml', collections.Counter(zip(nl.tolist(),ml.tolist())))
