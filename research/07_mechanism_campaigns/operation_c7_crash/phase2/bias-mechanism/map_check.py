import numpy as np, itertools
def load_optima():
    C=[]
    for line in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt'):
        v=[int(t) for t in line.split()]
        C.append(v)
    return C
w=np.exp(2j*np.pi/7)
raw=load_optima()[0]
for name, conv in [('div', lambda v:(v//7,v%7)), ('mod', lambda v:(v%7,v//7))]:
    P=[conv(v) for v in raw]
    # independence
    bad=0
    for i in range(10):
        for j in range(i+1,10):
            d=tuple((P[i][k]-P[j][k])%7 for k in range(2))
            if all(t in (0,1,6) for t in d): bad+=1
    S=sum(w**(sum(e*x for e,x in zip((1,3),p))%7) for p in P)
    print(name, 'bad pairs', bad, 'S(1,3)', abs(S)/10, 'counts', np.bincount([sum(e*x for e,x in zip((1,3),p))%7 for p in P], minlength=7))
    # max bias
    def f(ell): return abs(sum(w**(sum(e*x for e,x in zip(ell,p))%7) for p in P))/10
    print(' maxbias', max(f(e) for e in itertools.product(range(7),repeat=2) if e!=(0,0)))