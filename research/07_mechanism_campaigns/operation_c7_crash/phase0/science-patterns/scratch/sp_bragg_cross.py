import numpy as np, collections
w=np.exp(2j*np.pi/7)
lines=[l.strip() for l in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt') if l.strip()]
codes=[set((int(t)//7,int(t)%7) for t in l.split()) for l in lines]
dirs=[(1,t) for t in range(7)]+[(0,1)]
def maxlines(C):
    vals=[]
    for u in dirs:
        c=np.bincount(np.array([(u[0]*x+u[1]*y)%7 for x,y in C]),minlength=7).max()
        vals.append((c,u))
    m=max(v for v,_ in vals)
    return [u for v,u in vals if v==m]
def sumset(C): return len({((a[0]+b[0])%7,(a[1]+b[1])%7) for a in C for b in C})
freqs=[(a,b) for a in range(7) for b in range(7) if (a,b)!=(0,0)]
out=collections.Counter(); matchc=collections.Counter()
for C in codes:
    us=maxlines(C); ss=sumset(C)
    F={ f: abs(sum(w**((f[0]*x+f[1]*y)%7) for x,y in C)) for f in freqs}
    top=max(F.values()); tops=[f for f in F if F[f]>top-1e-9]
    match=any(any((f[0]==t*u[0]%7 and f[1]==t*u[1]%7) for t in range(1,7)) for f in tops for u in us)
    out[(round(top/10,3), ss)]+=1
    matchc[(round(top/10,3),len(us),match)]+=1
print("M vs sumset:", sorted([(k,v) for k,v in out.items() if isinstance(k[0],float)]))
print("M vs #maxlines vs match:", matchc)
