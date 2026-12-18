import numpy as np, collections, itertools, random
w=np.exp(2j*np.pi/7)
lines=[l.strip() for l in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt') if l.strip()]
codes=[set((int(t)//7,int(t)%7) for t in l.split()) for l in lines]

# top Fourier freq vs best-line normal (u=(1,t) or (0,1)): use same dirs as hyper980
dirs=[(1,t) for t in range(7)]+[(0,1)]
def maxline(C):
    best=0; arg=None
    for u in dirs:
        c=np.bincount(np.array([ (u[0]*x+u[1]*y)%7 for x,y in C]),minlength=7).max()
        if c>best: best=c; arg=u
    return best,arg

agree=0; res=collections.Counter()
for C in codes:
    b,u=maxline(C)
    F={ (a,bb): abs(sum(w**((a*x+bb*y)%7) for x,y in C)) for a in range(7) for bb in range(7) if (a,bb)!=(0,0)}
    top=sorted(F.items(), key=lambda kv:-kv[1])[0]
    # is top freq a scalar multiple (in first 6) of u? or equal
    match = any((top[0][0]==t*u[0]%7 and top[0][1]==t*u[1]%7) for t in range(1,7))
    agree += match
    res[(b,round(top[1],2),match)]+=1
print("top Fourier freq matches line normal up to scale:", agree, "/", len(codes))
print(collections.Counter((k[0],k[1]) for k in res for _ in range(res[k])).most_common(20))

# number of top frequencies equal max
ntop=collections.Counter()
for C in codes:
    vals=[abs(sum(w**((a*x+bb*y)%7) for x,y in C)) for a in range(7) for bb in range(7) if (a,bb)!=(0,0)]
    m=max(vals); ntop[sum(1 for v in vals if v>m-1e-9)]+=1
print("number of tied top freqs", ntop)

# additive energy / sumset null
def ae(C):
    cnt=collections.Counter()
    for a in C:
        for b in C:
            cnt[((a[0]+b[0])%7,(a[1]+b[1])%7)]+=1
    return sum(v*v for v in cnt.values()), len(cnt)
obs=collections.Counter(ae(C) for C in codes)
print("observed (energy,sumset) hist:", obs)
random.seed(1)
null=collections.Counter()
allpts=[(i,j) for i in range(7) for j in range(7)]
for _ in range(3000):
    C=random.sample(allpts,10)
    null[ae(C)[1]]+=1
print("random sumset size dist", null.most_common(15))
