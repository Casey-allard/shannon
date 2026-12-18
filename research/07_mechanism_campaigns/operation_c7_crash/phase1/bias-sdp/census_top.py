import numpy as np, itertools, collections
lines=open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt').read().split('\n')
sets=[tuple(map(int,l.split())) for l in lines if l.strip()]
w=np.exp(2j*np.pi/7)
labs=[(a,b) for a in range(7) for b in range(7)]
chars=np.array([[w**((a*(i//7)+b*(i%7))%7) for i in range(49)] for a,b in labs])
def orbit(a,b):
    # sign changes and coordinate swap, and - (note: -1 = +6; sign changes already cover -1 on both coords only)
    vals=set()
    for sa in (1,-1):
        for sb in (1,-1):
            for x,y in ((sa*a%7,sb*b%7),(sa*b%7,sb*a%7)):
                vals.add((x,y))
    return frozenset(vals)
orbits={}
for a in range(7):
    for b in range(7):
        if (a,b)==(0,0): continue
        o=orbit(a,b)
        if o not in orbits: orbits[o]=(a,b)
print('num orbits',len(orbits))
for o,rep in orbits.items(): print(sorted(o)[:3], '...', rep, 'size',len(o))
topcnt=collections.Counter(); top_orb=collections.Counter(); mult=collections.Counter()
for s in sets:
    v=np.zeros(49); v[list(s)]=1.0
    ab=np.abs(chars@v); ab[0]=0
    m=ab.max(); idx=np.where(ab>0.999*m)[0]
    topcnt[len(idx)]+=1
    a,b=labs[idx[0]]; o=orbit(a,b); top_orb[(a,b)]+=1
    mult[(len(idx),tuple(sorted(set(orbit(*labs[i]) for i in idx), key=str)))]+=1
print('top ties count',dict(topcnt))
print('top orbits by representative:')
agg=collections.Counter()
for (a,b),c in top_orb.items():
    o=orbit(a,b); rep=min(o); agg[rep]+=c
for k,v in sorted(agg.items(), key=lambda t:-t[1]): print(k,v)