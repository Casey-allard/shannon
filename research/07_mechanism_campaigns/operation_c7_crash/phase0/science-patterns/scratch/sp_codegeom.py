import numpy as np, collections
lines=[l.strip() for l in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt') if l.strip()]
codes=[set((int(t)//7,int(t)%7) for t in l.split()) for l in lines]
for k in [0, 1, 2]:
    C=codes[k]
    print("code",k,sorted(C))
    for x in range(7):
        print(x, ''.join('#' if (x,y) in C else '.' for y in range(7)))
    print()
# Compute: distribution of "number of translations" x? e.g. how many 2x2 squares (cliques) does an optimum contain?
def n_squares(C):
    # 2x2 blocks {x,x+1} x {y,y+1} fully inside C
    return sum(1 for x in range(7) for y in range(7) if all(((x+a)%7,(y+b)%7) in C for a in (0,1) for b in (0,1)))
print("squares fully inside code (2x2 block):", collections.Counter(n_squares(C) for C in codes))
# count of "square-ish": pairs {(x,y),(x+1,y),(x,y+1),(x+1,y+1)} etc
# also the additive parallelograms: {a,b,c,d} with a+b=c+d (4 distinct)
def nil(C):
    from itertools import combinations
    cnt=collections.Counter()
    for a,b in combinations(C,2):
        cnt[((a[0]+b[0])%7,(a[1]+b[1])%7)]+=1
    return sum(1 for v in cnt.values() if v>=2)
print("additive pairs (pair sums with multiplicity>=2):", collections.Counter(nil(C) for C in codes).most_common(10))
