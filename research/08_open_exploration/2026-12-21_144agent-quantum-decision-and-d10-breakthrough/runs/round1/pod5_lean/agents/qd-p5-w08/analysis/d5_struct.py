import json, os, collections
root=os.getcwd()
with open(os.path.join(root,'seeds/d5_M367.txt')) as f: d5=[tuple(map(int,l.split())) for l in f if l.strip()]
I=set(d5)
print('I size',len(I))
for k in range(1,5):
    fib=collections.defaultdict(list)
    for p in I: fib[p[:k]].append(p[k:])
    cnt=collections.Counter(len(v) for v in fib.values())
    sets=collections.Counter(tuple(sorted(v)) for v in fib.values())
    print('prefix len',k,'buckets',len(fib),'fiber size hist',dict(sorted(cnt.items())),'distinct fiber sets',len(sets),'top repeats',sets.most_common(3)[0][1] if sets else 0)
    # sizes of intersection with products? maybe print common fiber sets
    if k>=2 and len(sets)<60:
        for s,c in sets.most_common(8): print('  repeat',c,'fiberset len',len(s))
# check whether I is union of Cartesian products A_j x B_j (trivially one per prefix)
# Try coordinate permutation to see if some 2-coordinate projection has few fibers with large fibers?
# Check linear relations mod7 satisfied by all points
import itertools
for coeffs in itertools.product(range(7),repeat=5):
    if coeffs==(0,)*5: continue
    vals={sum(c*x for c,x in zip(coeffs,p))%7 for p in I}
    if len(vals)<=2:
        print('affine constraint',coeffs,vals); break
else: print('no single linear constraint')
# Check whether I is a union of cosets of a subgroup? e.g. differences all in some subset
D=collections.Counter()
L=list(I)
for i in range(len(L)):
    for j in range(i):
        D[tuple((L[i][k]-L[j][k])%7 for k in range(5))]+=1
print('distinct difference vectors',len(D),'sample counts',D.most_common(5))
# Find differences with maximal multiplicity
print('max diff mult',max(D.values()))
# Check if I has translational symmetry
for v in itertools.product(range(7),repeat=5):
    if v==(0,)*5: continue
    if all(tuple((p[k]+v[k])%7 for k in range(5)) in I for p in I):
        print('translation symmetry',v); break
else: print('no translation symmetry')
