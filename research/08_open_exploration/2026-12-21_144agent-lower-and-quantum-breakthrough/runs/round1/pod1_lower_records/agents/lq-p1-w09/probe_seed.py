import itertools, json, os
import numpy as np
import common

pts = common.load_seed(6)
print("M", len(pts))
# projections onto all subsets
print("\nprojection counts |proj_S| for subsets S:")
for k in range(1,7):
    vals=[]
    for S in itertools.combinations(range(6),k):
        pr=np.unique(pts[:,S],axis=0)
        vals.append((len(pr),S))
    vals.sort()
    print(" k=",k,"min",vals[0],"max",vals[-1])
    if k<=4:
        print("   all:", [(n,S) for n,S in vals])

# inspect slices on axes (0,4)
print("\naxes (0,4) slice sizes & details for big cells")
M=np.zeros((7,7),int)
for p in pts: M[p[0],p[4]]+=1
print(M)
for a,b in [(4,1),(0,2),(0,4),(6,0)]:
    I=pts[(pts[:,0]==a)&(pts[:,4]==b)][:, [1,2,3,5]]
    print(f"\ncell (x0={a},x4={b}) size {len(I)}")
    if len(I)<=20:
        print(I)
    else:
        print(" first 12 rows:", I[:12].tolist())
        # projection counts
        for k in range(1,5):
            ss=sorted(set((len(np.unique(I[:,S],axis=0)),S) for S in itertools.combinations(range(4),k)))
            print("  proj",k,ss[:8])
# difference multiset counts (autocorrelation): how many pairs at each difference vector?
# compute for each nonzero offset in {-1,0,1}^6? already zero conflicts.
# Look at coordinates 1..5 joint: is x4 a function of something?
# Check pairwise relation between coords 0 and 4: per x0, values of x4
print("\nx0 -> x4 histogram:")
for a in range(7):
    print(a, M[a].tolist())
print("\nCheck for periodicity: count of points invariant under shifts of coords")
P=set(map(tuple,pts.tolist()))
for j in range(6):
    cnt=sum(1 for p in P if tuple((p[k]+(1 if k==j else 0))%7 for k in range(6)) in P)
    print(" shift coord",j,"invariant pairs",cnt)
