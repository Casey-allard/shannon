import itertools, collections
D={2,3,4,5}
def adj(a,b):
    d=(a-b)%7
    return d in D
# triangles
tri=[t for t in itertools.combinations(range(7),3) if all(adj(a,b) for a,b in itertools.combinations(t,2))]
print("triangles", len(tri), tri)
# 4-cycles through 0
cyc=set()
for a in range(1,7):
  for b in range(1,7):
    for c in range(1,7):
      if adj(0,a) and adj(a,b) and adj(b,c) and adj(c,0) and len({0,a,b,c})==4:
        cyc.add(frozenset((0,a,b,c)))
print("distinct 4-vertex sets through 0 with a 4-cycle:", len(cyc))
# count 4-cycles (as cyclic orderings) per vertex
n4=0; per=collections.Counter()
for a in range(7):
 for b in range(7):
  for c in range(7):
   for d in range(7):
    if len({a,b,c,d})==4 and adj(a,b) and adj(b,c) and adj(c,d) and adj(d,a):
     n4+=1
print("oriented 4-cycles", n4, "undirected", n4//8)
# number of induced 4-cycles (no chord)
ind=0
for q in itertools.combinations(range(7),4):
    edges=[(a,b) for a,b in itertools.combinations(q,2) if adj(a,b)]
    if len(edges)==4: ind+=1
print("induced 4-cycles (sets)", ind)
# square 0-2-5-3: common neighbors, complement
q=(0,2,5,3)
print("square",q,"common nbrs", [v for v in range(7) if v not in q and all(adj(v,x) for x in q)])
print("nbrs of square union", set().union(*[{v for v in range(7) if adj(v,x)} for x in q]))
# Fano lines from difference set {1,2,4}: check against C7 and C7bar
lines=[frozenset((i, (i+1)%7, (i+3)%7)) for i in range(7)]
print("Fano lines", [sorted(l) for l in lines[:3]], "distinct",len(set(lines)))
# in C7bar, do Fano lines have all pairs edges?
for l in lines[:1]:
  print("line",sorted(l),"C7bar pair diffs",[ (a-b)%7 for a,b in itertools.combinations(l,2)])
# eigenvalues C7bar adjacency
import numpy as np
A=np.zeros((7,7))
for i in range(7):
 for j in range(7):
  if i!=j and (i-j)%7 in D: A[i,j]=1
w,v=np.linalg.eigh(A)
print("eig C7bar", np.round(w,4))
w2,v2=np.linalg.eigh(np.array([[1.0 if (i-j)%7 in {1,6} else 0 for j in range(7)] for i in range(7)]))
print("eig C7", np.round(w2,4))
