import itertools, collections, math
import numpy as np

N=7
# Integer anchor of each 2x2 block, read from the ten-square graphic (mod 7).
anchors={'A':(0,0),'B':(0,2),'C':(1,4),'D':(2,6),'E':(2,1),'F':(3,3),'G':(4,5),'H':(4,0),'I':(5,2),'J':(6,4)}
labels=list(anchors); idx={a:i for i,a in enumerate(labels)}
block={}
for a,(x,y) in anchors.items():
    for dx in (0,1):
        for dy in (0,1): block[((x+dx)%N,(y+dy)%N)]=a
print('block cells',len(block),'dups',len(block)==sum(1 for _ in block))
holes=[(x,y) for x in range(N) for y in range(N) if (x,y) not in block]
print('holes',holes)
print('grid rows y=0..6:')
for y in range(N): print(y, ''.join(block.get((x,y),'.') for x in range(N)))
# C7^2 adjacency: both coords equal or cyclic-adjacent, at least one differs
def adj(p,q):
    dx=(p[0]-q[0])%N; dy=(p[1]-q[1])%N
    dx=min(dx,N-dx); dy=min(dy,N-dy)
    return (dx<=1 and dy<=1 and (dx or dy))
vertices=[(x,y) for x in range(N) for y in range(N)]
vi={v:i for i,v in enumerate(vertices)}
Adj=np.zeros((49,49),dtype=int)
for i in range(49):
 for j in range(49):
  if i!=j and adj(vertices[i],vertices[j]): Adj[i,j]=1
print('degrees',sorted(set(Adj.sum(1).tolist())))
blockidx=np.array([-1 if v not in block else idx[block[v]] for v in vertices])
# within-block check
print('within block degrees',[(a, int(Adj[np.ix_(blockidx==idx[a],blockidx==idx[a])].sum(1).min()), int(Adj[np.ix_(blockidx==idx[a],blockidx==idx[a])].sum(1).max())) for a in labels])
# counts from each block cell to each block label
cnt=np.array([[int(Adj[i, blockidx==j].sum()) for j in range(10)] for i in range(49) if blockidx[i]>=0])
print('block rows distinct patterns per label:')
for j in range(10): print(labels[j], sorted({tuple(r) for r in cnt[blockidx[blockidx>=0]==j]}))
print('equitable on blocks?', all(len({tuple(r) for r in cnt[blockidx[blockidx>=0]==j]})==1 for j in range(10)))
# hole neighbor count vectors to 10 blocks
for h in holes: print('hole',h,'to blocks', [int(Adj[vi[h],blockidx==j].sum()) for j in range(10)])
print('hole self-adj counts among holes:');
H=np.zeros((len(holes),len(holes)),int)
for i,h in enumerate(holes):
 for j,g in enumerate(holes): H[i,j]=int(adj(h,g))
print(H.sum(1).tolist())
# adjacency by distance to centres
# torus L1 distance to anchors
for h in holes:
  ds=[min((h[0]-a[0])%7,7-(h[0]-a[0])%7)+min((h[1]-a[1])%7,7-(h[1]-a[1])%7) for a in anchors.values()]
  print('dist',h,ds)
