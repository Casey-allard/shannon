#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact derivation constants for the 4-point (Delta_4) Terwilliger-Lasserre SDP on C7^3.

Definitions (de Laat-Machado-Oliveira-Vallentin k-point bound, arXiv:2304.05429 eq. (4)):

  Delta_k(G) = max  sum_x nu({x})
    s.t. nu(empty)=1,
         nu(S)=0 for every non-independent S in Sub(V,k),
         M_Q nu >= 0 for every independent Q in Sub(V,k-2),
         where (M_Q nu)_{S,T} = nu(Q union S union T), S,T in Sub(V,1)={empty} u V.

For k=3 (the prior "3-point Terwilliger SDP", Bucket 27):
  Q in {empty} u V.
For k=4 (this work):
  Q in {empty} u V u (independent pairs).
  The new PSD matrices are M_{0,w} for each independent pair {0,w}; by translation
  invariance there are n_pair_free = 15 such matrices (one per nonzero pair orbit
  non-adjacent to 0), each of size N+1 = 344 indexed by {empty} u Z7^3.

Symmetry:
  Gamma = Aut(C7^3) = Z7^3 rtimes H0,  |Gamma| = 343 * 48 = 16464,
  H0 = C2^3 rtimes S3 (coordinate sign flips x_j -> -x_j and coordinate permutations),
  |H0| = 48, acting on V = Z7^3, fixing 0.
  nu is Gamma-invariant by averaging.  Variables = Gamma-orbits of independent
  subsets of size <= 4 (anchored so one point is 0, i.e. H0 x S_{s-1} orbits).
"""
import itertools, math, json

m, d = 7, 3
N = m ** d
# irreducible Schur-Weyl blocks of H0 = C2^d rtimes S3 on C[Z7^3]
# parity split of R^7: even dim 4 (0,1,2,3), odd dim 3 (1,2,3)
# w = number of odd tensor factors; remaining d-w even factors carry S_{d-w} irrep lambda,
# odd factors carry S_w irrep mu; block size = dim GL_4(lambda) * dim GL_3(mu)
def partitions(n):
    out=[]
    def gen(rem,mx,cur):
        if rem==0: out.append(tuple(cur)); return
        for p in range(min(rem,mx),0,-1):
            cur.append(p); gen(rem-p,p,cur); cur.pop()
    gen(n,n,[]); return out

def gl_dim(lam, r):
    if not lam: return 1
    if len(lam)>r: return 0
    conj=[sum(1 for x in lam if x>j) for j in range(lam[0])]
    num=den=1
    for i,row in enumerate(lam):
        for j in range(row):
            num*= (r+j-i)
            den*= (row-j)+(conj[j]-i)-1
    return num//den

def sym_dim(lam):
    n=sum(lam)
    if n==0: return 1
    conj=[sum(1 for row in lam if row>j) for j in range(lam[0])]
    den=1
    for i,r in enumerate(lam):
        for j in range(r):
            den*= (r-j)+(conj[j]-i)-1
    return math.factorial(n)//den

blocks=[]
d_p,d_m=4,3
for w in range(d+1):
    ke,ko=d-w,w
    for lam in partitions(ke):
        for mu in partitions(ko):
            dl=gl_dim(lam,d_p); dm=gl_dim(mu,d_m)
            if dl==0 or dm==0: continue
            kb=dl*dm
            deg=math.comb(d,ko)*sym_dim(lam)*sym_dim(mu)
            blocks.append({"w":w,"ke":ke,"ko":ko,"lam":lam,"mu":mu,"block_dim":kb,
                           "multiplicity":deg,"is_trivial":(w==0 and lam==(d,))})
tot=sum(b["multiplicity"]*b["block_dim"] for b in blocks)
assert tot==N,(tot,N)
svec=sum(b["block_dim"]*(b["block_dim"]+1)//2 for b in blocks)
print("H0 blocks (d=3):")
for b in blocks:
    print(f"  w={b['w']} lam={b['lam']} mu={b['mu']} block={b['block_dim']:3d} x mult {b['multiplicity']:2d}  svec={b['block_dim']*(b['block_dim']+1)//2}")
print("n_blocks",len(blocks),"sum mult*block=N:",tot,"sum svec (unweighted block reps):",svec)
print("sum multiplicity*svec:",sum(b['multiplicity']*b['block_dim']*(b['block_dim']+1)//2 for b in blocks))
# with the constant (empty-set) direction: trivial block gains +1
svec_triv_plus=sum((b['block_dim']+1)*(b['block_dim']+2)//2 if b['is_trivial'] else b['block_dim']*(b['block_dim']+1)//2 for b in blocks)
print("sum svec with +1 constant in trivial block:",svec_triv_plus)
# adjacent / free pair classes
pair_classes=sorted(set(tuple(sorted((min(x,m-x) for x in v))) for v in itertools.product(range(m),repeat=d)))
adj=[c for c in pair_classes if max(c)<=1 and sum(c)>0]
free=[c for c in pair_classes if c not in adj and sum(c)>0]
print("pair classes:",len(pair_classes),"adjacent nonzero:",len(adj),"free nonzero:",len(free))
print("free pair classes:",free)
# stabilizer sizes of free pair classes
H0=[]
for perm in itertools.permutations(range(d)):
    for signs in itertools.product([1,m-1],repeat=d):
        M=[[0]*d for _ in range(d)]
        for i in range(d): M[i][perm[i]]=signs[i]
        H0.append(M)
import numpy as np
H0m=[np.array(M) for M in H0]
stab={}
for c in free:
    # representative w with coordinates = c sorted
    w=np.array(c,dtype=int)
    s=sum(1 for M in H0m if tuple((M@w)%m)==tuple(w))
    stab[str(c)]=s
print("Stab_H0 sizes by pair class:",stab)
print("pair-stabilizer G_w = Stab_H0(w) x Z2(swap) sizes:",{k:2*v for k,v in stab.items()})
