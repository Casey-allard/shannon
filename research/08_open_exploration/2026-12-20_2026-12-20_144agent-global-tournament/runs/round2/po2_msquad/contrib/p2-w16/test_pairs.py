import numpy as np, time, sys, re, ast
sys.path.insert(0,'.')
from explore_submult import strong, q_multi, cycle, complement, path, petersen, T

def circ(n, dists):
    A=np.zeros((n,n),dtype=bool)
    for d in dists:
        for i in range(n): A[i,(i+d)%n]=True; A[(i+d)%n,i]=True
    return A
def frac(p,q): return circ(p,[d for d in range(1,p//2+1) if d<q])

# read q values from structured_q.out
qtab={}
for line in open("structured_q.out"):
    m=re.match(r"(\S+)\s+n=\s*\d+ e=\s*\d+ q=([\d.eE+-]+) phi=([\d.eE+-]+)",line)
    if m: qtab[m.group(1)]=float(m.group(2))

lib={"C5":cycle(5),"C7":cycle(7),"Cbar7":complement(cycle(7)),"C9":cycle(9),"Cbar9":complement(cycle(9)),
     "C11":cycle(11),"Pet":petersen(),"CbarPet":complement(petersen()),"P6":path(6),"C4":cycle(4),
     "E_10/3":frac(10,3),"barE_10/3":complement(frac(10,3)),"E_13/4":frac(13,4),"E_14/4":frac(14,4),
     "E_11/3":frac(11,3),"E_9/2":frac(9,2),"E_8/2":frac(8,2),"barE_8/2":complement(frac(8,2)),
     "circ11_123":circ(11,[1,2,3]),"circ10_12":frac(10,2),"circ9_12":circ(9,[1,2])}
# names chosen for pair screen; ensure all in qtab
names=[n for n in lib if n in qtab]
print("available",names)

pairs=[("P6","C7"),("P6","P6"),("P6","Cbar7"),("P6","C5"),("P6","C9"),("P6","Pet"),
       ("C7","Cbar7"),("C7","C7"),("C7","C9"),("C7","Cbar9"),("C7","Pet"),("C7","E_10/3"),
       ("C7","E_13/4"),("C7","circ10_12"),("Cbar7","Cbar7"),("Cbar7","C5"),("Cbar7","E_10/3"),
       ("C5","C9"),("C9","C9"),("Pet","Pet"),("Pet","C9"),("C9","Cbar9"),("C5","Cbar7"),
       ("E_10/3","E_10/3"),("E_10/3","barE_10/3"),("E_13/4","E_13/4"),("P6","E_10/3")]
for n1,n2 in pairs:
    if n1 not in lib or n2 not in lib: continue
    A=lib[n1]; B=lib[n2]; n=A.shape[0]*B.shape[0]
    if n>120: continue
    P=strong(A,B); M=np.eye(n)+T*P.astype(float)
    t0=time.time(); qp,x=q_multi(M,n_starts=min(256,64+8*n),iters=6000,seed=100)
    qa=qtab[n1]; qb=qtab[n2]; ratio=qp/(qa*qb)
    print(f"{n1:12s} x {n2:12s} n={n:3d} qp={qp:.12f} qa*qb={qa*qb:.12f} ratio={ratio:.9f} t={time.time()-t0:.1f}",flush=True)
