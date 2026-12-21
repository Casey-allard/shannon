import numpy as np, time
from explore_closure import *
from vertices_exact import C_vertices, cycle

A7=cycle(7)
pts,labels,qv=C_vertices(A7)
pts=[np.array(p) for p in pts]
print("C(C7) vertices",len(pts))
t=time.time()
# test pairs among C7 vertices on C7 x C7
P=strong_product(A7,A7)
best=(0,None,None,None)
viol=[]
for i,b in enumerate(pts):
    for j,c in enumerate(pts):
        W=np.outer(b,c)
        val,supp=weighted_indep(P,W,need_support=True)
        if val>best[0]: best=(val,i,j,supp)
        if val>1+1e-7:
            viol.append((val,i,j,supp))
            print("VIOLATION",val,"i",i,"j",j,"b",b,"c",c,"supp",supp)
            break
    if viol: break
print("best val",best[0],"i,j",best[1],best[2],"time",time.time()-t)
if best[0]>1:
    val,i,j,supp=best
    print("b=",pts[i].tolist()); print("c=",pts[j].tolist())
    for k in supp: print("  vertex",divmod(k,7))
# also test C7 x small graphs with full vertices
small=[]
for n in (2,3,4):
    for A in all_unlabeled_graphs(n): small.append(A)
# C5
A5=cycle(5); small.append(A5)
for gi,A in enumerate(small):
    try: vp,_,_=C_vertices(A)
    except Exception as e:
        print("vertex fail graph",gi,e); continue
    vp=[np.array(p) for p in vp]
    PP=strong_product(A7,A)
    found=False
    for i,b in enumerate(pts):
        for j,c in enumerate(vp):
            val,supp=weighted_indep(PP,np.outer(b,c),need_support=True)
            if val>1+1e-7:
                print("VIOLATION C7 x small",gi,"n",A.shape[0],"val",val,"i",i,"j",j)
                print("  b",b.tolist()); print("  c",c.tolist()); print("  A",A.astype(int).tolist()); print("  supp",supp)
                found=True; break
        if found: break
    print("tested small",gi,"n",A.shape[0],"vertices",len(vp),"found",found,flush=True)
    if found: break
