import numpy as np, time
from scipy.optimize import linprog
from explore_corners import *
C5=cycle(5); C7=cycle(7); Cb7=complement(C7)
graphs={'C5':C5,'C7':C7,'Cbar7':Cb7,'P6':path(6),'C9':cycle(9),'Pet':petersen()}

def phis_from_constraints(A, verts, w, mis, qv):
    n=A.shape[0]
    # LP max r: variables r,b; b>=r; b(I)<=1; q·(b/w)<=1; b>=0
    # maximize r = minimize -r
    # vars [b(0..n-1), r]
    c=np.zeros(n+1); c[-1]=-1
    Arows=[]; brows=[]
    for i in range(n):
        row=np.zeros(n+1); row[-1]=1; row[i]=-1  # r - b_i <=0 -> r<=b_i
        Arows.append(row); brows.append(0)
    for I in mis:
        row=np.zeros(n+1); row[list(I)]=1; Arows.append(row); brows.append(1)
    for q in qv:
        row=np.zeros(n+1); row[:n]=q/w; Arows.append(row); brows.append(1)
    res=linprog(c,A_ub=np.array(Arows),b_ub=np.array(brows),bounds=[(0,None)]*n+[(None,None)],method='highs')
    if not res.success: return None,None
    return float(res.x[-1]), float(1/res.x[-1])

for name,A in graphs.items():
    if A.shape[0]>25: continue
    t=time.time(); qv,cliques=qstab_vertices(A); mis=max_indep_sets(A); verts,w,qv2,mis2=c_corner_vertices(A)
    r,phi=phis_from_constraints(A,verts,w,mis,qv)
    print(f"{name:12s} n={A.shape[0]:2d} Qverts={len(qv):3d} Cverts={len(verts):3d} phi={phi:.10f} r={r:.10f} time={time.time()-t:.2f}s")
    # save vertices
    np.save(f'verts_{name}.npy', verts)
    np.save(f'w_{name}.npy', w)
    np.save(f'qverts_{name}.npy', qv)
    import json
    json.dump({'mis':[list(x) for x in mis],'cliques':[list(x) for x in cliques]}, open(f'facets_{name}.json','w'))
