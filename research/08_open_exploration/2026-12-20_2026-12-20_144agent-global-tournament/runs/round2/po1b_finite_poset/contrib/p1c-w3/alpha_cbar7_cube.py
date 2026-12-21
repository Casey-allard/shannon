import numpy as np, time, json
from scipy.optimize import milp, LinearConstraint, Bounds
from pair_search_lib import GRAPHS, strong
B7=GRAPHS['Cbar7']
B7sq=strong(B7,B7); B7c=strong(B7sq,B7)
N=len(B7c)
edges=[(i,j) for i in range(N) for j in range(i+1,N) if B7c[i,j]]
M=np.zeros((len(edges),N))
for r,(i,j) in enumerate(edges): M[r,i]=1;M[r,j]=1
print('N',N,'edges',len(edges),flush=True)
t=time.time()
res=milp(c=-np.ones(N), integrality=np.ones(N), bounds=Bounds(0,1), constraints=LinearConstraint(M,-np.inf,np.ones(len(edges))), options={'time_limit':120,'mip_rel_gap':0.0})
dt=time.time()-t
x=np.rint(res.x).astype(int) if res.x is not None else None
out={'N':N,'edges':len(edges),'status':int(res.status),'message':res.message,'fun':float(res.fun) if res.fun is not None else None,'mip_gap':float(res.mip_gap) if hasattr(res,'mip_gap') else None,'mip_dual_bound':float(res.mip_dual_bound) if hasattr(res,'mip_dual_bound') else None,'time':dt,'support':np.where(x>0)[0].tolist() if x is not None else None}
print(json.dumps(out))
open('alpha_cbar7_cube.json','w').write(json.dumps(out))
