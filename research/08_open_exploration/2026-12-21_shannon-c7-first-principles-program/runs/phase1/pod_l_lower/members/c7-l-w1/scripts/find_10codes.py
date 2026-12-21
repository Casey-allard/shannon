import numpy as np, json
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
from vbp_core import conflict_matrix
V,A=conflict_matrix(2)
edges=[(i,j) for i in range(49) for j in range(i+1,49) if A[i,j]]
consE=lil_matrix((len(edges),49))
for t,(i,j) in enumerate(edges): consE[t,i]=1; consE[t,j]=1
base=[LinearConstraint(consE.tocsr(), -np.inf, 1), LinearConstraint(np.ones((1,49)), [10],[10])]
rng=np.random.default_rng(2026); found=[]; codes=[]
extra=[]
for trial in range(60):
    c=-rng.random(49)
    res=milp(c=c, integrality=np.ones(49), bounds=Bounds(0,1), constraints=base+extra, options={'mip_rel_gap':0.0})
    if res.status!=0: continue
    code=tuple(sorted(i for i in range(49) if res.x[i]>0.5))
    if len(code)==10 and code not in found:
        found.append(code); codes.append([V[i] for i in code])
        row=lil_matrix((1,49))
        for i in code: row[0,i]=1
        extra.append(LinearConstraint(row.tocsr(), -np.inf, 9))
    if len(found)>=8: break
print("distinct 10-codes found:",len(found))
def inv(code):
    from collections import Counter
    cnt=Counter()
    for i in range(10):
        for j in range(i+1,10):
            dx=(code[i][0]-code[j][0])%7; dy=(code[i][1]-code[j][1])%7
            dx=min(dx,7-dx); dy=min(dy,7-dy)
            cnt[tuple(sorted((dx,dy)))] +=1
    return tuple(sorted(cnt.items()))
for k,code in enumerate(codes):
    print(k,code,"inv_same_as_0",inv(code)==inv(codes[0]))
with open('outputs/found_10codes.json','w') as f: json.dump([list(map(list,c)) for c in codes],f)
