#!/usr/bin/env python3
"""Clarabel cross-check of the direct sparse Lasserre-2 SDP data (same cones as SCS)."""
import sys,time,json
import numpy as np
from scipy.sparse import csc_matrix
import clarabel
import lasserre2_scs as S

def main():
    n=int(sys.argv[1]) if len(sys.argv)>1 else 1
    cut=(len(sys.argv)>2 and sys.argv[2]=='cuts'); s=0.6
    D=S.build_data(n,s,cuts=cut); M=len(D['c']); A=D['A']; b=D['b']; c=D['c']; cd=D['cone']
    cones=[]
    if cd.get('z',0): cones.append(clarabel.ZeroConeT(int(cd['z'])))
    if cd.get('l',0): cones.append(clarabel.NonnegativeConeT(int(cd['l'])))
    for k in cd['s']: cones.append(clarabel.PSDTriangleConeT(int(k)))
    # Clarabel's PSDTriangleConeT expects column-major upper triangle, i.e.
    # CVXPY's TriangleKind.UPPER uses np.tril_indices row-major to unpack.
    # Our SCS-order rows are np.triu_indices row-major; reorder each block.
    z=int(cd.get('z',0)); l=int(cd.get('l',0)); order=list(range(z+l)); start=z+l
    for d in cd['s']:
        tu=np.triu_indices(d); idx={tuple(p):i for i,p in enumerate(zip(*tu))}
        tl=np.tril_indices(d)
        perm=np.array([idx[(min(a,b),max(a,b))] for a,b in zip(*tl)],dtype=np.int64)
        order.extend((start+perm).tolist()); start+=d*(d+1)//2
    order=np.asarray(order,dtype=np.int64)
    A=A[order,:]; b=b[order]
    P=csc_matrix((M,M))
    settings=clarabel.DefaultSettings(); settings.verbose=True
    t=time.time(); solver=clarabel.DefaultSolver(P,c,A,b,cones,settings); sol=solver.solve(); print('clarabel sec',time.time()-t,flush=True)
    print('STATUS',sol.status,'obj',sol.obj_val,'gap',None,'iter',getattr(sol,'iterations',None),flush=True)
    print(sol)
    if n==3:
        out={'value':float(sol.obj_val),'status':str(sol.status),'cuts':cut}
        open(('lasserre2_n3_clarabel_cuts_result.json' if cut else 'lasserre2_n3_clarabel_result.json'),'w').write(json.dumps(out,indent=2)+'\n')
if __name__=='__main__': main()
