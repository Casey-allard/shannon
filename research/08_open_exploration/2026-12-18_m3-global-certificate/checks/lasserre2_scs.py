#!/usr/bin/env python3
"""Direct sparse SCS formulation of the symmetry-reduced Lasserre-2 SDP.

CVXPY's symbolic construction of 20 dense ~173x173 PSD expressions allocated ~55GB.
We instead pass the cone problem directly: variables are only the 38,862 moment
orbit values; each PSD block slack is a scaled triangle vector (diag unchanged,
off-diagonal sqrt(2) times the symmetric entry), per SCS's svec convention.
"""
import json, sys, time
import numpy as np
from scipy.sparse import coo_matrix
import scs

import lasserre2_sdp as L

def build_data(n=3,s=0.6,cuts=False):
    t=time.time(); B=L.build(n,s); print('build sec',time.time()-t,flush=True)
    N=B['N']; M=B['M']; eqp=B['eq_pairs']
    rows=[]; cols=[]; vals=[]; b=[]; r=0
    # y[0] = 1 and y[u0 q] = y[q] for all degree<=3 orbits
    b.append(1.0); rows.append(r); cols.append(0); vals.append(1.0); r+=1
    for a,bb in eqp:
        if a==bb: continue
        b.append(0.0)
        rows += [r,r]; cols += [int(a),int(bb)]; vals += [1.0,-1.0]; r+=1
    m_eq=r
    # optional basic simplex-valid degree-2 cut inequalities
    if cuts:
        # L(x0^2) <= L(x0) = 1/N
        coef=np.zeros(M); np.add.at(coef,B['pair_ids'],1.0/(N*N))
        nz=np.flatnonzero(coef)
        b.append(1.0/N)
        rows += [r]*len(nz); cols += [int(x) for x in nz]; vals += [float(coef[x]) for x in nz]; r+=1
        # L(x0 x_j) >= 0 for all j (cosine expansion; translation-invariant moments)
        for j in range(N):
            fj=B['freq'][j]
            coef=np.zeros(M)
            for k,f in enumerate(B['freq']):
                ang=2*np.pi*sum(f[t]*fj[t] for t in range(n))/7
                coef[int(B['pair_ids'][k])] += np.cos(ang)/(N*N)
            nz=np.flatnonzero(coef)
            b.append(0.0)
            rows += [r]*len(nz); cols += [int(x) for x in nz]; vals += [-float(coef[x]) for x in nz]; r+=1
        print('added cuts: 1 <= + ',N,' xixj>=0',flush=True)
    n_ineq=r-m_eq
    block_dims=[]
    for _,Bs,ids in B['blocks']:
        d=len(Bs); block_dims.append(d); tri=np.triu_indices(d)
        # ids are aligned to tri in row-major np.triu_indices order
        for t in range(len(ids)):
            i,j=tri[0][t],tri[1][t]
            rows.append(r); cols.append(int(ids[t])); vals.append(-1.0 if i==j else -np.sqrt(2.0)); b.append(0.0); r+=1
    # localizer: entries = y[lids]/N
    dloc=N+1; ltri=B['ltri']; lc=1.0/N
    for t in range(len(B['lids'])):
        i,j=ltri[0][t],ltri[1][t]
        rows.append(r); cols.append(int(B['lids'][t])); vals.append(-lc if i==j else -lc*np.sqrt(2.0)); b.append(0.0); r+=1
    block_dims += [dloc]
    # objective: (1/N) sum_k lambda_k y[pair_id(k)]
    c=np.zeros(M); lam=np.empty(N)
    for k,f in enumerate(B['freq']):
        v=1.0
        for aa in f: v*=1.0+2.0*s*np.cos(2*np.pi*aa/7)
        lam[k]=v; c[int(B['pair_ids'][k])] += v/N
    A=coo_matrix((np.asarray(vals,dtype=np.float64),(np.asarray(rows,dtype=np.int64),np.asarray(cols,dtype=np.int64))),shape=(r,M)).tocsc()
    print('direct SDP data: nvar',M,'rows',r,'eq',m_eq,'blocks',block_dims[:3], 'nnz',A.nnz,flush=True)
    return dict(A=A,b=np.asarray(b),c=c,cone={'z':m_eq,'l':n_ineq,'s':block_dims},cuts=cuts)

def main():
    n=int(sys.argv[1]) if len(sys.argv)>1 else 1
    s=float(sys.argv[2]) if len(sys.argv)>2 else 0.6
    cuts=(len(sys.argv)>3 and sys.argv[3]=='cuts')
    data=build_data(n,s,cuts=cuts)
    t=time.time()
    sol=scs.solve(data,data['cone'],verbose=(n==1),eps_abs=1e-5,eps_rel=1e-5,max_iters=200000)
    print('SCS time',time.time()-t,'status',sol['info'].get('status'),'pobj',sol['info'].get('pobj'),'dobj',sol['info'].get('dobj'),'gap',sol['info'].get('gap'),'iter',sol['info'].get('iter'),flush=True)
    print('INFO', {k:sol['info'].get(k) for k in ('status','pobj','dobj','gap','res_pri','res_dual','iter')},flush=True)
    if n==3:
        import json as J
        out={'value':sol['info'].get('pobj'),'dobj':sol['info'].get('dobj'),'status':sol['info'].get('status'),'cuts':cuts,'info':{k:str(v) for k,v in sol['info'].items() if not isinstance(v,(list,dict))}}
        open(('lasserre2_n3_scs_cuts_result.json' if cuts else 'lasserre2_n3_scs_result.json'),'w').write(J.dumps(out,indent=2)+'\n')

if __name__=='__main__': main()
