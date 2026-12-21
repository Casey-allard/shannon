#!/usr/bin/env python3
"""Phase 4: general (non-block-circulant) d-representation G_p search for Q_H.

M is 49d x 49d; diagonal blocks I_d; M_uv=0 on ordered non-edges; free dxd blocks on
directed edges (1274 edges). Analytic-gradient L-BFGS-B over complex edge blocks.
Seeds: clique-partition PSD (7 cliques of size 7, padded I_d), translation-orbit
clique-cover PSD, identity, random perturbations.
Usage: script.py d output.json [p-list]
"""
import json, sys, os, itertools, time
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qh_common_min import adjacency_Q, verts2, S0

THETA_Q = 5.216754752740535
VERTS, ADJ = adjacency_Q()
NV = 49
EDGES = [(i,j) for i in range(NV) for j in range(NV) if i!=j and ADJ[i,j]]
NE = len(EDGES)  # 1274
# index map
EIDX = {e:k for k,e in enumerate(EDGES)}

# clique partition of Q_H (7 cliques of size 7) found by MILP over maximal cliques (phase4 script)
# We recompute here quickly using stored vertices: cliques as vertex indices
CLIQUES = None

def get_clique_partition():
    # reconstruct a partition via simple greedy over known clique orbit? Use vertices from an explicit partition
    # found in the exploration run; hardcode from saved JSON if present in outputs, else compute by greedy
    import json as _json, os as _os
    return _json.load(open(_os.path.join(_os.path.dirname(__file__),'..','outputs','clique_partition.json')))

def build_M(blocks, d):
    M = np.zeros((NV*d, NV*d), dtype=complex)
    for v in range(NV):
        M[v*d:(v+1)*d, v*d:(v+1)*d] = np.eye(d)
    for k,(u,v) in enumerate(EDGES):
        M[u*d:(u+1)*d, v*d:(v+1)*d] = blocks[k]
    return M

def fg(x, d, p, tau=1e-12):
    dd = d*d
    blocks = (x[:NE*dd] + 1j*x[NE*dd:]).reshape(NE, d, d)
    M = build_M(blocks, d)
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    mask = s > tau
    val = float(np.sum(s[mask]**p)) / d
    w = np.zeros_like(s); w[mask] = p*s[mask]**(p-1.0)
    G = (U * w[None,:]) @ Vh / d
    # extract block gradients
    Gb = np.zeros((NE, d, d), dtype=complex)
    for k,(u,v) in enumerate(EDGES):
        Gb[k] = G[u*d:(u+1)*d, v*d:(v+1)*d]
    return val, np.concatenate([Gb.real.ravel(), Gb.imag.ravel()])

def seed_from_matrix(M, d):
    B = np.zeros((NE,d,d), dtype=complex)
    for k,(u,v) in enumerate(EDGES):
        B[k] = M[u*d:(u+1)*d, v*d:(v+1)*d]
    return np.concatenate([B.real.ravel(), B.imag.ravel()])

def clique_partition_matrix(d):
    # M = block diag J_7 per clique (permute not needed); padded with I_d on block? For d-representation use M1 tensor I_d
    M1 = np.zeros((NV,NV), dtype=complex)
    parts = get_clique_partition()
    for C in parts:
        for i in C:
            for j in C:
                M1[i,j] = 1.0
    return np.kron(M1, np.eye(d))

def orbit_clique_matrix(d):
    # translation-orbit clique cover PSD d=1 M1 from clique C; tensor I_d
    Cv=[(0,0),(0,1),(1,0),(1,1),(2,3),(2,4),(3,3),(3,4)]
    idx={v:i for i,v in enumerate(VERTS)}
    M1=np.zeros((NV,NV))
    for sh in VERTS:
        ind=np.zeros(NV)
        for c in Cv:
            ind[idx[((c[0]+sh[0])%7,(c[1]+sh[1])%7)]]=1.0
        M1 += np.outer(ind,ind)/8.0
    return np.kron(M1, np.eye(d))

def optimize(d, p, starts, maxiter=1000):
    best=(float('inf'),None)
    for x0 in starts:
        res=minimize(lambda x: fg(x,d,p), x0, jac=True, method='L-BFGS-B', options=dict(maxiter=maxiter, ftol=1e-15, gtol=1e-10))
        v=fg(res.x,d,p)[0]
        if v<best[0]: best=(float(v),res.x.copy())
    return best

def main():
    d=int(sys.argv[1]) if len(sys.argv)>1 else 2
    outp=sys.argv[2] if len(sys.argv)>2 else f'outputs/general_d{d}.json'
    ps=[float(x) for x in sys.argv[3].split(',')] if len(sys.argv)>3 else [0.05,0.1,0.2,0.3,0.5]
    rng=np.random.default_rng(1234+d)
    Mc=clique_partition_matrix(d); xc=seed_from_matrix(Mc,d)
    Mo=orbit_clique_matrix(d); xo=seed_from_matrix(Mo,d)
    out={'d':d,'theta_Q':THETA_Q,'value_clique_partition_seed':float(fg(xc,d,0.5)[0]),'num_free_edge_blocks':NE}
    for p in ps:
        starts=[xc,xo]
        for _ in range(3):
            starts.append(xc + rng.normal(size=xc.size)*rng.choice([0.02,0.1,0.3,1.0]))
        t=time.time()
        v,x=optimize(d,p,starts,maxiter=800)
        out[str(p)]={'best':v,'theta':THETA_Q,'ratio':v/THETA_Q,'below_theta':bool(v<THETA_Q),
                     'seed_clique_value':float(fg(xc,d,p)[0]),'seed_orbit_value':float(fg(xo,d,p)[0]),
                     'sec':time.time()-t}
        print(f"d={d} p={p}: clique_seed={out[str(p)]['seed_clique_value']:.5f} orbit_seed={out[str(p)]['seed_orbit_value']:.5f} best={v:.6f} ratio={v/THETA_Q:.5f} below={v<THETA_Q} ({time.time()-t:.1f}s)", flush=True)
        np.save(outp.replace('.json',f'_best_d{d}_p{p}.npy'), x)
    json.dump(out, open(outp,'w'), indent=1)

if __name__=='__main__':
    main()
