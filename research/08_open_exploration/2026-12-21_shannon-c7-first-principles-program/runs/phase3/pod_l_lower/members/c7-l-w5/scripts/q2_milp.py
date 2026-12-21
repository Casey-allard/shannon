#!/usr/bin/env python3
"""HiGHS MILP attempt for alpha(Q^2) (time-limited; records incumbent/bound)."""
import itertools, json, math, os, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
HERE = os.path.dirname(os.path.abspath(__file__))
B = (1, 2, 3)
def red(x):
    c = x[0] % 7
    return ((x[1]-c*B[1]) % 7, (x[2]-c*B[2]) % 7)
def main():
    S = {red(x) for x in itertools.product((6,0,1),repeat=3) if any(v!=0 for v in x)}
    T = S | {(0,0)}
    verts = [(a,b) for a in range(7) for b in range(7)]
    idx = {v:i for i,v in enumerate(verts)}
    Tidx = sorted(idx[s] for s in T)
    add = [[idx[((verts[i][0]+verts[j][0])%7,(verts[i][1]+verts[j][1])%7)] for j in range(49)] for i in range(49)]
    adj = [0]*2401
    for u in range(49):
        for v in range(49):
            k = u*49+v; mask = 0
            for s in Tidx:
                uu = add[u][s]; base = uu*49
                for t in Tidx: mask |= 1 << (base + add[v][t])
            adj[k] = mask & ~(1 << k)
    rows=[]; cols=[]
    for x in range(2401):
        b = adj[x] >> (x+1)
        while b:
            low = b & -b
            j = x+1 + low.bit_length()-1
            rows.append(len(rows)//2); cols.append(x); rows.append(len(rows)//2); cols.append(j)
            b ^= low
    # fix row ids correctly
    m = len(rows)//2
    row_idx = np.repeat(np.arange(m, dtype=np.int32), 2)
    col_idx = np.array(cols, dtype=np.int32)
    data = np.ones(2*m, dtype=np.float64)
    A = csr_matrix((data, (row_idx, col_idx)), shape=(m, 2401))
    t0=time.time()
    tl = float(os.environ.get('MILP_TIME','45'))
    res = milp(c=-np.ones(2401), integrality=np.ones(2401), bounds=Bounds(0,1),
               constraints=LinearConstraint(A, -np.inf*np.ones(m), np.ones(m)),
               options={'time_limit': tl, 'mip_rel_gap': 0.0, 'disp': False})
    out = {'num_edges': m, 'time_s': round(time.time()-t0,1),
           'success': bool(res.success), 'status': int(res.status), 'message': res.message,
           'fun': None if res.fun is None else float(res.fun),
           'incumbent': None if res.x is None else int(round(-res.fun)),
           'mip_gap': getattr(res, 'mip_gap', None),
           'mip_dual_bound': getattr(res, 'mip_dual_bound', None),
           'mip_node_count': getattr(res, 'mip_node_count', None)}
    if res.x is not None:
        ch=[i for i in range(2401) if res.x[i]>0.5]
        # verify
        ok=all(((adj[a]>>b)&1)==0 for ii,a in enumerate(ch) for b in ch[ii+1:])
        out['witness_size']=len(ch); out['witness_verified']=ok
        out['witness']=ch
        with open(os.path.join(HERE,'..','outputs','q2_milp_witness.txt'),'w') as f:
            for v in ch: f.write(f'{v}\n')
    with open(os.path.join(HERE,'..','outputs','q2_milp.json'),'w') as f:
        json.dump(out,f,indent=2)
    print(out)
if __name__=='__main__': main()
