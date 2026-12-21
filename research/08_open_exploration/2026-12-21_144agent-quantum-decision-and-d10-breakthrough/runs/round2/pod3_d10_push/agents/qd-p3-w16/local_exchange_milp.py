#!/usr/bin/env python3
"""Exact local-exchange MILP for maximum independent set inside a coset's
allowed mask.

Given current fiber S (|S|=k, independent subset of allowed M) and outside
points P=M\\S, variables:
  r_s in {0,1} for s in S (removed from S)
  a_y in {0,1} for y in P (added)
Constraints:
  (1) for every 2^5 box B={b,b+1}^5 in Z7^5: sum_{y in P cap B} a_y <= 1
      (these cliques enforce exact independence among added points)
  (2) for every y in P: a_y <= sum_{s in B(y)} r_s, where
      B(y)={s in S : s~y} are the blockers of y.
Objective max sum a_y - sum r_s.  Optimum = alpha(M)-k exactly.
"""
from pathlib import Path
import itertools,json,sys,time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
RD=Path(__file__).resolve().parent; N=16807
POW=np.array([7**k for k in range(5)],dtype=np.int64)
OFFS5=np.array(list(itertools.product((-1,0,1),repeat=5)),dtype=np.int64)
def dec(idx): return np.stack([(idx//(7**k))%7 for k in range(5)],axis=-1)
def enc(d): return (np.asarray(d,dtype=np.int64)*POW).sum(axis=-1)
z=np.load(RD/'structure_data.npz')
used=z['used']; counts=z['counts']; offs=z['fiber_offs']; flat=z['fiber_flat']; allowed_arr=np.unpackbits(z['allowed_packed'],axis=1).astype(bool)[:,:N]
mask_groups={}
for i in range(len(used)): mask_groups.setdefault(allowed_arr[i].tobytes(),[]).append(i)
groups=sorted(mask_groups.values(),key=lambda v:-len(v))

def build_and_solve(i0,time_limit=60.0,mip_rel_gap=0.0):
    t0=time.time()
    k=int(counts[i0]); S=np.sort(flat[offs[i0]:offs[i0+1]]); M=allowed_arr[i0]
    Pall=np.flatnonzero(M); P=np.setdiff1d(Pall,S,assume_unique=True); np_=len(P)
    print('coset_i',i0,'k',k,'allowed',len(Pall),'outside',np_,flush=True)
    # blockers for each y in P via neighborhood offsets of S (map y->list positions)
    posS={int(y):j for j,y in enumerate(S)}
    Sset=set(posS)
    blockers=[[] for _ in range(np_)]
    Ppos={int(y):j for j,y in enumerate(P)}
    Sdig=dec(S)
    for j in range(k):
        nb=enc((Sdig[j][None,:]+OFFS5)%7)
        for y in nb.tolist():
            jj=Ppos.get(y)
            if jj is not None: blockers[jj].append(j)
    # box clique rows: each outside point belongs to 32 boxes b10 with b_j in {y_j-1,y_j}
    box_buckets={}
    Pdig=dec(P)
    # precompute 32 bit patterns
    bits=np.array(list(itertools.product((0,1),repeat=5)),dtype=np.int64)
    boxidx=enc((Pdig[:,None,:]-bits[None,:,:])%7).reshape(-1)  # (np*32)
    varidx=np.repeat(np.arange(np_),32)
    # group by boxidx
    order=np.argsort(boxidx,kind='stable')
    b_sorted=boxidx[order]; v_sorted=varidx[order]
    uniq,starts=np.unique(b_sorted,return_index=True)
    ends=np.r_[starts[1:],len(b_sorted)]
    box_rows=[]; box_cols=[]; box_vals=[]
    for r,(st,en) in enumerate(zip(starts,ends)):
        if en-st>=2:
            vs=v_sorted[st:en]
            # columns: k + vs
            box_rows.extend([r]*(en-st)); box_cols.extend((k+vs).tolist()); box_vals.extend([1.0]*(en-st))
    n_box=sum(1 for st,en in zip(starts,ends) if en-st>=2)
    # implication rows: a_j - sum r_s <=0
    imp_rows=[]; imp_cols=[]; imp_vals=[]
    for j in range(np_):
        r0=len(set()) # row index n_box+j
        imp_rows.append(n_box+j); imp_cols.append(k+j); imp_vals.append(1.0)
        for s in blockers[j]:
            imp_rows.append(n_box+j); imp_cols.append(s); imp_vals.append(-1.0)
    rows=box_rows+imp_rows; cols=box_cols+imp_cols; vals=box_vals+imp_vals
    nrows=n_box+np_; ncols=k+np_
    A=coo_matrix((vals,(rows,cols)),shape=(nrows,ncols)).tocsr()
    ub=np.zeros(nrows); ub[:n_box]=1.0; ub[n_box:]=0.0
    lb=np.full(nrows,-np.inf)
    c=np.zeros(ncols); c[:k]=1.0; c[k:]=-1.0
    print('built MILP rows',nrows,'cols',ncols,'nnz',A.nnz,'build_time',round(time.time()-t0,2),flush=True)
    t1=time.time()
    r=milp(c=c,integrality=np.ones(ncols),bounds=Bounds(0,1),
           constraints=LinearConstraint(A,lb,ub),
           options={'mip_rel_gap':mip_rel_gap,'time_limit':time_limit,'presolve':True})
    dt=time.time()-t1
    info={'coset_i':i0,'k':k,'allowed':int(len(Pall)),'outside':int(np_),'nrows':int(nrows),'ncols':int(ncols),'nnz':int(A.nnz),
          'status':int(r.status),'message':str(r.message),'fun':None if r.fun is None else float(r.fun),
          'seconds_solve':round(dt,2)}
    for attr in ['mip_gap','mip_dual_bound','mip_node_count']:
        if hasattr(r,attr): info[attr]=getattr(r,attr)
    if r.x is not None:
        x=np.rint(r.x).astype(int)
        R=[int(S[j]) for j in range(k) if x[j]==1]
        Y=[int(P[j]) for j in range(np_) if x[k+j]==1]
        info['removed']=R; info['added']=Y; info['gain']=len(Y)-len(R)
        info['x_integrality_max_dev']=float(np.max(np.abs(r.x-np.rint(r.x))))
    print('MILP status',info['status'],info['message'],'fun',info['fun'],'gap',info.get('mip_gap'),'dual',info.get('mip_dual_bound'),'nodes',info.get('mip_node_count'),'gain',info.get('gain'),'time',info['seconds_solve'],flush=True)
    return info

def main():
    groups_large=[g for g in groups if int(counts[g[0]])>=300]
    target_group=int(sys.argv[1]) if len(sys.argv)>1 else 0
    tl=float(sys.argv[2]) if len(sys.argv)>2 else 60.0
    g=groups_large[target_group]
    print('solving large group index',target_group,'ncosets',len(g),'fiber_size',int(counts[g[0]]))
    info=build_and_solve(g[0],time_limit=tl)
    tag=f'group{target_group}_k{int(counts[g[0]])}'
    with open(RD/f'local_exchange_{tag}.json','w') as f: json.dump(info,f,indent=1)
    print('saved',f'local_exchange_{tag}.json')
if __name__=='__main__': main()
