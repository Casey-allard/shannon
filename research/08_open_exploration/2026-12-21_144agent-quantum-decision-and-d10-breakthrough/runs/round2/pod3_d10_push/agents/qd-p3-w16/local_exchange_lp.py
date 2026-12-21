#!/usr/bin/env python3
"""LP relaxation of the exact local-exchange MILP (box cliques + blocker
implications) for every unique large allowed-mask group.  Returns an exact
upper bound floor(k + LP_opt) on alpha(allowed mask)."""
from pathlib import Path
import itertools,json,sys,time
import numpy as np
from scipy.optimize import linprog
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
bits=np.array(list(itertools.product((0,1),repeat=5)),dtype=np.int64)

def build_lp(i0):
    k=int(counts[i0]); S=np.sort(flat[offs[i0]:offs[i0+1]]); M=allowed_arr[i0]
    Pall=np.flatnonzero(M); P=np.setdiff1d(Pall,S,assume_unique=True); np_=len(P)
    Ppos={int(y):j for j,y in enumerate(P)}
    blockers=[[] for _ in range(np_)]
    Sdig=dec(S)
    for j in range(k):
        nb=enc((Sdig[j][None,:]+OFFS5)%7)
        for y in nb.tolist():
            jj=Ppos.get(y)
            if jj is not None: blockers[jj].append(j)
    # box clique rows
    Pdig=dec(P)
    boxidx=enc((Pdig[:,None,:]-bits[None,:,:])%7).reshape(-1)
    varidx=np.repeat(np.arange(np_),32)
    order=np.argsort(boxidx,kind='stable'); b_sorted=boxidx[order]; v_sorted=varidx[order]
    uniq,starts=np.unique(b_sorted,return_index=True); ends=np.r_[starts[1:],len(b_sorted)]
    box_rows=[];box_cols=[];box_vals=[]
    row=0
    for st,en in zip(starts,ends):
        if en-st>=2:
            vs=v_sorted[st:en]
            box_rows.extend([row]*(en-st)); box_cols.extend((k+vs).tolist()); box_vals.extend([1.0]*(en-st))
            row+=1
    n_box=row
    imp_rows=[];imp_cols=[];imp_vals=[]
    for j in range(np_):
        r=n_box+j
        imp_rows.append(r);imp_cols.append(k+j);imp_vals.append(1.0)
        for s in blockers[j]:
            imp_rows.append(r);imp_cols.append(s);imp_vals.append(-1.0)
    rows=box_rows+imp_rows;cols=box_cols+imp_cols;vals=box_vals+imp_vals
    nrows=n_box+np_; ncols=k+np_
    A=coo_matrix((vals,(rows,cols)),shape=(nrows,ncols)).tocsr()
    ub=np.zeros(nrows); ub[:n_box]=1.0; ub[n_box:]=0.0
    c=np.zeros(ncols); c[:k]=1.0; c[k:]=-1.0
    return A,ub,c,k,np_,int(M.sum())

def solve_group(gi,idxs):
    t0=time.time(); i0=idxs[0]; k=int(counts[i0]); A,ub,c,k,np_,allowed_size=build_lp(i0)
    tb=time.time()-t0
    # linprog: bounds 0<=x<=1 for all vars
    res=linprog(c, A_ub=A, b_ub=ub, bounds=[(0,1)]*len(c), method='highs', options={'time_limit':120.0})
    dt=time.time()-t0-tb
    fun=None if res.fun is None else float(res.fun)
    ub_alpha=None if fun is None else k+fun
    info={'group':gi,'ncosets':len(idxs),'coset_i':int(i0),'k':k,'allowed_size':allowed_size,'outside':int(np_),
          'nrows':int(A.shape[0]),'ncols':int(A.shape[1]),'nnz':int(A.nnz),'build_seconds':round(tb,2),
          'status':int(res.status),'message':str(res.message),'lp_fun':fun,'seconds':round(dt,2),
          'lp_upper_bound_alpha':ub_alpha,'floor_upper_bound_alpha':None if ub_alpha is None else int(np.floor(ub_alpha+1e-7))}
    print(json.dumps(info),flush=True)
    return info

if __name__=='__main__':
    out=[]
    which=sys.argv[1] if len(sys.argv)>1 else 'large'
    for gi,idxs in enumerate(groups):
        k=int(counts[idxs[0]])
        if which=='large' and k<300: continue
        info=solve_group(gi,idxs); out.append(info)
        with open(RD/('local_exchange_lp_results.json' if which=='large' else 'local_exchange_lp_all_results.json'),'w') as f: json.dump(out,f,indent=1)
    print('done')
