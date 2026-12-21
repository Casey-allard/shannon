#!/usr/bin/env python3
"""Restricted master set-packing LP / MILP over coset candidate columns.

Columns: for every used first-layer coset c, its current fiber S_c is a column.
For the 290 size-8/type-allowed-16 cosets, all 108 maximum independent sets of
their 16-point allowed graph are also columns (same size 8).  No other coset
has an alternative maximum column in our enumeration (see enumerate_columns).
Cross-coset compatibility constraints: for every pair of confusable cosets
(c,c') and incompatible column pair (k,l), z_{c,k}+z_{c',l} <= 1.  Here only
type0 alternative columns conflict with current large-neighbour columns.
Also pricing over unused cosets: computes allowed masks for all 16807 unused
cosets under the current configuration and reports any positive column.
"""
from pathlib import Path
import itertools,json,time,sys
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
RD=Path(__file__).resolve().parent; N=16807
POW=np.array([7**k for k in range(5)],dtype=np.int64)
OFFS5=np.array(list(itertools.product((-1,0,1),repeat=5)),dtype=np.int64)
def dec(idx): return np.stack([(idx//(7**k))%7 for k in range(5)],axis=-1)
def enc(d): return (np.asarray(d,dtype=np.int64)*POW).sum(axis=-1)
z=np.load(RD/'structure_data.npz'); used=z['used']; counts=z['counts']; offs=z['fiber_offs']; flat=z['fiber_flat']; allowed_arr=np.unpackbits(z['allowed_packed'],axis=1).astype(bool)[:,:N]; Nfib=np.unpackbits(z['Nfib_packed'],axis=1).astype(bool)[:,:N]
g=np.load(RD/'coset_graph.npz'); edges=g['edges']
adj=[[] for _ in range(len(used))]
for i,j in edges: adj[int(i)].append(int(j))
mg={}
for i in range(len(used)): mg.setdefault(allowed_arr[i].tobytes(),[]).append(i)
types=sorted(mg.values(),key=lambda v:-len(v))
type_of={}
for ti,idxs in enumerate(types):
    for i in idxs: type_of[int(i)]=ti

# --- build candidate columns per coset ---
columns=[]  # list of dict coset_i, points np array, size, tag
col_of={}
for i in range(len(used)):
    S=np.sort(flat[offs[i]:offs[i+1]])
    columns.append({'coset_i':i,'points':S,'size':int(len(S)),'tag':'current'})
    col_of[(i,'current')]=len(columns)-1

# all 108 maximum independent sets for type0 (290 cosets allowed16)
t0=types[0]; assert int(counts[t0[0]])==8
M0=allowed_arr[t0[0]]; pts0=np.flatnonzero(M0); n0=len(pts0); coords0=dec(pts0)
edges0=[]
for a in range(n0):
    if a+1<n0:
        diff=np.abs(coords0[a+1:]-coords0[a]); diff=np.minimum(diff,7-diff)
        bad=np.flatnonzero(np.all(diff<=1,axis=1))
        for j in bad: edges0.append((a,a+1+int(j)))
max_sets=[]
for mask in range(1<<n0):
    if mask.bit_count()!=8: continue
    if any((mask>>a&1) and (mask>>b&1) for a,b in edges0): continue
    max_sets.append(pts0[[j for j in range(n0) if mask>>j&1]])
print('type0 max sets',len(max_sets))
for i in t0:
    for mi,Sset in enumerate(max_sets):
        key=(i,'m%d'%mi); col_of[key]=len(columns)
        columns.append({'coset_i':int(i),'points':np.sort(Sset),'size':8,'tag':'alt%d'%mi})
ncols=len(columns); print('total columns',ncols)

# --- compatibility constraints ---
# only type0 alternative columns can conflict with current columns of their large neighbours
# map neighbor i -> list of alt column indices and check conflicts with current neighbour fiber
rows=[];cols=[];vals=[]; ub=[]; r=0
# coset partition rows first: sum columns of coset <=1
coset_cols={}
for ci,c in enumerate(columns): coset_cols.setdefault(c['coset_i'],[]).append(ci)
for i in range(len(used)):
    for ci in coset_cols[i]:
        rows.append(r);cols.append(ci);vals.append(1.0)
    ub.append(1.0); r+=1
n_part=r
comp_count=0
# precompute neighbor current col indices
for i in t0:
    nbrs=adj[int(i)]
    alt_base=None
    # alt columns for i
    alt_cols=[ci for ci in coset_cols[int(i)] if columns[ci]['tag']!='current']
    for ci in alt_cols:
        Sset=columns[ci]['points']
        # conflict with neighbor current column? current column of neighbor L is col_of[(L,'current')]
        # check Sset vs neighbor current fiber conflicts: N(Sset) & S_L? Use Nfib mask of L intersect Sset
        for L in nbrs:
            Lcur=col_of[(int(L),'current')]
            # conflict iff any point in Sset is in closed neighborhood of fiber L => Nfib[L][Sset].any()
            if bool(Nfib[int(L)][Sset].any()):
                rows += [r,r]; cols += [ci,Lcur]; vals += [1.0,1.0]; ub.append(1.0); r+=1; comp_count+=1
print('compatibility rows',comp_count,'total rows',r)
A=coo_matrix((vals,(rows,cols)),shape=(r,ncols)).tocsr()
sizes=np.array([c['size'] for c in columns],dtype=float)
cvec=-sizes  # minimize -sum size z
bnds=[(0,1)]*ncols
info={'ncols':ncols,'nrows':r,'n_partition_rows':n_part,'n_compat_rows':comp_count,'nnz':int(A.nnz),
      'current_total':int(sum(c['size'] for c in columns if c['tag']=='current'))}

# LP relaxation
t1=time.time()
res_lp=linprog(cvec,A_ub=A,b_ub=np.array(ub),bounds=bnds,method='highs',options={'time_limit':120.0})
info['lp_status']=int(res_lp.status); info['lp_message']=str(res_lp.message)
info['lp_objective']=None if res_lp.fun is None else float(-res_lp.fun)
info['lp_seconds']=round(time.time()-t1,2)
print('LP',info['lp_status'],info['lp_message'],'objective',info['lp_objective'],'time',info['lp_seconds'],flush=True)

# MILP
t2=time.time()
res_m=milp(c=cvec,integrality=np.ones(ncols),bounds=Bounds(0,1),
           constraints=LinearConstraint(A,-np.inf,np.array(ub)),
           options={'mip_rel_gap':0.0,'time_limit':120.0,'presolve':True})
info['milp_status']=int(res_m.status); info['milp_message']=str(res_m.message)
info['milp_objective']=None if res_m.fun is None else float(-res_m.fun)
info['milp_seconds']=round(time.time()-t2,2)
for attr in ['mip_gap','mip_dual_bound','mip_node_count']:
    if hasattr(res_m,attr): info[attr]=getattr(res_m,attr)
if res_m.x is not None:
    x=np.rint(res_m.x).astype(int)
    chosen=[ci for ci in range(ncols) if x[ci]==1]
    info['chosen_noncurrent']=[{'coset_i':columns[ci]['coset_i'],'tag':columns[ci]['tag'],'size':columns[ci]['size']} for ci in chosen if columns[ci]['tag']!='current']
    info['num_chosen']=len(chosen)
print('MILP',info['milp_status'],info['milp_message'],'objective',info['milp_objective'],'gap',info.get('mip_gap'),'time',info['milp_seconds'],flush=True)
info['chosen_noncurrent_count']=len(info.get('chosen_noncurrent',[]))

# --- pricing over unused cosets: allowed mask under current configuration ---
# Use used_set lookup in encoded digit space. Compute union of Nfib of used neighbors for each unused coset.
used_map={int(used[i]):i for i in range(len(used))}
used_digits=dec(used)
all_digits=dec(np.arange(N))
# precompute for each coset index c, neighbor used indices via offsets (dictionary)
t3=time.time()
total_allowed_unused=0; nonempty_unused=0
# to speed: build used_shift_table: for each offset o, map c -> used neighbor i if c+o used
# iterate unused cosets and 242 offsets; 16097*242~3.9M dict lookups okay
for c in range(N):
    if c in used_map: continue
    cd=all_digits[c]
    U=np.zeros(N,dtype=bool); any_nb=False
    # loop offsets excluding zero
    for oi,o in enumerate(OFFS5):
        if o[0]==0 and o[1]==0 and o[2]==0 and o[3]==0 and o[4]==0: continue
        y=enc((cd+o)%7)
        j=used_map.get(int(y))
        if j is not None:
            U |= Nfib[j]; any_nb=True
    if any_nb:
        allowed_mask=~U
        s=int(allowed_mask.sum())
        if s>0:
            total_allowed_unused+=s; nonempty_unused+=1
    # if no used neighbor, allowed full grid -> would be huge; but witness maximal implies any unused coset has neighbor or something
    else:
        # no used neighbor -> every point addable; should not happen if maximal. count as full grid
        total_allowed_unused+=N; nonempty_unused+=1
info['unused_cosets_allowed_points_total']=int(total_allowed_unused)
info['unused_cosets_nonempty']=int(nonempty_unused)
info['unused_pricing_seconds']=round(time.time()-t3,2)
print('unused pricing total allowed points',total_allowed_unused,'nonempty',nonempty_unused,'time',info['unused_pricing_seconds'],flush=True)
with open(RD/'master_milp_results.json','w') as f: json.dump(info,f,indent=1)
print('saved master_milp_results.json')
