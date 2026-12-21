#!/usr/bin/env python3
"""Phase 21 / w4: generate monomial orbits degree<=3 under G=F7^3 semidirect signed-perm
and save representatives/members (base343 encoded sorted tuples)."""
import base64,itertools,json,math,pathlib,time,gzip
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'
P=7;N=343
# vertices coords
coords=np.array(list(itertools.product(range(P),repeat=3)),dtype=np.int64)
weights=np.array([49,7,1],dtype=np.int64)
# H0 signed coord perms maps: signed perm x -> sign_i*x[perm_i]
h0=[]
for perm in itertools.permutations(range(3)):
  for sg in itertools.product((1,-1),repeat=3):
    mapped=(coords[:,list(perm)]*np.array(sg)[None,:])%P
    h0.append(mapped@weights)
h0=np.array(h0,dtype=np.int64) # 48 x343
print('H0',h0.shape,flush=True)
# translation table T[t, v] = index(v_coords + t_coords) mod7 ; t as vertex index from coords
T=np.zeros((N,N),dtype=np.int64)
for ti in range(N):
    tc=coords[ti]
    nv=((coords+tc[None,:])%P)@weights
    T[ti]=nv
print('T built',flush=True)

def code_to_tuple(code,d):
    if d==0:return ()
    if d==1:return (int(code),)
    if d==2:
        a=code//N;b=code%N;return (a,b)
    a=code//(N*N); rem=code%(N*N); b=rem//N; c=rem%N; return (a,b,c)
def tuple_to_code(t):
    if not t:return 0
    out=0
    for x in t: out=out*N+int(x)
    return out

# generate anchored multisets degree d (containing at least one 0) = fixed zero + multiset size d-1 over all N
def anchored_reps(d):
    if d==0:return [(0,)]
    if d==1:return [(0,)]
    # generate all multisets of size d-1 from 0..N-1
    m=d-1
    if m==1:
        arr=np.array([[0,a] for a in range(N)],dtype=np.int64)
    elif m==2:
        pairs=[(a,b) for a in range(N) for b in range(a,N)]
        arr=np.zeros((len(pairs),3),dtype=np.int64)
        for i,(a,b) in enumerate(pairs): arr[i]=[0,a,b]
    else: raise ValueError
    # canonical under H0: for each h map vertices, sort, encode, take min
    best=np.full(len(arr),10**18,dtype=np.int64)
    for h in range(48):
        mapped=h0[h][arr]
        ms=np.sort(mapped,axis=1)
        codes=np.zeros(len(arr),dtype=np.int64)
        for j in range(d): codes=codes*N+ms[:,j]
        best=np.minimum(best,codes)
    ra=[code_to_tuple(int(c),d) for c in np.unique(best)]
    return ra

def canon_under_H0(t):
    arr=np.array([t],dtype=np.int64)[:, :]
    best=None
    for h in range(48):
        mt=tuple(sorted((h0[h][arr[0]]).tolist()))
        c=tuple_to_code(mt)
        if best is None or c<best: best=c
    return code_to_tuple(best,len(t))

def orbit_members(t):
    # all (h in H0, translation t) images; return sorted unique codes list
    d=len(t); vals=set()
    tv=np.array(t,dtype=np.int64)
    for h in range(48):
        mv=h0[h][tv]
        # all translations: rows T[:,mv[j]]
        cols=[T[:,int(mv[j])] for j in range(d)]
        arr=np.stack(cols,axis=1)
        ms=np.sort(arr,axis=1)
        codes=np.zeros(len(ms),dtype=np.int64)
        for j in range(d): codes=codes*N+ms[:,j]
        vals.update(codes.tolist())
    return sorted(vals)

class DSU:
    def __init__(self,n):self.p=list(range(n))
    def find(self,x):
        while self.p[x]!=x:
            self.p[x]=self.p[self.p[x]];x=self.p[x]
        return x
    def union(self,a,b):
        a=self.find(a);b=self.find(b)
        if a!=b:self.p[b]=a

def main():
    t0=time.time(); all_meta=[]; members_by_degree={}
    for d in range(0,4):
        if d==0:
            orbits=[{'rep':(), 'size':1, 'members':[0]}]
        else:
            reps=anchored_reps(d); print('degree',d,'anchored H0 reps',len(reps),flush=True)
            idx={tuple_to_code(r):i for i,r in enumerate(reps)}
            dsu=DSU(len(reps))
            for i,r in enumerate(reps):
                for v in sorted(set(r)):
                    # translate tuple by -v, canonicalize H0
                    vc=coords[v]
                    vals=((coords[np.array(r)]-vc[None,:])%P)@weights
                    tr=tuple(sorted(vals.tolist()))
                    ct=canon_under_H0(tr)
                    dsu.union(i,idx[tuple_to_code(ct)])
            comps={}
            for i in range(len(reps)):comps.setdefault(dsu.find(i),[]).append(i)
            orbits=[]
            for ids in comps.values():
                members=orbit_members(reps[ids[0]])
                rep=code_to_tuple(members[0],d)
                orbits.append({'rep':rep,'size':len(members),'members':members})
            orbits.sort(key=lambda o:o['members'][0])
            print('degree',d,'components',len(orbits),'sum sizes',sum(o['size'] for o in orbits),flush=True)
        # assign ids
        for o in orbits:
            members_by_degree.setdefault(d,[]).append(np.array(o['members'],dtype=np.uint32))
            all_meta.append({'id':len(all_meta),'degree':d,'rep':list(o['rep']),'size':o['size']})
    # verify counts
    counts={d:sum(1 for m in all_meta if m['degree']==d) for d in range(4)}
    raw={0:1,1:343,2:58996,3:6784540}
    sums={d:sum(m['size'] for m in all_meta if m['degree']==d) for d in range(4)}
    print('counts',counts,'sums',sums,'raw',raw,flush=True)
    assert counts=={0:1,1:1,2:20,3:564}
    assert sums==raw
    meta={'description':'Monomial orbits under G=F7^3 semidirect (C2^3 semidirect S3), order16464; degree<=3 in 343 p-coordinates.',
          'encoding':'member int code = ((v0*343)+v1)*343+v2 for sorted vertex-index tuple v0<=v1<=v2 (drop trailing zeros for lower degree; degree0 code0).',
          'group_order':16464,'counts':counts,'raw_monomials_by_degree':raw,'orbit_size_sums':sums,
          'orbits':all_meta,'wall_seconds':time.time()-t0}
    (OUT/'orbits_degree0123_reps_sizes.json').write_text(json.dumps(meta,indent=2)+'\n')
    # save members compact gzip JSON with base64 little-endian uint32 arrays per degree concatenated with lengths
    comp={}
    for d in range(4):
        arrs=members_by_degree.get(d,[])
        concatenated=np.concatenate(arrs) if arrs else np.array([],dtype=np.uint32)
        lengths=[len(a) for a in arrs]
        comp[str(d)]={'lengths':lengths,'b64':base64.b64encode(concatenated.astype('<u4').tobytes()).decode('ascii')}
    # Write gz json (could be large)
    with gzip.open(OUT/'orbits_degree0123_members.json.gz','wt') as f:
        json.dump({'encoding':meta['encoding'],'note':'For each degree d, lengths gives orbit sizes in orbit id order for that degree; b64 is concatenated little-endian uint32 member codes.','degrees':comp},f)
    print('saved; wall',time.time()-t0,flush=True)

if __name__ == "__main__":
    main()
