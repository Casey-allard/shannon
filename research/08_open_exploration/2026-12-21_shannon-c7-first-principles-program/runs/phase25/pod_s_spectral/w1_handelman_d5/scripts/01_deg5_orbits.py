"""01_deg5_orbits.py -- generate all monomial orbits degree<=5 under G2
(F7^2 translations x signed coord perms, order392) for 49 p-coordinates.
Uses anchored-at-0 reps + H0 orbit DSU + translation orbit members; saves
concatenated uint32 member codes, orbit lengths/reps, counts/sums."""
import itertools,json,time,os,gzip
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P=7; N=49; D=5
def main():
 t0=time.time(); coords=np.array(list(itertools.product(range(P),repeat=2)),dtype=np.int64); weights=np.array([7,1],dtype=np.int64)
 # H0 signed coordinate perms 8 maps
 h0=[]
 for perm in [(0,1),(1,0)]:
  for sg in [(1,1),(1,-1),(-1,1),(-1,-1)]:
   mapped=(coords[:,list(perm)]*np.array(sg)[None,:])%P
   h0.append(mapped@weights)
 h0=np.array(h0,dtype=np.int64); print('h0',h0.shape,flush=True)
 # translation table
 T=np.zeros((N,N),dtype=np.int64)
 for ti in range(N):
  tc=coords[ti]; T[ti]=((coords+tc[None,:])%P)@weights
 # anchored reps: (0,a,b,c,d) with a<=...<=d
 combs=np.array(list(itertools.combinations_with_replacement(range(N),4)),dtype=np.int64)
 arr=np.hstack([np.zeros((len(combs),1),dtype=np.int64),combs]); print('anchored raw',arr.shape,flush=True)
 best=np.full(len(arr),10**18,dtype=np.int64)
 for h in range(8):
  mapped=h0[h][arr]; mapped.sort(axis=1); codes=np.zeros(len(arr),dtype=np.int64)
  for j in range(D): codes=codes*N+mapped[:,j]
  best=np.minimum(best,codes)
 uc=np.unique(best); print('H0 anchored reps',len(uc),flush=True)
 # decode codes to tuples
 reps=[]
 for code in uc.tolist():
  vals=[]; t=code
  for _ in range(D): vals.append(t%N); t//=N
  reps.append(tuple(reversed(vals)))
 reps.sort(); idx={r:i for i,r in enumerate(reps)}
 # DSU
 par=list(range(len(reps)))
 def find(a):
  while par[a]!=a:
   par[a]=par[par[a]]; a=par[a]
  return a
 def union(a,b):
  ra,rb=find(a),find(b)
  if ra!=rb: par[rb]=ra
 for i,r in enumerate(reps):
  for v in set(r):
   vals=((coords[np.array(r)]-coords[v])%P)@weights; tr=tuple(sorted(vals.tolist()))
   # canonical H0
   bestc=None
   for h in range(8):
    mt=tuple(sorted((h0[h][np.array(tr)]).tolist()))
    code=0
    for x in mt: code=code*N+x
    if bestc is None or code<bestc: bestc=code; bt=mt
   union(i,idx[bt])
 comps={}
 for i in range(len(reps)): comps.setdefault(find(i),[]).append(i)
 print('components',len(comps),'time',time.time()-t0,flush=True)
 # generate members per orbit
 def orbit_members(r):
  vals=set(); rv=np.array(r,dtype=np.int64)
  for h in range(8):
   mr=h0[h][rv]
   # all translations rows T[t,mv[j]]
   arr=T[:,mr] # 49 x5
   arr=np.sort(arr,axis=1); codes=np.zeros(len(arr),dtype=np.int64)
   for j in range(D): codes=codes*N+arr[:,j]
   vals.update(codes.tolist())
  return sorted(vals)
 lengths=[]; chunks=[]; orbits=[]
 for ids in comps.values():
  # pick component member with smallest tuple as rep
  rc=min(reps[i] for i in ids); mem=orbit_members(rc); lengths.append(len(mem)); chunks.append(np.array(mem,dtype=np.uint32)); orbits.append({'rep':list(rc),'size':len(mem)})
 # sort orbits by first member code to deterministic
 order=sorted(range(len(orbits)),key=lambda i:int(chunks[i][0])); orbits=[orbits[i] for i in order]; lengths=[lengths[i] for i in order]; chunks=[chunks[i] for i in order]
 cat=np.concatenate(chunks)
 print('orbits',len(orbits),'sum sizes',len(cat),'counts by deg expected cum to5=8532 incl lower; deg5 orbits',len(orbits),'time',time.time()-t0,flush=True)
 # save only degree5 (caller has degree<=4 from w4? We'll save deg5; counts verify)
 np.savez_compressed(os.path.join(OUT,'deg5_orbits_members.npz'),codes=cat,lengths=np.array(lengths,dtype=np.int64))
 with open(os.path.join(OUT,'deg5_orbits_meta.json'),'w') as f: json.dump({'degree':5,'n_orbits':len(orbits),'raw_members':len(cat),'sizes_sum':int(sum(lengths)),'encoding':'sorted tuple base49 code ((v0*49+v1)*...); degree5 orbit order','orbits':orbits,'seconds':round(time.time()-t0,2)},f)
 print('wrote',len(cat),'seconds',time.time()-t0)
if __name__=='__main__': main()
