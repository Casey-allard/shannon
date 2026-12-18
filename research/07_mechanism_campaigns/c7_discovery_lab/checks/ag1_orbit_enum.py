"""AG-1 tester: enumerate G3=D7 wr S3 orbit reps of independent subsets of C7^3 up to size s."""
import itertools, time, json, sys
P=7
verts=[(a,b,c) for a in range(P) for b in range(P) for c in range(P)]
idx={v:i for i,v in enumerate(verts)}

def adj(a,b):
    return a!=b and all(min((a[i]-b[i])%7,(b[i]-a[i])%7)<=1 for i in range(3))

nb=[0]*343
for i,a in enumerate(verts):
    for j,b in enumerate(verts):
        if adj(a,b): nb[i]|=1<<j
perms=list(itertools.permutations(range(3)))
signs=list(itertools.product((1,-1),repeat=3))
transforms=[(pm,sg) for pm in perms for sg in signs]

def canon_zero(Scoords):
    s=len(Scoords); inv=pow(s,-1,7)
    c=tuple(sum(q[i] for q in Scoords)*inv%7 for i in range(3))
    pts=tuple(((q[0]-c[0])%7,(q[1]-c[1])%7,(q[2]-c[2])%7) for q in Scoords)
    best=None
    for pm,sg in transforms:
        im=tuple(sorted(tuple(sg[k]*q[pm[k]]%7 for k in range(3)) for q in pts))
        if best is None or im<best: best=im
    return best

def run(smax):
    reps={1:[((0,0,0),)]}
    for s in range(1,smax):
        t0=time.time(); cand=set()
        for S in reps[s]:
            m=0
            for q in S: m|=nb[idx[q]]
            for j,v in enumerate(verts):
                if v in S or (m>>j)&1: continue
                cand.add(canon_zero(S+(v,)))
        reps[s+1]=list(cand)
        print('size',s+1,'orbits',len(cand),'time',round(time.time()-t0,1),flush=True)
    return reps

if __name__=='__main__':
    smax=int(sys.argv[1]) if len(sys.argv)>1 else 3
    reps=run(smax)
    out={str(k):[list(map(list,S)) for S in v] for k,v in reps.items()}
    json.dump(out, open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/ag1_g3_orbit_reps.json','w'))
    print('counts',{k:len(v) for k,v in reps.items()})