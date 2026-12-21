import sys,time,json,itertools,pathlib,random,signal
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent))
import z7d6 as Z
from mis_exact import max_independent_set
from collections import defaultdict
random.seed(20261221)
class _TO(Exception): pass
def _h(signum,frame): raise _TO()
signal.signal(signal.SIGALRM,_h)
w,pts=Z.load_base(); M=len(pts)
t0=time.time()
sig=[0]*Z.N
for i,p in enumerate(pts):
    bit=1<<i
    for off in Z.OFFSETS:
        q=tuple((p[k]+off[k])%7 for k in range(Z.D))
        sig[Z.encode(q)]|=bit
nbrs=[[Z.encode(tuple((p[k]+off[k])%7 for k in range(Z.D))) for off in Z.OFFSETS] for p in pts]
print('prep',round(time.time()-t0,2),flush=True)
# build fiber groups for k=2,3,4 grouped by F
fiber_groups={}
for k in (2,3,4):
    lst=[]
    for F in itertools.combinations(range(Z.D),k):
        fixed=[j for j in range(Z.D) if j not in F]
        groups=defaultdict(list)
        for i,p in enumerate(pts): groups[tuple(p[j] for j in fixed)].append(i)
        for key,rem in groups.items():
            lst.append((F,key,rem))
    fiber_groups[k]=lst
print('fibers', {k:len(v) for k,v in fiber_groups.items()},flush=True)

def nonconf(p,q):
    for a,b in zip(p,q):
        d=abs(a-b)%7
        if 2<=d<=5: return True
    return False

def run_block(desc,rem,maxpool=320,tlimit=1.0):
    rem=sorted(set(rem)); r=len(rem)
    remmask=0
    for i in rem: remmask|=1<<i
    notrem=~remmask
    cand=set()
    for i in rem: cand.update(nbrs[i])
    pool_idx=[ix for ix in cand if sig[ix]&notrem==0]
    n=len(pool_idx)
    rec={"desc":desc,"r":r,"pool":n,"maxpool":maxpool}
    if n<=r:
        rec.update({"gain":0,"note":"pool<=r"}); return rec
    if n>maxpool:
        rec.update({"gain":None,"note":"pool>maxpool skipped"}); return rec
    pool_pts=[Z.decode(ix) for ix in pool_idx]
    tt=time.time()
    try:
        signal.setitimer(signal.ITIMER_REAL,tlimit)
        al,chosen=max_independent_set(pool_pts,nonconf)
        signal.setitimer(signal.ITIMER_REAL,0)
    except _TO:
        signal.setitimer(signal.ITIMER_REAL,0)
        rec.update({"gain":None,"note":"solver timeout"}); return rec
    rec.update({"alpha":al,"gain":al-r,"time":round(time.time()-tt,2)})
    if al>r:
        rec["chosen_points"]=[list(x) for x in pool_pts[j] for j in chosen]
    return rec

stats={}
best_gain=0; best_examples=[]; skipped=0; solved=0
for k in (2,3,4):
    groups=fiber_groups[k]
    # group by free coordinate set F for unions within same projection partition
    byF=defaultdict(list)
    for F,key,rem in groups: byF[F].append((key,rem))
    Fs=list(byF)
    tests=[]
    for t,nsamp in ((2,250 if k==4 else 100),(3,150 if k==4 else 80),(4,100 if k==4 else 60)):
        for _ in range(nsamp):
            F=random.choice(Fs); parts=byF[F]
            if len(parts)<t: continue
            chosen=random.sample(parts,t)
            rem=[i for _,rr in chosen for i in rr]
            tests.append((t,[F],[list(key) for key,_ in chosen],rem))
    # random mixed fiber blocks across k (true random fiber blocks)
    for _ in range(150):
        t=random.choice([2,3,4])
        ks=random.choice([2,3,4])
        gs=fiber_groups[ks]
        if len(gs)<t: continue
        chosen=random.sample(gs,t)
        rem=[i for _,_,rr in chosen for i in rr]
        tests.append((t,[list(c[0]) for c in chosen],[],rem))
    st={"k":k,"num_tests":len(tests),"solved":0,"skipped":0,"max_gain":-999,"num_gain_gt0":0,
        "max_pool_solved":0,"max_r":0,"hist_gain":{},"examples":[],"elapsed_s":None}
    tk=time.time()
    for ti,(t,F,keys,rem) in enumerate(tests):
        rec=run_block({"t":t,"F_or_mixed":F,"keys":keys},rem)
        if rec["gain"] is None:
            st["skipped"]+=1; continue
        st["solved"]+=1
        st["max_pool_solved"]=max(st["max_pool_solved"],rec["pool"]); st["max_r"]=max(st["max_r"],rec["r"])
        g=rec["gain"]; st["max_gain"]=max(st["max_gain"],g)
        st["hist_gain"][str(g)]=st["hist_gain"].get(str(g),0)+1
        if g>0:
            st["num_gain_gt0"]+=1
            if len(st["examples"])<10: st["examples"].append(rec)
            if g>best_gain: best_gain=g; best_examples=[rec]
            elif g==best_gain and len(best_examples)<10: best_examples.append(rec)
        if (ti+1)%100==0: print('k',k,'test',ti+1,'/',len(tests),'solved',st['solved'],'skip',st['skipped'],'maxgain',st['max_gain'],'t',round(time.time()-tk,1),flush=True)
    st["elapsed_s"]=round(time.time()-tk,2)
    stats[str(k)]=st
    print('k',k,'DONE',{kk:vv for kk,vv in st.items() if kk not in ('examples','hist_gain')},flush=True)
out={"base_M":M,"method":"exact LNS over random unions of 2-4 coordinate fibers (same/mixed free coordinate subsets), pool={v: blockers(v) subset R}, exact MIS; pool cap 320 only for tractability (skipped counted)",
     "best_gain":best_gain,"best_examples":best_examples,"by_k":stats,"elapsed_s":round(time.time()-t0,2)}
pathlib.Path(__file__).with_name('block_lns.json').write_text(json.dumps(out,indent=2)+"\n")
print('BEST gain',best_gain,'elapsed',round(time.time()-t0,2),flush=True)
