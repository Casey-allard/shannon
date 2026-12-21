import sys,time,json,itertools,pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent))
import z7d6 as Z
from mis_exact import max_independent_set
from collections import Counter,defaultdict

def nonconf(p,q):
    for a,b in zip(p,q):
        d=abs(a-b)%7
        if 2<=d<=5: return True
    return False

def main():
    w,pts=Z.load_base()
    M=len(pts)
    t0=time.time()
    sig=[0]*Z.N
    for i,p in enumerate(pts):
        bit=1<<i
        for off in Z.OFFSETS:
            q=tuple((p[k]+off[k])%7 for k in range(Z.D))
            sig[Z.encode(q)]|=bit
    print('sig built',round(time.time()-t0,2),flush=True)
    dec=[Z.decode(i) for i in range(Z.N)]
    results={}
    best_gain=0; best_examples=[]
    for k in (2,3,4):
        tk=time.time()
        stats={"k":k,"fibers_with_seed":0,"fibers_solved_with_outside":0,"max_gain":-999,
               "num_gain_gt0":0,"max_pool":0,"hist_pool":{},"examples":[]}
        for F in itertools.combinations(range(Z.D),k):
            fixed=[j for j in range(Z.D) if j not in F]
            groups=defaultdict(list)
            for i,p in enumerate(pts):
                groups[tuple(p[j] for j in fixed)].append(i)
            for key,rem in groups.items():
                stats["fibers_with_seed"]+=1
                remmask=0
                for i in rem: remmask|=1<<i
                notrem=~remmask
                # generate fiber vertex indices
                allowed_out=[]
                for vals in itertools.product(range(7),repeat=k):
                    p=[0]*Z.D
                    for c,v in zip(F,vals): p[c]=v
                    for c,v in zip(fixed,key): p[c]=v
                    ix=Z.encode(p)
                    if sig[ix]&notrem==0 and ix not in set(Z.encode(pts[i]) for i in rem):
                        # only outside removed seed; allowed includes seed inside but those are in rem
                        allowed_out.append(ix)
                # pool = removed seed points + allowed outside
                # note allowed_out may also include removed seed? excluded by check
                pool_idx=[Z.encode(pts[i]) for i in rem]+allowed_out
                n=len(pool_idx)
                stats["max_pool"]=max(stats["max_pool"],n)
                if not allowed_out:
                    gain=0
                else:
                    stats["fibers_solved_with_outside"]+=1
                    pool_pts=[dec[ix] for ix in pool_idx]
                    r=len(rem)
                    # quick upper bound: if n<=r gain<=0. Also if n<=r skip MIS? still alpha<=n<=r so gain<=0
                    if n<=r:
                        gain=0
                    else:
                        al,chosen=max_independent_set(pool_pts,nonconf)
                        gain=al-r
                        if gain>0:
                            stats["examples"].append({"F":list(F),"fixed_coords":fixed,"key":list(key),
                                "removed":r,"allowed_out":len(allowed_out),"pool":n,"alpha":al,"gain":gain,
                                "chosen":[[int(x) for x in pool_pts[j]] for j in chosen]})
                stats["hist_pool"][str(n)]=stats["hist_pool"].get(str(n),0)+1
                if gain>stats["max_gain"]: stats["max_gain"]=gain
                if gain>0:
                    stats["num_gain_gt0"]+=1
                    if gain>best_gain:
                        best_gain=gain; best_examples=stats["examples"][-1:]
                    elif gain==best_gain and len(best_examples)<10:
                        best_examples.append(stats["examples"][-1])
            # progress per F
        stats["elapsed_s"]=round(time.time()-tk,2)
        print('k',k,'done',{kk:vv for kk,vv in stats.items() if kk not in ('examples','hist_pool')},flush=True)
        results[str(k)]=stats
        if stats["examples"]: results.setdefault('examples',[]).extend(stats["examples"][:5])
    out={"base_M":M,"method":"exhaustive exact MIS release of every coordinate k-fiber containing seed points (k=2,3,4), rest frozen",
         "best_gain":best_gain,"best_examples":best_examples,"by_k":results,"elapsed_s":round(time.time()-t0,2)}
    pathlib.Path(__file__).with_name('fiber_exact_2_4.json').write_text(json.dumps(out,indent=2)+"\n")
    print('BEST gain',best_gain,'total time',round(time.time()-t0,2),flush=True)
if __name__=='__main__': main()
