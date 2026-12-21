import sys,time,json,itertools,pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent))
import z7d6 as Z
from mis_exact import max_independent_set
from collections import defaultdict

def nonconf(p,q):
    for a,b in zip(p,q):
        d=abs(a-b)%7
        if 2<=d<=5: return True
    return False

def main():
    w,pts=Z.load_base(); M=len(pts)
    t0=time.time()
    sig=[0]*Z.N
    seed_index={}
    for i,p in enumerate(pts):
        seed_index[Z.encode(p)]=i
        bit=1<<i
        for off in Z.OFFSETS:
            q=tuple((p[k]+off[k])%7 for k in range(Z.D))
            sig[Z.encode(q)]|=bit
    dec=[Z.decode(i) for i in range(Z.N)]
    # neighbour index lists per seed point
    nbrs=[]
    for p in pts:
        nbrs.append([Z.encode(tuple((p[k]+off[k])%7 for k in range(Z.D))) for off in Z.OFFSETS])
    print('prep',round(time.time()-t0,2),flush=True)
    allres={}
    best_gain=0; best_records=[]
    for k in (2,3,4,5):
        tk=time.time()
        stats={"k":k,"fibers":0,"pools_n_gt_r":0,"max_gain":-999,"num_gain_gt0":0,
               "max_pool":0,"max_r":0,"hist_pool":{},"unsolved":0,"elapsed_s":None,"examples":[]}
        for F in itertools.combinations(range(Z.D),k):
            fixed=[j for j in range(Z.D) if j not in F]
            groups=defaultdict(list)
            for i,p in enumerate(pts):
                groups[tuple(p[j] for j in fixed)].append(i)
            for key,rem in groups.items():
                stats["fibers"]+=1
                r=len(rem); stats["max_r"]=max(stats["max_r"],r)
                remmask=0
                for i in rem: remmask|=1<<i
                notrem=~remmask
                cand=set()
                for i in rem: cand.update(nbrs[i])
                pool_idx=[ix for ix in cand if sig[ix]&notrem==0]
                n=len(pool_idx); stats["max_pool"]=max(stats["max_pool"],n)
                stats["hist_pool"][str(n)]=stats["hist_pool"].get(str(n),0)+1
                gain=0
                if n>r:
                    stats["pools_n_gt_r"]+=1
                    pool_pts=[dec[ix] for ix in pool_idx]
                    al,chosen=max_independent_set(pool_pts,nonconf)
                    gain=al-r
                    if gain>0:
                        stats["examples"].append({"F":list(F),"fixed_coords":fixed,"key":list(key),
                            "removed":r,"pool":n,"alpha":al,"gain":gain,
                            "removed_points":[list(pts[i]) for i in rem],
                            "chosen_points":[[int(x) for x in pool_pts[j]] for j in chosen]})
                if gain>stats["max_gain"]: stats["max_gain"]=gain
                if gain>0:
                    stats["num_gain_gt0"]+=1
                    if gain>best_gain:
                        best_gain=gain; best_records=stats["examples"][-1:]
                    elif gain==best_gain and len(best_records)<20:
                        best_records.append(stats["examples"][-1])
        stats["elapsed_s"]=round(time.time()-tk,2)
        allres[str(k)]=stats
        print('k',k,'done',{kk:vv for kk,vv in stats.items() if kk not in ('examples','hist_pool')},flush=True)
    out={"base_M":M,"method":"exact LNS exchange: for every coordinate k-fiber of seed points R (k=2..5), pool={v: blockers(v) subset R}, exact MIS; gain=alpha-|R|",
         "best_gain":best_gain,"best_records":best_records,"by_k":allres,"elapsed_s":round(time.time()-t0,2)}
    pathlib.Path(__file__).with_name('lns_fibers_2_5.json').write_text(json.dumps(out,indent=2)+"\n")
    print('BEST gain',best_gain,'time',round(time.time()-t0,2),flush=True)
if __name__=='__main__': main()
