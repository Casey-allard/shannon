#!/usr/bin/env python3
"""02_order_search.py -- multi-start coordinate-order search (SA / ILS / evo /
beam) for the n21 D7317 signed kernel of the current ordered record (brief)
or the Phase73 peer-ordered code.  Exact evaluator FastOrder (p74_order.py),
cross-checked to <2e-14 against n21_lib.stats_from_D.

Roles:
  sa    simulated annealing with mixed permutation moves + reheat cycles
  ils   iterated local search: adjacent descent -> wide descent -> kicks
  evo   population memetic search: order crossover + mutation + adjacent polish
  beam  beam search over coordinate-subset chains (path cost on Boolean lattice)
State is checkpointed atomically to outputs/states/order_<tag>.json every few
seconds; best orders from sibling workers are polled at restarts.
"""
from __future__ import annotations
import argparse, json, os, sys, time, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
STATES = OUT / "states"
LOGS = OUT / "logs"
for d in (OUT, STATES, LOGS):
    d.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import n21_lib as L
import p73_lib as P
import p74_order as O
import p76_lib as M

BRIEF = np.array([
 [1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],
 [0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],
 [0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],
 [0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],
 [0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],
 [0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]], dtype=np.int64)
# Phase73 peer-ordered code (RREF shown); order relative to BASE is PEER_ORDER
PEER_ORDER = [0,2,3,1,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]

def log(tag, *a):
    print(f"[{time.strftime('%H:%M:%S')}][{tag}]", *a, flush=True)

def save_json(path, obj):
    tmp=str(path)+".tmp"
    with open(tmp,"w") as f: json.dump(obj,f)
    os.replace(tmp,path)

def load_seed(code, candidate=None):
    if candidate is None and code == "current":
        candidate = str(OUT / "00_current_best_candidate.json")
    if candidate:
        with open(candidate) as f:
            obj=json.load(f)
        def ext(o):
            if isinstance(o,dict):
                if "K" in o: return o["K"]
                for k in ("best","candidate"):
                    if k in o: return ext(o[k])
            if isinstance(o,list) and len(o)==7: return o
            raise SystemExit("no K in candidate")
        K=np.array(ext(obj),dtype=np.int64)%7; seed=list(range(21))
    elif code == "brief":
        K = BRIEF.copy(); seed = list(range(21))
    elif code == "peer":
        K = np.array(P.PEER_K, dtype=np.int64) % 7
        # RREF canonical rows of peer code: order PEER_ORDER w.r.t. BASE; the
        # FastOrder is over D of this K's natural order, so seed = identity.
        seed = list(range(21))
    else:
        raise SystemExit("code must be brief|peer")
    D, wt = M.buildD_fast(K)
    fo = O.FastOrder(D, wt)
    return K, D, wt, fo, seed

def make_archive():
    return []  # list of {"order":[...], "R_phi":float}

def add_arch(arch, order, val, cap=80):
    key=tuple(int(x) for x in order)
    arch[:] = [a for a in arch if tuple(a["order"])!=key]
    arch.append({"order":list(map(int,order)),"R_phi":float(val)})
    arch.sort(key=lambda a:a["R_phi"])
    if len(arch)>cap: del arch[cap:]

def adj_descent(fo, order, tol=1e-12, max_sweeps=400, counts=None):
    o=list(map(int,order)); cur=fo.rphi(o)
    if counts is not None: counts["order_evals"]=counts.get("order_evals",0)+1
    for _ in range(max_sweeps):
        bestv=cur; besto=None
        for a in range(20):
            oo=o.copy(); oo[a],oo[a+1]=oo[a+1],oo[a]
            v=fo.rphi(oo)
            if counts is not None: counts["order_evals"]=counts.get("order_evals",0)+1
            if v < bestv-tol:
                bestv=v; besto=oo
        if besto is None: break
        o=besto; cur=bestv
        if counts is not None: counts["improvements"]=counts.get("improvements",0)+1
    return o,cur

def wide_neighbors(o):
    n=len(o)
    for i in range(n-1):
        for j in range(i+1,n):
            oo=o.copy(); oo[i],oo[j]=oo[j],oo[i]; yield oo
    for i in range(n):
        for j in range(n):
            if i==j: continue
            oo=o.copy(); x=oo.pop(i); oo.insert(j,x); yield oo
    for i in range(n):
        for j in range(i+2,n):
            oo=o.copy(); oo[i:j+1]=oo[i:j+1][::-1]; yield oo

def wide_descent(fo, order, tol=1e-12, max_sweeps=30, counts=None):
    o=list(map(int,order)); cur=fo.rphi(o)
    if counts is not None: counts["order_evals"]=counts.get("order_evals",0)+1
    for _ in range(max_sweeps):
        bestv=cur; besto=None
        for oo in wide_neighbors(o):
            v=fo.rphi(oo)
            if counts is not None: counts["order_evals"]=counts.get("order_evals",0)+1
            if v < bestv-tol:
                bestv=v; besto=oo
        if besto is None: break
        o=besto; cur=bestv
        if counts is not None: counts["improvements"]=counts.get("improvements",0)+1
    return o,cur

def rand_move(rng, o, mode=None):
    n=len(o); oo=o.copy()
    if mode is None:
        mode=int(rng.choice(6,p=[.30,.20,.20,.15,.10,.05]))
    if mode==0:  # adjacent swap
        a=int(rng.integers(0,n-1)); oo[a],oo[a+1]=oo[a+1],oo[a]
    elif mode==1:  # random swap
        a,b=rng.choice(n,2,replace=False); oo[int(a)],oo[int(b)]=oo[int(b)],oo[int(a)]
    elif mode==2:  # insertion
        a=int(rng.integers(0,n)); b=int(rng.integers(0,n))
        x=oo.pop(a); oo.insert(b,x)
    elif mode==3:  # reversal
        a=int(rng.integers(0,n-1)); b=int(rng.integers(a+1,n))
        oo[a:b+1]=oo[a:b+1][::-1]
    elif mode==4:  # block transposition
        a=int(rng.integers(0,n-1)); b=int(rng.integers(a+1,n))
        # rotate segment left by 1..len-1
        k=int(rng.integers(1,b-a+1)); seg=oo[a:b+1]; oo[a:b+1]=seg[k:]+seg[:k]
    else:  # double bridge
        pts=sorted(rng.choice(np.arange(1,n),3,replace=False).tolist())
        a,b,c=pts; oo=o[:a]+o[c:]+o[b:c]+o[a:b]
    return oo

def read_peer_best(tag, code):
    out=[]
    for p in sorted(STATES.glob("order_*.json")):
        if p.name == f"order_{tag}.json": continue
        try:
            with open(p) as f:
                d=json.load(f)
        except Exception:
            continue
        if d.get("code")!=code: continue
        b=d.get("best")
        if b and "order" in b:
            out.append((b["R_phi"], b["order"], d.get("role","?")))
    return out

def write_state(tag, role, code, best, arch, counts, start, budget, extra=None):
    d={"tag":tag,"role":role,"code":code,"best":best,"archive":arch[:60],
       "counts":counts,"elapsed_sec":round(time.time()-start,2),"budget_sec":budget,
       "next_seed":int(np.random.default_rng(int(time.time()*1e6)%2**31).integers(1,2**31)),
       "complete": time.time()-start>=budget}
    if extra: d.update(extra)
    save_json(STATES/f"order_{tag}.json", d)

# --------------------------- roles -------------------------------------------
def run_sa(fo, seed, tag, code, budget, rng, counts, best, arch, start):
    cur=list(seed); cur_v=fo.rphi(cur); counts["order_evals"]+=1
    if best is None or cur_v<best["R_phi"]: best={"order":list(cur),"R_phi":float(cur_v)}
    add_arch(arch,cur,cur_v)
    T_hi=float(rng.choice([0.004,0.008,0.015,0.03]))
    T_lo=1e-6
    cycle=0
    last_ck=time.time()
    while time.time()-start < budget:
        cycle+=1
        T=T_hi; cur=list(best["order"]) if rng.random()<0.5 else cur
        # if starting from best, sometimes kick to escape
        if rng.random()<0.3:
            for _ in range(int(rng.integers(2,6))): cur=rand_move(rng,cur)
            cur_v=fo.rphi(cur); counts["order_evals"]+=1
        nsteps=int(rng.integers(120,260))
        for it in range(nsteps):
            if time.time()-start >= budget: break
            oo=rand_move(rng,cur)
            v=fo.rphi(oo); counts["order_evals"]+=1
            if v < cur_v or rng.random() < math.exp(-(v-cur_v)/max(T,1e-9)):
                cur=oo; cur_v=v
                if v < best["R_phi"]-1e-13:
                    best={"order":list(oo),"R_phi":float(v)}
                    counts["improvements"]+=1
                    add_arch(arch,oo,v)
            T=max(T_lo, T_hi*math.exp(-4.5*(it+1)/nsteps))
            now=time.time()
            if now-last_ck>3.0:
                write_state(tag,"sa",code,best,arch,counts,start,budget,{"T_hi":T_hi,"cycle":cycle})
                last_ck=now
        add_arch(arch,cur,cur_v)
        # periodic wide polish of best
        if cycle%3==0 and time.time()-start<budget:
            ob,vb=wide_descent(fo,best["order"],tol=1e-12,max_sweeps=3,counts=counts)
            if vb<best["R_phi"]-1e-13:
                best={"order":ob,"R_phi":float(vb)}; add_arch(arch,ob,vb); counts["improvements"]+=1
        write_state(tag,"sa",code,best,arch,counts,start,budget,{"T_hi":T_hi,"cycle":cycle})
        last_ck=time.time()
    return best

def run_ils(fo, seed, tag, code, budget, rng, counts, best, arch, start):
    cur=list(seed); cur,_=adj_descent(fo,cur,counts=counts)
    cur_v=fo.rphi(cur)
    if best is None or cur_v<best["R_phi"]:
        best={"order":list(cur),"R_phi":float(cur_v)}; counts["improvements"]+=1
    add_arch(arch,cur,cur_v)
    last_ck=time.time(); kicks=0
    while time.time()-start < budget:
        kicks+=1
        # choose kick strength
        base=best["order"]
        if rng.random()<0.25:
            base=list(rng.permutation(21))
        oo=list(base)
        k=int(rng.choice([2,3,4,6,8],p=[.3,.25,.2,.15,.1]))
        for _ in range(k): oo=rand_move(rng,oo)
        v=fo.rphi(oo); counts["order_evals"]+=1
        # occasional wide polish on kicked candidate
        oo,v=adj_descent(fo,oo,counts=counts)
        if v < best["R_phi"]-1e-13:
            ob,vb=wide_descent(fo,oo,tol=1e-12,max_sweeps=10,counts=counts)
            if vb<best["R_phi"]-1e-13:
                best={"order":list(ob),"R_phi":float(vb)}; counts["improvements"]+=1
                add_arch(arch,ob,vb)
        elif v<best["R_phi"]+0.02:
            add_arch(arch,oo,v)
        now=time.time()
        if now-last_ck>3.0:
            write_state(tag,"ils",code,best,arch,counts,start,budget,{"kicks":kicks})
            last_ck=now
    return best

def order_crossover(rng, p1, p2):
    n=len(p1)
    a,b=sorted(rng.choice(n,2,replace=False).tolist())
    child=[-1]*n; child[a:b+1]=p1[a:b+1]
    fill=[x for x in p2 if x not in child]
    it=iter(fill)
    for i in range(n):
        if child[i]==-1: child[i]=next(it)
    return child

def run_evo(fo, seed, tag, code, budget, rng, counts, best, arch, start):
    P=24
    pop=[list(seed)]
    for _ in range(P-1):
        o=list(seed)
        for _ in range(int(rng.integers(2,10))): o=rand_move(rng,o)
        pop.append(o)
    vals=[]
    for o in pop:
        v=fo.rphi(o); counts["order_evals"]+=1; vals.append(v)
        add_arch(arch,o,v)
        if best is None or v<best["R_phi"]: best={"order":list(o),"R_phi":float(v)}
    gen=0; last_ck=time.time()
    while time.time()-start < budget:
        gen+=1
        # tournament select
        def sel():
            idx=rng.choice(P,size=3,replace=False)
            return pop[int(idx[np.argmin([vals[i] for i in idx])])]
        children=[]
        for _ in range(P//2):
            p1=sel(); p2=sel()
            c=order_crossover(rng,p1,p2) if rng.random()<0.8 else list(p1)
            nm=int(rng.choice([0,1,2,3],p=[.2,.4,.3,.1]))
            for _ in range(nm): c=rand_move(rng,c)
            if rng.random()<0.5:
                c,cv=adj_descent(fo,c,max_sweeps=6,counts=counts)
            else:
                cv=fo.rphi(c); counts["order_evals"]+=1
            children.append((cv,c))
        # elitist merge: keep best half old + children; dedupe
        allp=sorted([(vals[i],pop[i]) for i in range(P)]+children,key=lambda x:x[0])
        seen=set(); newpop=[]; newvals=[]
        for v,o in allp:
            k=tuple(o)
            if k in seen: continue
            seen.add(k); newpop.append(o); newvals.append(v)
            if len(newpop)>=P: break
        pop,vals=newpop,newvals
        for v,o in zip(vals,pop):
            add_arch(arch,o,v)
        if vals[0]<best["R_phi"]-1e-13:
            best={"order":list(pop[0]),"R_phi":float(vals[0])}; counts["improvements"]+=1
        now=time.time()
        if now-last_ck>3.0:
            write_state(tag,"evo",code,best,arch,counts,start,budget,{"generation":gen})
            last_ck=now
    return best

def beam_search(fo, width, rng, noise=0.0, counts=None, deadline=None):
    """Beam search over subset chains.  Returns (best_order, best_cost, terminals)."""
    m=fo.m
    root=(0.0, 0, np.zeros(m,dtype=np.int32), np.array([float(fo.r.sum())]), ())
    beam=[root]  # (cost, mask, labels, masses, perm)
    terminals=[]  # (cost, perm)
    for d in range(0, 21):
        if deadline and time.time()>deadline: break
        cands=[]  # (score_for_sort, cost, mask, parent_idx, c, term)
        for si,st in enumerate(beam):
            cost,mask,labels,masses,perm=st
            if len(masses)==m:
                # already singleton: any completion has same cost
                rem=[c for c in range(21) if not (mask>>c)&1]
                terminals.append((cost, tuple(perm)+tuple(rem))); continue
            for c in range(21):
                if (mask>>c)&1: continue
                g=len(masses)
                comp=labels.astype(np.int64)*7+fo.dig[:,c]
                cm=np.bincount(comp,weights=fo.r,minlength=7*g)
                cm2=cm.reshape(g,7)
                ss=(cm2*cm2).sum(axis=1)
                C=ss/(masses*masses)
                mk=C<1.0-1e-15
                add=float(np.sum(masses[mk]*L.phi_fast(C[mk]))) if mk.any() else 0.0
                nzc=int(np.count_nonzero(cm))
                term=nzc==m
                nc=cost+add
                if counts is not None: counts["beam_expansions"]=counts.get("beam_expansions",0)+1
                cands.append((nc,mask|(1<<c),si,c,term,perm))
        if not cands: break
        # dedupe masks keep min cost
        bestmask={}
        for idx,(nc,nm,si,c,term,perm) in enumerate(cands):
            old=bestmask.get(nm)
            if old is None or nc<old[0]-1e-15:
                bestmask[nm]=(nc,idx)
        winners=sorted(bestmask.values(), key=lambda z:z[0])
        # noise diversification: sample among top 3*width with noise
        if noise>0:
            sel=winners[:max(width*4,width)]
            scores=[(w[0]+rng.normal(0,noise)) for w in sel]
            order=np.argsort(scores)
            if len(order)>width:
                # always keep top width//2 by pure cost
                pure=[winners[i] for i in range(min(width//2,len(winners)))]
                seen=set(id(w) for w in pure)
                ext=[sel[i] for i in order if id(sel[i]) not in seen][:width-len(pure)]
                winners=pure+ext
            else:
                winners=[sel[i] for i in order]
        else:
            winners=winners[:width]
        newbeam=[]
        for nc,idx in winners[:width]:
            _,nm,si,c,term,perm=cands[idx]
            cost,mask,labels,masses,perm0=beam[si]
            _,nl,nmasses,term2=fo.expand(labels,masses,c)
            nperm=perm0+(c,)
            if len(nmasses)==m:
                rem=[x for x in range(21) if not (nm>>x)&1]
                terminals.append((nc, nperm+tuple(rem)))
            else:
                newbeam.append((nc,nm,nl,nmasses,nperm))
        beam=newbeam
        if not beam: break
        if counts is not None: counts["beam_levels"]=counts.get("beam_levels",0)+1
    terminals.sort(key=lambda z:z[0])
    if not terminals: return None,None,[]
    # dedupe by order
    seen=set(); ded=[]
    for cost,o in terminals:
        if o in seen: continue
        seen.add(o); ded.append((cost,o))
        if len(ded)>=30: break
    bo=list(ded[0][1]); bv=fo.rphi(bo); counts["order_evals"]+=1
    ded=[(fo.rphi(list(o)), o) for cost,o in ded]
    ded.sort(key=lambda z:z[0])
    return bo, bv, ded

def run_beam(fo, seed, tag, code, budget, rng, counts, best, arch, start):
    deadline=start+budget
    round_i=0
    widths=[120,260,480,800]
    while time.time()<deadline:
        w=widths[min(round_i,len(widths)-1)]
        noise=0.0 if round_i==0 else float(rng.choice([0.0005,0.001,0.002,0.004]))
        bo,bv,ded=beam_search(fo,w,rng,noise=noise,counts=counts,deadline=deadline)
        round_i+=1
        if bo is None: break
        for cost,o in ded:
            add_arch(arch,list(o),float(cost))
            if cost<best["R_phi"]-1e-13:
                best={"order":list(map(int,o)),"R_phi":float(cost)}; counts["improvements"]+=1
        log(tag,f"beam round {round_i} W={w} noise={noise} rawbest={ded[0][0]:.15f} rphi={bv:.15f} best={best['R_phi']:.15f}")
        write_state(tag,"beam",code,best,arch,counts,start,budget,{"round":round_i,"width":w})
        if time.time()>deadline: break
    return best

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--role",required=True,choices=["sa","anneal","ils","evo","beam"])
    ap.add_argument("--code",default="current")
    ap.add_argument("--candidate",default=None)
    ap.add_argument("--tag",required=True)
    ap.add_argument("--budget",type=float,default=90.0)
    ap.add_argument("--seed",type=int,default=1)
    ap.add_argument("--seed-order",default=None)
    args=ap.parse_args()
    rng=np.random.default_rng(args.seed)
    K,D,wt,fo_py,seed=load_seed(args.code,args.candidate)
    fo = fo_py if args.role == "beam" else M.FastOrderEval(D, wt)
    if args.seed_order and args.seed_order!="none":
        seed=[int(x) for x in args.seed_order.split(",")]
    counts={"order_evals":0,"improvements":0,"restarts":0,"beam_expansions":0,"beam_levels":0}
    best=None; arch=[]; start=time.time()
    # seed baseline
    v0=fo.rphi(seed); counts["order_evals"]+=1
    best={"order":list(seed),"R_phi":float(v0)}; add_arch(arch,seed,v0)
    # poll peer/own state bests
    peers=read_peer_best(args.tag,args.code)
    for pv,po,src in peers:
        if pv < best["R_phi"]-1e-13:
            # re-evaluate exactly with our evaluator
            v=fo.rphi(po); counts["order_evals"]+=1
            if v<best["R_phi"]-1e-13:
                best={"order":list(map(int,po)),"R_phi":float(v)}
                log(args.tag,"imported peer best",src,v)
    add_arch(arch,best["order"],best["R_phi"])
    log(args.tag,f"start role={args.role} code={args.code} seedRphi={v0:.15f} best={best['R_phi']:.15f}")
    fn={"sa":run_sa,"anneal":run_sa,"ils":run_ils,"evo":run_evo,"beam":run_beam}[args.role]
    best=fn(fo,seed,args.tag,args.code,args.budget,rng,counts,best,arch,start)
    write_state(args.tag,args.role,args.code,best,arch,counts,start,args.budget,{"done":True})
    log(args.tag,"DONE best",repr(best["R_phi"]),"order",best["order"],"evals",counts["order_evals"])
    return 0

if __name__=="__main__":
    sys.exit(main())
