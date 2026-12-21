"""Iterated local search / exact-repair LNS with plateau+tabu guidance on
Z7^10 independent sets, starting from the verified M=134753 witness.
Moves: choose low-blocker outside cells, take union of their blocker sets R
in the current code, delete R, compute the exact freed cavity pool T in
N(R), solve max independent set on T exactly (B&B for small T, HiGHS MILP
otherwise), replace R by I.  Every accepted state is built from exact blocker
tests; improved states are re-verified exactly."""
import sys, os, json, time, argparse, hashlib, random
from pathlib import Path
from collections import defaultdict, Counter
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
sys.path.insert(0,str(HERE))
from d10lib import Fibers, build_nb5, N5CELLS, key_to_coords, load_witness
CAMP=HERE.parents[5]
WITNESS=CAMP/'runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json'

def coords10(keys):
    keys=np.asarray(keys,dtype=np.int64)
    xs=keys//N5CELLS; ys=keys%N5CELLS
    cx=key_to_coords(xs); cy=key_to_coords(ys)
    return np.concatenate([cx.astype(np.int16),cy.astype(np.int16)],axis=1)

def build_adj(keys):
    n=len(keys)
    if n==0: return []
    c=coords10(keys)
    adj=[0]*n
    for i in range(n-1):
        diff=np.abs(c[i+1:]-c[i]); diff=np.minimum(diff,7-diff)
        m=(diff<=1).all(axis=1)
        for jj in np.flatnonzero(m):
            j=i+1+int(jj); adj[i]|=1<<j; adj[j]|=1<<i
    return adj

def alpha_bb(adj):
    n=len(adj); best=[0,[]]
    def rec(cand,cur):
        if len(cur)+cand.bit_count()<=best[0]: return
        if cand==0:
            if len(cur)>best[0]: best[0]=len(cur); best[1]=list(cur)
            return
        c=cand; v=-1; md=-1
        while c:
            lb=c&-c; i=lb.bit_length()-1; dd=(adj[i]&cand).bit_count()
            if dd>md: md=dd; v=i
            c^=lb
        rec(cand & ~adj[v] & ~(1<<v), cur+[v])
        rec(cand & ~(1<<v), cur)
    rec((1<<n)-1,[])
    return best[0],best[1]

def milp_mis(adj, time_limit=3.0):
    n=len(adj)
    if n==0: return 0,[],0
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import coo_matrix
    rs=[]; cs=[]
    for u in range(n):
        bits=adj[u] & ~((1<<(u+1))-1)
        while bits:
            lb=bits&-bits; v=lb.bit_length()-1; bits^=lb
            rs.append(u); cs.append(v)
    if rs:
        E=len(rs); rows=np.repeat(np.arange(E),2)
        cols=np.empty(2*E,dtype=np.int64); cols[0::2]=rs; cols[1::2]=cs
        A=coo_matrix((np.ones(2*E),(rows,cols)),shape=(E,n)).tocsr()
        cons=LinearConstraint(A,-np.inf,1)
    else: cons=()
    res=milp(c=-np.ones(n),integrality=np.ones(n),bounds=Bounds(0,1),constraints=cons,
             options={"time_limit":time_limit,"mip_rel_gap":0.0,"presolve":True})
    sol=[i for i in range(n) if res.x is not None and res.x[i]>0.5]
    return (len(sol) if sol else 0), sol, int(res.status)

def solve_T(T, exact_limit=70, milp_time=2.0):
    t=len(T)
    if t==0: return 0,[],0,"empty"
    adj=build_adj(T)
    if t<=exact_limit:
        a,sel=alpha_bb(adj); return a,sel,0,"bb_exact"
    a,sel,status=milp_mis(adj,time_limit=milp_time)
    return a,sel,status,("milp_opt" if status==0 else "milp_time")

class State:
    def __init__(self, points, nb):
        self.nb=nb
        self.fibers={}
        self.points=set()
        for p in np.asarray(points,dtype=np.int16):
            x=int((p[:5].astype(np.int64)*np.array([2401,343,49,7,1])).sum())
            y=int((p[5:].astype(np.int64)*np.array([2401,343,49,7,1])).sum())
            self.fibers.setdefault(x,set()).add(y); self.points.add(x*N5CELLS+y)
        self.dil={}
        for x in list(self.fibers): self._recompute(x)
    def _recompute(self,x):
        s=self.fibers.get(x)
        if not s:
            self.fibers.pop(x,None); self.dil.pop(x,None); return
        ys=np.fromiter(s,dtype=np.int32,count=len(s))
        arr=np.zeros(N5CELLS,dtype=bool)
        arr[self.nb[ys].reshape(-1)]=True
        self.dil[x]=arr
    def remove(self, keys):
        by=defaultdict(list)
        for k in keys: by[int(k)//N5CELLS].append(int(k)%N5CELLS); self.points.discard(int(k))
        for x,ys in by.items():
            s=self.fibers.get(x)
            if s:
                s.difference_update(ys)
                self._recompute(x)
    def add(self, keys):
        by=defaultdict(list)
        for k in keys:
            k=int(k); self.points.add(k); by[k//N5CELLS].append(k%N5CELLS)
        for x,ys in by.items():
            self.fibers.setdefault(x,set()).update(ys); self._recompute(x)
    def blockers(self, cell):
        x=int(cell)//N5CELLS; y=int(cell)%N5CELLS
        nby=self.nb[y].tolist()
        out=[]
        for q in self.nb[x]:
            s=self.fibers.get(int(q))
            if s:
                inter=s.intersection(nby)
                for yy in inter: out.append(int(q)*N5CELLS+yy)
        return out
    def freed_pool(self, R_keys):
        arrs=[]
        for k in R_keys:
            x=int(k)//N5CELLS; y=int(k)%N5CELLS
            arr=(self.nb[x][:,None].astype(np.int64)*N5CELLS + self.nb[y][None,:]).reshape(-1)
            arrs.append(arr)
        if not arrs: return np.array([],dtype=np.int32)
        u=np.unique(np.concatenate(arrs)).astype(np.int32)
        xs=u//N5CELLS; ys=u%N5CELLS
        order=np.argsort(xs,kind='stable'); xs=xs[order]; ys=ys[order]; u=u[order]
        bounds=np.flatnonzero(np.r_[True,xs[1:]!=xs[:-1]]); ends=np.r_[bounds[1:],len(xs)]
        free=[]
        for st,en in zip(bounds,ends):
            x=int(xs[st]); yg=ys[st:en]; ug=u[st:en]
            rows=[self.dil[int(q)] for q in self.nb[x] if int(q) in self.dil]
            if rows:
                blocked=np.zeros(len(yg),dtype=bool)
                for d in rows: blocked |= d[yg]
                fg=ug[~blocked]
            else: fg=ug
            if len(fg): free.append(fg)
        if not free: return np.array([],dtype=np.int32)
        return np.concatenate(free)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--iters',type=int,default=30)
    ap.add_argument('--seed',type=int,default=1)
    ap.add_argument('--kmax',type=int,default=18)
    ap.add_argument('--time',type=float,default=60.0)
    ap.add_argument('--out',type=str,default='ils_out.json')
    ap.add_argument('--exact_limit',type=int,default=70)
    ap.add_argument('--milp_time',type=float,default=2.0)
    args=ap.parse_args()
    rng=random.Random(args.seed)
    t0=time.time()
    pts,obj=load_witness(WITNESS)
    nb=build_nb5()
    st=State(pts,nb)
    M0=len(st.points)
    low=np.load(OUT/'low_cells_k1_4.npz')
    keys_by_k={k:low[f'k{k}'] for k in (1,2,3,4)}
    probs=[0.05,0.40,0.35,0.20]
    tabu=set(); tabu_exp={}
    bestM=M0; best_snap=None
    moved=0; accepted=0; gains=0; statuses=Counter(); neutral_diff=0; fail=0
    total_delta=0
    log=[]
    for it in range(args.iters):
        if time.time()-t0>args.time: break
        # choose low cells and build R = union current blockers
        R=set(); tries=0
        while tries<20 and len(R)<2:
            tries+=1
            k=rng.choices([1,2,3,4],weights=probs)[0]
            arr=keys_by_k[k]
            cell=int(arr[rng.randrange(len(arr))])
            if cell in st.points: continue
            bl=st.blockers(cell)
            if not bl: continue
            # tabu: avoid immediately undoing a recently added point (aspiration: small R)
            if any(tabu_exp.get(int(x),0)>it for x in bl) and len(R)+len(bl)>2 and rng.random()<0.8:
                continue
            R.update(int(x) for x in bl)
        # optionally add more cells to reach richer cavity pool
        extra_rounds=rng.choice([0,0,1,1,2])
        for _ in range(extra_rounds):
            k=rng.choice([2,2,3,3,4])
            arr=keys_by_k[k]; cell=int(arr[rng.randrange(len(arr))])
            if cell in st.points: continue
            bl=st.blockers(cell)
            new=R|set(int(x) for x in bl)
            if 2<=len(new)<=args.kmax: R=new
        if len(R)<2 or len(R)>args.kmax:
            continue
        R=sorted(R); oldset=set(R)
        st.remove(R)
        T=st.freed_pool(R)
        t=len(T)
        if t<len(R):
            st.add(R); fail+=1; continue
        if t==len(R):
            st.add(R); statuses['trivial']+=1; continue
        a,sel,status,kind=solve_T(T, exact_limit=args.exact_limit, milp_time=args.milp_time)
        statuses[kind]+=1
        newkeys=[int(T[i]) for i in sel]
        delta=len(newkeys)-len(R)
        if delta>0:
            st.add(newkeys); gains+=1; total_delta+=delta; accepted+=1; moved+=1
            for k in R: tabu_exp[int(k)]=it+rng.randint(5,15)
            for k in newkeys: tabu_exp[int(k)]=it+rng.randint(5,15)
            if len(st.points)>bestM:
                bestM=len(st.points); best_snap=set(st.points)
                print("NEW BEST",bestM,"delta",delta,"iter",it,"time",round(time.time()-t0,2),flush=True)
                # save improved witness
                ka=np.fromiter(sorted(best_snap),dtype=np.int64,count=len(best_snap))
                cc=np.concatenate([key_to_coords(ka//N5CELLS),key_to_coords(ka%N5CELLS)],axis=1)
                pts_arr=cc.astype(int).tolist()
                wp=OUT/f"ils_d10_seed{args.seed}_M{bestM}.json"
                wp.write_text(json.dumps({"witness_id":f"qd-p3-w21-r2-ils-s{args.seed}-M{bestM}-v1","kind":"discrete_z7","d":10,"claimed_M":bestM,"points":pts_arr}))
                print("SAVED",wp,flush=True)
        elif delta==0:
            newset=set(newkeys)
            if newset!=oldset:
                st.add(newkeys); accepted+=1; moved+=1; neutral_diff+=1
                # tabu marks newly added plateau points
                for k in newkeys: tabu_exp[int(k)]=it+rng.randint(5,15)
            else:
                st.add(R)
        else:
            # should not happen for exact repair; restore R and count
            st.add(R); fail+=1
        if (it+1)%5==0:
            print("it",it+1,"M",len(st.points),"gains",gains,"neutral_diff",neutral_diff,"acc",accepted,"status",dict(statuses),"time",round(time.time()-t0,1),flush=True)
    # final exact verification of best state if improved or current
    ka=np.fromiter(sorted(st.points),dtype=np.int64,count=len(st.points))
    cc=np.concatenate([key_to_coords(ka//N5CELLS),key_to_coords(ka%N5CELLS)],axis=1)
    # exact check current state using Fibers
    fb2=Fibers(cc.astype(np.int16),nb)
    exact_ok=fb2.exact_independent(verbose=False)
    res={"seed":args.seed,"iters_requested":args.iters,"iters_done":it+1,"M_start":M0,"M_final":len(st.points),
         "best_M":bestM,"exact_independent_final_state":bool(exact_ok),"gains":gains,"total_delta":total_delta,
         "accepted":accepted,"neutral_diff":neutral_diff,"fail":fail,"statuses":dict(statuses),
         "time_s":round(time.time()-t0,1),"kmax":args.kmax,"exact_limit":args.exact_limit,"milp_time":args.milp_time}
    (OUT/args.out).write_text(json.dumps(res,indent=1))
    print("FINAL",json.dumps(res),flush=True)

if __name__=='__main__': main()
