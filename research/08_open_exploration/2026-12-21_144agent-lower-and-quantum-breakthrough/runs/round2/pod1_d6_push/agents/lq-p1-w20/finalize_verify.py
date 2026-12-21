"""Final exact verification + negative-search capture for lq-p1-w20 Round 2 (d6 from M=1120)."""
import os, sys, json, hashlib, itertools, glob, time
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import numpy as np
import d6_tools as T

pts, d0, sha = T.load_start()
M=len(pts)
v=T.verify_two(pts)
assert v["both_ok"]
print("START sha256", sha)
print("d=6 M", M, "bitmask", v["bitmask"], "direct", v["direct"], "both_ok", v["both_ok"])

# k=1 (coord0) slice decomposition into 7 fibers in Z7^5
slices=[set() for _ in range(7)]
for p in pts: slices[p[0]].add(tuple(p[1:]))
sizes=[len(s) for s in slices]
adj=[sizes[a]+sizes[(a+1)%7] for a in range(7)]
# Z7^5 neighbor table
N5=7**5; W5=(7**np.arange(5)).astype(np.int64)
OFF5=np.array(list(itertools.product((-1,0,1),repeat=5)),dtype=np.int64)
D5=np.empty((N5,5),dtype=np.int8)
for j in range(5): D5[:,j]=(np.arange(N5)//(7**j))%7
NB5=np.empty((N5,243),dtype=np.int32)
for c0 in range(0,N5,1024):
    X=D5[c0:c0+1024].astype(np.int32)
    NB5[c0:c0+len(X)]=((X[:,None,:]+OFF5.astype(np.int32)[None,:,:])%7)@(W5.astype(np.int32))
def enc(t):
    s=0
    for j in range(5): s+=t[j]*(7**j)
    return s
def N_of(S):
    out=np.zeros(N5,dtype=bool)
    for p in S: out[NB5[enc(p)]]=True
    return out
print("k=1 slice sizes (coord0=0..6):", sizes, "sum", sum(sizes))
print("adjacent slice sums:", adj)
# single-point addition candidates: allowed = complement N(T_{a-1} union T_a union T_{a+1})
add_cand=[]
allowed_sizes=[]
for a in range(7):
    N=N_of(slices[(a-1)%7]|slices[a]|slices[(a+1)%7])
    add_cand.append(int((~N).sum()))
    # allowed region for whole slice: complement N(T_{a-1} union T_{a+1})
    Nn=N_of(slices[(a-1)%7]|slices[(a+1)%7])
    allowed_sizes.append(int((~Nn).sum()))
print("single-point-addition candidates per slice:", add_cand)
print("allowed-region sizes A_a (complement N(T_{a-1} union T_{a+1})):", allowed_sizes)
# pair MILP results (from pair_opt.py captured output/pair_opt.json)
pair=None
pp=os.path.join(HERE,"output","pair_opt.json")
if os.path.exists(pp):
    with open(pp) as f: pair=json.load(f)
print("pair MILP summary:")
if pair:
    for k in sorted(pair,key=int):
        r=pair[k]; print("  ",r)
# LNS logs summary
lns={}
for fp in sorted(glob.glob(os.path.join(HERE,"output","lns_r2s*.txt"))):
    with open(fp) as f: txt=f.read()
    last=[l for l in txt.strip().splitlines() if l.startswith("done")]
    lns[os.path.basename(fp)]={"last":last[-1] if last else None}
print("LNS logs:", json.dumps(lns,indent=1))
out={
 "agent":"lq-p1-w20","pod":"pod1_d6_push","task":"R2-1 / task-29",
 "start":{"path":"runs/round2/pod1_d6_push/START_d6_M1120.json","sha256":sha,"d":6,"M":M,"witness_id":d0.get("witness_id")},
 "best_verified_M":M,"new_witness_gt_1120_found":False,
 "verify_two_method_exact":{"bitmask":v["bitmask"],"direct":v["direct"],"both_ok":v["both_ok"]},
 "k1_fiber_decomposition":{"coord":"0","slice_sizes":sizes,"adjacent_sums":adj,
   "allowed_region_sizes":allowed_sizes,"single_point_addition_candidates":add_cand,
   "note":"7 fibers T_a subset Z7^5; T_a independent, adjacent T_a,T_{a+1} cross-independent (union independent in Z7^5); sum=1120."},
 "single_slice_exact_max":{"source":"slice_max_ind.py captured stdout: MILP alpha(A_a)=|T_a| for all a=0..6",
   "alpha":[197,145,208,84,213,122,151],"slice_sizes":sizes,"all_equal":True},
 "pair_optimization_milp":pair,
 "pair_note":"Exact pair optimum alpha(B) proved equal to current for pairs (0,1)=342, (2,3)=292, (5,6)=273 (status 0 Optimal). Pairs (1,2),(4,5) hit time limit with no incumbent; pairs (3,4),(6,0) hit time limit with incumbents 161.0 and 184.0 (<= current 297/348). No pair improvement found; unresolved pairs not proven optimal.",
 "lns_logs":lns,
 "lns_note":"6 seeds x 180s (~15-16k iters each, 96k total) own LNS from M1120, gains=0, best M=1120; earlier smoke/bench runs also best 1120.",
 "threshold":{"certified_baseline":3.2588407547461085,"d6_min_M_to_beat_baseline":1198,
   "M":M,"is_new_intermediate_record":False,"beats_certified_baseline":False,
   "note":"M=1120 equals START seed, below M>=1121 intermediate and M>=1198 baseline threshold. No new record claimed."},
 "result":{"status":"exact verification of START M=1120 + exact single-slice/pair-partial MILP negative evidence + numerical LNS negative search; no M>1120 witness found"}
}
with open(os.path.join(HERE,"output.json"),"w") as f: json.dump(out,f,indent=2)
with open(os.path.join(HERE,"output.txt"),"w") as f:
    f.write("lq-p1-w20 Round-2 d=6 M=1120 verification & negative-search log\n")
    f.write(f"START sha256 {sha}\nd=6 M={M}\n")
    f.write(f"verify bitmask: {v['bitmask']}\nverify direct: {v['direct']}\nboth_ok={v['both_ok']}\n")
    f.write(f"k=1 slice sizes {sizes} sum={sum(sizes)}\nadjacent sums {adj}\n")
    f.write(f"allowed region sizes {allowed_sizes}\nsingle-point additions {add_cand}\n")
    f.write("single-slice exact max: alpha(A_a)=|T_a| for all 7 slices\n")
    f.write(f"pair MILP results: {json.dumps(pair)}\n")
    f.write(f"LNS: {json.dumps(lns)}\n")
    f.write("best verified M=1120 (START only); no verified M>1120 witness found; M>=1198 needed to beat certified baseline.\n")
print("wrote output.json/output.txt")
