#!/usr/bin/env python3
"""Lightweight Round-2 audit of the d10 M=134753 witness + scoped subset.
Uses only stdlib. Run with CUDA_VISIBLE_DEVICES="" pinned python -B -W error."""
import hashlib, json, itertools
from pathlib import Path
HERE=Path(__file__).resolve().parent
CAMP=HERE.parents[4]
W=CAMP/'runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json'
EXPECT='661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94'
raw=W.read_bytes()
sha=hashlib.sha256(raw).hexdigest()
obj=json.loads(raw)
pts=[tuple(int(x) for x in p) for p in obj['points']]
d=int(obj['d']); M=int(obj['claimed_M'])
assert sha==EXPECT, (sha,EXPECT)
assert d==10 and M==134753 and len(pts)==M and len(set(pts))==M
def dist(a,b):
    x=(a-b)%7
    return x if x<=3 else 7-x
def near(a,b): return dist(a,b)<2
# prefix-bucket statistics for k=1,2,3
stats={}
for k in (1,2,3):
    buckets={}
    for p in pts:
        buckets.setdefault(p[:k],[]).append(p)
    keys=list(buckets)
    neigh_pairs=0; cand_pairs=0; within=0
    for key in keys:
        bs=buckets[key]
        within += len(bs)*(len(bs)-1)//2
        for off in itertools.product((-1,0,1), repeat=k):
            nb=tuple((key[i]+off[i])%7 for i in range(k))
            if nb<=key: continue  # count unordered distinct bucket pairs once
            cs=buckets.get(nb)
            if cs is not None:
                neigh_pairs += 1
                cand_pairs += len(bs)*len(cs)
    sizes=sorted(len(v) for v in buckets.values())
    stats[str(k)]={
        'nonempty_buckets':len(buckets),
        'min_bucket':sizes[0],'max_bucket':sizes[-1],
        'neighbor_bucket_pairs_unordered':neigh_pairs,
        'within_bucket_point_pairs':within,
        'cross_neighbor_point_pairs':cand_pairs,
        'candidate_point_pairs_total':within+cand_pairs,
        'naive_unordered_point_pairs':M*(M-1)//2,
    }
# scoped subset: 9 concrete witness points (first 9 in file order)
N=9
sub=pts[:N]
# check subset distinct and pairwise non-conflicting exactly
assert len(set(sub))==N
def conf(a,b): return all(near(a[i],b[i]) for i in range(10))
assert all(not conf(sub[i],sub[j]) for i in range(N) for j in range(i+1,N))
rep={
 'witness_path':'runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json',
 'witness_sha256':sha,'sha256_matches_expected':sha==EXPECT,
 'd':d,'M':M,'observed_points':len(pts),'distinct_points':len(set(pts)),
 'prefix_bucket_stats':stats,
 'scoped_subset':{'N':N,'selection':'first 9 points in witness file order','points':[list(p) for p in sub],
   'exact_zero_conflict_pairs_verified_in_python':True},
 'note':'Python statistics only; no full Lean kernel certificate of M134753 is claimed in this Round-2 module.'
}
(HERE/'audit_stats.json').write_text(json.dumps(rep,indent=2)+'\n')
print(json.dumps({k:v for k,v in rep.items() if k!='scoped_subset'},indent=1))
print('scoped subset:',sub)
