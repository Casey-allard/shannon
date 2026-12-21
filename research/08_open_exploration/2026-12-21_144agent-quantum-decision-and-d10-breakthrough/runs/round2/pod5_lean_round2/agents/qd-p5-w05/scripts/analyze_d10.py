"""Compute exact d10 M=134753 decomposition + trie candidate statistics."""
import hashlib, json, os, itertools
from collections import defaultdict
HERE=os.path.dirname(os.path.abspath(__file__)); AGENT=os.path.abspath(os.path.join(HERE,'..'))
CAMPAIGN=os.path.abspath(os.path.join(HERE,'../../../../../..'))
W=os.path.join(CAMPAIGN,'runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json')
with open(W,'rb') as f: raw=f.read()
sha=hashlib.sha256(raw).hexdigest(); pts=[tuple(x) for x in json.loads(raw.decode())['points']]
assert len(pts)==134753 and len(set(pts))==134753
def cyc(a,b):
    d=(a-b)%7; return min(d,7-d)
def close(a,b,k): return all(cyc(a[i],b[i])<2 for i in range(k))
fib=defaultdict(set)
for x in pts: fib[x[:5]].add(x[5:])
groups=defaultdict(list)
for a,bs in fib.items(): groups[frozenset(bs)].append(a)
classes=[]
for fs,keys in sorted(groups.items(), key=lambda kv:(-len(kv[0]),len(kv[1]))):
    classes.append((tuple(sorted(keys)),tuple(sorted(fs))))
assert len(classes)==9
Rs=[c[0] for c in classes]; Fs=[c[1] for c in classes]
# verify products reconstruct witness
rec=set()
for i in range(9):
    for a in Rs[i]:
        for b in Fs[i]: rec.add(a+b)
assert rec==set(pts)
for i in range(9):
    for S in (Rs[i],Fs[i]):
        for a,b in itertools.combinations(S,2):
            assert not close(a,b,5)
def candidate_pairs(A,B=None):
    """leaf-level candidate count of depth-3 prefix trie (same/cross)"""
    if B is None:
        leaves=defaultdict(list)
        for x in A: leaves[x[:3]].append(x)
        keys=sorted(leaves); same=sum(len(v)*(len(v)-1)//2 for v in leaves.values()); cross=0
        for ai in range(len(keys)):
            for bi in range(ai+1,len(keys)):
                if close(keys[ai],keys[bi],3): cross+=len(leaves[keys[ai]])*len(leaves[keys[bi]])
        return same+cross,same,cross,len(leaves)
    la=defaultdict(list); lb=defaultdict(list)
    for x in A: la[x[:3]].append(x)
    for y in B: lb[y[:3]].append(y)
    tot=0; bp=0
    for a,va in la.items():
        for b,vb in lb.items():
            if close(a,b,3): tot+=len(va)*len(vb); bp+=1
    return tot,bp
# distinct factor sets
allf=[('R',i,Rs[i]) for i in range(9)]+[('F',i,Fs[i]) for i in range(9)]
seen={}
for tag,i,S in allf: seen.setdefault(frozenset(S),[]).append(f'{tag}{i}')
factor_stats=[]
for k,v in seen.items():
    S=list(k); c,same,cross,nl=candidate_pairs(S)
    factor_stats.append({'aliases':v,'size':len(S),'depth3_leaf_pairs':c,'same_leaf':same,'cross_leaf':cross,'nonempty_leaves':nl})
    # verify packing
    for a,b in itertools.combinations(S,2): assert not close(a,b,5)
seps=[]; total_direct=0; total_trie=0; total_bucketpairs=0
for i,j in itertools.combinations(range(9),2):
    Ri,Fi=Rs[i],Fs[i]; Rj,Fj=Rs[j],Fs[j]
    sepR=all(not close(a,b,5) for a in Ri for b in Rj)
    sepF=all(not close(a,b,5) for a in Fi for b in Fj)
    assert sepR or sepF
    opts=[]
    if sepR: tc,bp=candidate_pairs(Ri,Rj); opts.append(('R',len(Ri)*len(Rj),tc,bp))
    if sepF: tc,bp=candidate_pairs(Fi,Fj); opts.append(('F',len(Fi)*len(Fj),tc,bp))
    opts.sort(key=lambda x:x[2]); ch=opts[0]
    total_direct+=ch[1]; total_trie+=ch[2]; total_bucketpairs+=ch[3]
    seps.append({'i':i,'j':j,'sepR':sepR,'sepF':sepF,'chosen':ch[0],'direct_pairs':ch[1],'trie_candidate_pairs':ch[2],'close_bucket_pairs':ch[3]})
out={'witness':W.split('/runs/')[1],'sha256':sha,'d':10,'M':134753,'verified_reconstruction':True,
 'distinct_first5':710,'rectangles':[{'i':i,'R_size':len(Rs[i]),'F_size':len(Fs[i]),'product':len(Rs[i])*len(Fs[i])} for i in range(9)],
 'distinct_factor_sets':len(seen),'factor_stats':factor_stats,
 'sum_factor_depth3_leaf_pairs':sum(x['depth3_leaf_pairs'] for x in factor_stats),
 'separations':seps,'sep_R_count':sum(1 for s in seps if s['chosen']=='R'),'sep_F_count':sum(1 for s in seps if s['chosen']=='F'),
 'total_sep_direct_pairs':total_direct,'total_sep_trie_candidate_pairs':total_trie,'total_sep_close_bucket_pairs':total_bucketpairs,
 'baseline_threshold_d10':135093,'shortfall':340,'above_baseline':False,
 'note':'d10 M=134753 intermediate witness; below baseline threshold 135093. Round2 Lean primary certifies the generic cross-trie soundness + d5 factor packing/separation checker extension only; full d10 data-instantiation theorem not completed before wrap-up.'}
os.makedirs(os.path.join(AGENT,'outputs'),exist_ok=True)
with open(os.path.join(AGENT,'outputs','d10_candidate_stats.json'),'w') as f: json.dump(out,f,indent=1,sort_keys=True); f.write('\n')
print('wrote stats; direct',total_direct,'trie candidates',total_trie)
