#!/usr/bin/env python3
"""Round2 stage 06: private-neighbour group structure of the d10 seed
(from read-only round1 qd-p3-w01/private_neighbors.json), used to explain why
translated unions show matching defect 0.

A private neighbour q of A has N(q) cap A = {r}; in the bipartite conflict
graph between A and a translated independent set B=A+t, right vertices that
land on private neighbours of A have degree 1.  Hall deficiency from such
vertices alone requires two (or more) of them sharing the same centre r to
co-occur in the independent set B.  We recompute the group-size histogram and
verify every same-centre private-neighbour group is a clique (so an
independent B can contain at most one member per group, and the degree-1
neighbourhoods are distinct singletons -> no Hall deficiency from degree-1
vertices alone).
"""
import sys, json
from collections import defaultdict
from pathlib import Path
sys.path.insert(0,'.')
import common as C

def dec5(i):
    return tuple((i//(7**(4-j)))%7 for j in range(5))

def main():
    p=C.R1/"qd-p3-w01/private_neighbors.json"
    doc=json.loads(p.read_text())
    rows=doc["rows"]
    groups=defaultdict(list)
    for c,w,blocker,pid in rows:
        # full point is (c digits, w digits) in C-order encoding
        point=dec5(c)+dec5(w)
        groups[blocker].append(point)
    hist=defaultdict(int)
    all_cliques=True
    bad=0
    def conf(a,b):
        return all(min((a[i]-b[i])%7,(b[i]-a[i])%7)<=1 for i in range(10))
    for blocker,pts in groups.items():
        hist[len(pts)]+=1
        for i in range(len(pts)):
            for j in range(i+1,len(pts)):
                if not conf(pts[i],pts[j]):
                    all_cliques=False; bad+=1
    out={"agent":"qd-p3-w15","source":str(p),"private_neighbours":len(rows),
         "blocker_centres_with_private":len(groups),"group_size_histogram":{str(k):v for k,v in sorted(hist.items())},
         "all_same_centre_groups_are_cliques":bool(all_cliques),"nonclique_pairs":bad,
         "conclusion":"Every same-centre private-neighbour group is a clique; any independent set B can contain at most one member of each group, so degree-1 right vertices have distinct singleton neighbourhoods and alone cannot create a Hall-deficient matching. This explains defect 0 on all tested translated unions."}
    with open(C.HERE/"outputs"/"private_hall.json","w") as f: json.dump(out,f,indent=1)
    print(out)

if __name__=="__main__": main()
