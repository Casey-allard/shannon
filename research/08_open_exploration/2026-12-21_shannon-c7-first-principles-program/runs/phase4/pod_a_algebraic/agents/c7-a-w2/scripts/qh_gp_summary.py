#!/usr/bin/env python3
"""Phase 4 summary: exact Q_H facts, clique partition certificate, G_p upper/lower screens."""
import json, os, sys, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qh_common_min import S0, verts2, adjacency_Q

THETA_Q = 5.216754752740535
V, A = adjacency_Q()
S = S0((1,2,3))
parts = json.load(open(os.path.join(os.path.dirname(__file__), '..', 'outputs', 'clique_partition.json')))
# validate partition: disjoint, cover, each a clique
allv = sorted(v for c in parts for v in c)
ok_part = (len(parts)==7 and all(len(c)==7 for c in parts) and allv==list(range(49)))
ok_cliques = all(all(A[i,j] or i==j for i in c for j in c) for c in parts)
# build M=block diag J7 (after permutation); eigenvalues: 7 (x7), 0 (x42)
out = {
 "QH": {"B": [1,2,3], "S0_size": len(S), "nonzero_S0": len(S)-1, "degree": int(A.sum(axis=1)[0]),
        "edges": int(A.sum()//2), "alpha": 4, "theta_Q": THETA_Q, "Theta_Q_lower_sqrt21": math.sqrt(21),
        "fractional_clique_cover": 6.125, "Delsarte": "theta_Q (prior)"},
 "clique_partition": {"valid": bool(ok_part and ok_cliques), "num_cliques": len(parts),
                      "sizes": [len(c) for c in parts], "cliques": parts,
                      "representation":"d=1, M = block-diag J_7 (permuted to partition); M_vv=1, M_uv=1 iff same clique (edge), nonedges zero",
                      "rank": 7, "singular_values": "7 (multiplicity 7), 0 (multiplicity 42)",
                      "G_p_upper": "7 * 7^p (divided by d=1)"},
}
ps = [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9]
table = {}
for p in ps:
    upper = 7.0 * 7.0**p
    # trace lower bounds for fixed d=1..4: 49^p d^{p-1}
    tr = {str(d): 49.0**p * d**(p-1.0) for d in (1,2,3,4)}
    table[str(p)] = {
        "best_upper_found": upper,
        "ratio_upper_over_theta": upper/THETA_Q,
        "below_theta": bool(upper < THETA_Q),
        "trace_lower_d1": tr["1"], "trace_lower": tr,
        "max_lower": max(4.0, math.sqrt(21.0), tr["1"]),
    }
out["p_table"] = table
# load search outputs for record
for fn in ['bc_d2.json','seeded_d2.json','general_d1.json','general_d2.json','similarity_d2.json']:
    try:
        d = json.load(open(os.path.join(os.path.dirname(__file__), '..', 'outputs', fn)))
        out.setdefault('loaded', {})[fn] = {k: (v.get('best') if isinstance(v,dict) and 'best' in v else v)
                                              for k,v in d.items() if k not in ('theta_Q','results','seed_value') or isinstance(v,(int,float,str))}
    except Exception as e:
        out.setdefault('loaded', {})[fn] = str(e)
out["status"] = "No certified G_p representation with value < theta(Q_H)=5.216754752740535 was found; best upper is 7*7^p from a 7-clique partition (d=1), which is > theta for all p tested and tends to 7 as p->0+."
print(json.dumps(out, indent=1))
