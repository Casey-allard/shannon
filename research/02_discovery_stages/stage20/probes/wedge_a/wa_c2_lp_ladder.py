"""Information ladder: how much of a 16-slice must be fixed before the Case-III LP drops below 112?
Fix I on {x0 = 0, x1 in J} (J = {0}, {0,1}, ..., full slice) using 16-slices from the 108 seed,
with zeros on the rest of those planes."""
import sys, os, json, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wa_c2_lp import lp_certificate, vid

SEEDS = '/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds'
HERE = os.path.dirname(os.path.abspath(__file__))
P = [tuple(map(int, l.split())) for l in open(os.path.join(SEEDS, 'seed_d4_108.txt')) if l.strip()]
out = []
for t in (0, 2, 5):
    S = [p[1:] for p in P if p[0] == t]  # 16-slice of axis 0
    for k in range(1, 8):
        J = list(range(k))
        ones = [vid((0,) + q) for q in S if q[0] in J]
        zeros = [vid((0, b, c, d)) for b in J for c in range(7) for d in range(7) if (b, c, d) not in S]
        r = lp_certificate(ones, zeros, want_cert=(k >= 4))
        r.pop('y_support', None)
        r.update(slice=t, planes=k, n_ones=len(ones))
        out.append(r)
        print(t, k, len(ones), r.get('lp'), r.get('cert_bound'), flush=True)
json.dump(out, open(os.path.join(HERE, 'out', 'c2_lp_ladder.json'), 'w'), indent=1)
