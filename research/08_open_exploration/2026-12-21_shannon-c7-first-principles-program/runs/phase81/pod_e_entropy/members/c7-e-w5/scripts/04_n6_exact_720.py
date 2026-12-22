import sys, json, itertools, time
from decimal import Decimal, getcontext
sys.path.insert(0, 'scripts')
import numpy as np, audit_lib as al, p81_lib as p81
r6,_ = al.rref_mod7(p81.K6_BEST)
D6 = al.build_D_mitm(r6, split_left=3)
assert len(D6) == 11
# float screen all 720 and exact Decimal100 for all 720 (D6 is tiny)
getcontext().prec = 100
t0=time.time()
rows=[]
for p in itertools.permutations(range(6)):
    f = al.trie_float(D6, order=list(p))
    d = al.trie_decimal(D6, order=list(p), prec=100)
    rows.append({'order': list(p), 'R_phi_float': f['R_phi'], 'R2_float': f['R2'],
                 'R_J_float': f['R_J'],
                 'R_phi': al.dec_to_str(d['R_phi']), 'R2': al.dec_to_str(d['R2']),
                 'R_J': al.dec_to_str(d['R_J']), 'R_full': al.dec_to_str(d['R_full'])})
ident = [r for r in rows if r['order'] == list(range(6))][0]
getcontext().prec = 140
idv = Decimal(ident['R_phi'])
tol = Decimal('1e-80')
ties = [r for r in rows if abs(Decimal(r['R_phi']) - idv) <= tol]
lower = [r for r in rows if Decimal(r['R_phi']) < idv - tol]
worse = [r for r in rows if Decimal(r['R_phi']) > idv + tol]
def key(r): return Decimal(r['R_phi'])
worse_sorted = sorted(worse, key=key)
out = {
 'n6_D': int(len(D6)), 'n_orders': len(rows), 'wall_seconds': round(time.time()-t0,2),
 'identity_R_phi_decimal100': ident['R_phi'],
 'identity_R2_decimal100': ident['R2'], 'identity_R_J_decimal100': ident['R_J'],
 'identity_R_full_decimal100': ident['R_full'],
 'n_exact_ties': len(ties), 'n_strictly_lower': len(lower), 'n_worse': len(worse),
 'tie_orders': [r['order'] for r in ties],
 'lower_orders': [r for r in lower[:10]],
 'next_distinct_worse': worse_sorted[0] if worse_sorted else None,
 'min_R_phi': min(rows, key=key)['R_phi'],
 'max_R_phi': max(rows, key=key)['R_phi'],
 'all_rows': rows,
}
with open('outputs/ptc_phase81_n6_exact_720.json','w') as f:
    json.dump(out, f, indent=1)
print('n6 720 orders: ties', len(ties), 'lower', len(lower), 'worse', len(worse))
print('identity exact Rphi', ident['R_phi'])
print('min Rphi', out['min_R_phi'])
print('next worse', worse_sorted[0]['R_phi'] if worse_sorted else None, worse_sorted[0]['order'] if worse_sorted else None)
print('wall', out['wall_seconds'])
