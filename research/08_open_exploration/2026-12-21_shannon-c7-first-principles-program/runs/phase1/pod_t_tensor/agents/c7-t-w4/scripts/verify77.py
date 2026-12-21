"""Exact verification of the 77-support monomial degeneration enumeration."""
import sys; sys.dont_write_bytecode=True
import os,json,itertools
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from lib77 import P, FAMILIES, support, offdiag, mask
OUT=os.path.join(HERE,'..','outputs')
with open(os.path.join(OUT,'enum77_F357.json')) as fh: EN=json.load(fh)
with open(os.path.join(OUT,'hitting77.json')) as fh: HS=json.load(fh)
SUPP=support('F357'); SUPPset=set(SUPP)
Ds=[tuple(sorted(tuple(t) for t in raw)) for raw in EN['feasible_D']]
assert len(Ds)==3864 and len(set(Ds))==3864
# verify each D is a matching in support
for D in Ds:
    assert len(D)==4 and all(t in SUPPset for t in D)
    for i in range(3):
        assert len(set(t[i] for t in D))==4
# verify every orbit of every feasible D appears: build orbits of reps
def orbit(D):
    out=set()
    for c in range(P):
        for s in (1,-1):
            for perm in [(0,1,2),(1,0,2)]:
                out.add(tuple(sorted(tuple((s*t[perm[i]]+c)%P for i in range(3)) for t in D)))
    return out
Dset=set(Ds)
covered=set()
for key,rec in EN['representative_weights'].items():
    D=tuple(sorted(tuple(t) for t in rec['D']))
    orb=orbit(D)
    assert orb<=Dset, "orbit not fully feasible"
    covered|=orb
assert covered==Dset
print('all 3864 D are union of orbits of the',len(EN['representative_weights']),'feasible orbit reps')
# rationalise weights and verify exact certificate conditions
n_ok=0; failed=[]
cert={}
for key,rec in EN['representative_weights'].items():
    D=tuple(sorted(tuple(t) for t in rec['D']))
    W=rec['weights']
    # try integer rounding at increasing denominator then continued fractions
    cands=[]
    for den in [1,2,3,6,12,60,1000]:
        cands.append([[F(round(x*den),den) for x in row] for row in W])
    for scale in [1,2,3,4,6,12]:
        cands.append([[F(x).limit_denominator(1000)*scale for x in row] for row in W])
    ok=None
    for Wq in cands:
        vals={}
        for t in SUPP:
            vals[t]=Wq[0][t[0]]+Wq[1][t[1]]+Wq[2][t[2]]
        m=min(vals.values())
        # require all D at min, all others strictly above
        if all(vals[d]==m for d in D) and all(vals[t]>m for t in SUPP if t not in set(D)):
            ow={}
            for t in SUPP:
                ow[t]=vals[t]-m
                assert ow[t]>=0
            # scale to integer weights if possible
            ok=[[ [x.numerator for x in row], row] for row in []] if False else Wq
            break
    if ok is None:
        failed.append(key)
    else:
        n_ok+=1
        cert[key]={"D":[list(t) for t in D],
                   "weights":[ [str(x) for x in row] for row in ok]}
print('exact rationalised certificates:',n_ok,'failed:',len(failed),failed[:3])
# If some failed, retain float-verified weights with tolerance statement
if failed:
    cert_float={key:EN['representative_weights'][key] for key in failed}
else:
    cert_float={}
# verify hitting set
off=offdiag(SUPP); Z=set(tuple(t) for t in HS['Z_min_hitting']); O=set(tuple(t) for t in HS['O_max_degeneration_free'])
assert len(Z)==36 and len(O)==34 and Z|O==set(off) and not(Z&O)
for D in Ds:
    E=set(t for t in D if not(t[0]==t[1]==t[2]))
    assert E & Z
print('hitting set verified: |Z|=36, |O|=34, every E_D intersects Z')
# mode-permutation maps and family counts
out={"family":"F357","num_feasible_D":3864,"num_orbit_reps":139,
     "num_exact_rational_certificates":n_ok,"failed_rationalisation":failed,
     "diag_count_hist":HS['diag_count_hist'],
     "min_hitting_set_size":36,"max_degeneration_free_offdiag":34,
     "mode_permutation_embeddings":HS['mode_permutation_embeddings'],
     "exact_certificates":cert,
     "float_only_certificates":cert_float}
with open(os.path.join(OUT,'verify77.json'),'w') as fh:
    json.dump(out,fh,indent=1)
print('wrote verify77.json')
