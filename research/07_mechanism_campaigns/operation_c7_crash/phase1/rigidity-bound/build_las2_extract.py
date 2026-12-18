#!/usr/bin/env python3
import json, math
OUTDIR='/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound'
AUD='/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase3_audit/audit_b_d1_d6b.py'
src=open(AUD).read()
i=src.index('def solve_las2_sdp_and_whole_cube')
j=src.index('\ndef strong_product_adj')
func=src[i:j]
anchor='    y_opt = np.array(y_var.value, dtype=np.float64)\n'
assert anchor in func
func=func.replace(anchor, anchor + "    np.save(OUTDIR + '/las2_yopt.npy', y_opt)\n    json.dump([[int(x) for x in k] for k in orbit_to_var.keys()], open(OUTDIR + '/las2_orbkeys.json','w'))\n")
block = r'''
    # ---- flat extension defect analysis (inserted by rigidity-bound seat) ----
    states = [()] + [(v,) for v in range(N)] + [(i,j) for i in range(N) for j in range(i+1,N) if non_edge[int(((coords[j]-coords[i]) % q) @ powers)]]
    Ls = len(states)
    assert Ls == 1030, Ls
    oid_states = [get_orbit_id(list(s)) for s in states]
    assert min(oid_states) >= 0
    union_cache = {}
    M2 = np.zeros((Ls, Ls))
    for i in range(Ls):
        for j in range(i, Ls):
            S = tuple(sorted(set(states[i]) | set(states[j])))
            if S in union_cache:
                oid = union_cache[S]
            else:
                oid = get_orbit_id(list(S))
                union_cache[S] = oid
            v = float(y_opt[oid]) if oid >= 0 else 0.0
            M2[i,j] = v; M2[j,i] = v
    M1 = M2[:50,:50].copy()
    np.save(OUTDIR + '/las2_M2.npy', M2)
    e2 = np.linalg.eigvalsh(M2)
    e1 = np.linalg.eigvalsh(M1)
    res['M2_eig_top'] = [float(x) for x in e2[::-1][:40]]
    res['M2_eig_bottom'] = [float(x) for x in e2[:40]]
    res['M1_eig'] = [float(x) for x in e1[::-1]]
    res['M2_rank'] = {str(t): int((e2 > t).sum()) for t in [1e-9,1e-8,1e-7,1e-6,1e-5,1e-4,1e-3]}
    res['M1_rank'] = {str(t): int((e1 > t).sum()) for t in [1e-9,1e-8,1e-7,1e-6,1e-5,1e-4,1e-3]}
    res['union_cache_size'] = len(union_cache)

    return res
'''
assert '\n    return res\n' in func
func=func.replace('\n    return res\n', '\n' + block + '\n', 1)
header = 'import itertools, json, math\nimport numpy as np\nimport cvxpy as cp\nOUTDIR = ' + repr(OUTDIR) + '\n\n'
main = r'''
if __name__ == '__main__':
    out = {}
    for regime in ['unrestricted', 'y2_y3_ge0', 'all_ge0']:
        r = solve_las2_sdp_and_whole_cube(7, 2, regime=regime, check_whole_cube=False)
        out[regime] = {k:v for k,v in r.items() if k not in ('_y_opt',)}
        print(regime, 'val', r['primal_val'], 'M2_rank', r['M2_rank'], 'M1_rank', r['M1_rank'], flush=True)
    json.dump(out, open(OUTDIR + '/flat_defect_las2.json','w'), indent=1)
    print('saved')
'''
open(OUTDIR + '/las2_extract.py','w').write(header + func + '\n\n' + main)
print('built las2_extract.py len', len(header+func+main))