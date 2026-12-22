import sys, json, time
from decimal import Decimal
sys.path.insert(0, 'scripts')
import numpy as np, audit_lib as al, p81_lib as p81
with open('../../../../phase79/pod_s_spectral/w1_n27_n33/outputs/01_n27_n33_build.json') as f:
    j = json.load(f)
K79 = j['factors']['n21_D7721']['K']
r79, piv = al.rref_mod7(K79)
rb, _ = al.rref_mod7(p81.K21_D7721)
D79 = al.build_D_mitm(r79, split_left=10)
Db = al.build_D_mitm(rb, split_left=10)
out = {'K79': K79, 'rref': r79, 'pivots': piv, 'D79': int(len(D79)),
       'digest_equal_brief': al.D_digest_lex(D79) == al.D_digest_lex(Db),
       'weight_hist_equal_brief': al.weight_hist(D79) == al.weight_hist(Db),
       'hitting': al.hitting_brute(r79),
       'float': al.trie_float(D79),
       'brief_float': al.trie_float(Db)}
t = time.time()
d = al.trie_decimal(D79, prec=120)
out['decimal120'] = {k: al.dec_to_str(d[k]) for k in ['R_phi','R2','R_J','R_full','HminusL','Ea','target','C_full','Z']}
out['decimal_wall'] = round(time.time()-t, 2)
out['D79_valid'] = al.D_valid(r79, D79)
with open('outputs/ptc_phase81_sidebar_pod_s_k79_n21_check.json', 'w') as f:
    json.dump(out, f, indent=1, default=str)
print('D79', len(D79), 'hitting bad', out['hitting']['bad_nonzero'], 'float Rphi', out['float']['R_phi'], 'brief', out['brief_float']['R_phi'])
print('D79 Decimal120 Rphi', al.dec_to_str(d['R_phi']))
print('brief Decimal120 Rphi 0.946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413943')
print('wall', out['decimal_wall'])
