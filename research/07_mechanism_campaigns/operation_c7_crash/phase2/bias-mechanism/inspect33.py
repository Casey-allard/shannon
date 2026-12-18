import json, numpy as np, itertools
d=json.load(open('/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c7_d3_chiral_best.json'))
print(type(d), list(d)[:10] if isinstance(d,dict) else len(d))
print(str(d)[:500])