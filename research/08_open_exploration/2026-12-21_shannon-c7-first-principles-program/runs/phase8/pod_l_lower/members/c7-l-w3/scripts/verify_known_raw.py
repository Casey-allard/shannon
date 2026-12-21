import importlib.util,json
from pathlib import Path
ROOT=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program')
spec=importlib.util.spec_from_file_location('pa',ROOT/'runs/phase5/pod_l_lower/members/c7-l-w4/scripts/01_phase5_audit.py'); pa=importlib.util.module_from_spec(spec); spec.loader.exec_module(pa)
data=json.load(open(ROOT/'runs/phase7/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json'))
reps=data['reps']; sizes=data['orbit_sizes']; PERMS=pa.PERMS; CLQ=pa.CLQ
raw=set(); persize=[]
for m,s in zip(reps,sizes):
 imgs=set()
 for p in PERMS:
  img=[0]*49
  for i,x in enumerate(m):
   if x: img[p[i]]=x
  imgs.add(tuple(img))
 raw|=imgs; persize.append(len(imgs))
# verify every raw satisfies constraints
def valid(m): return sum(m)==22 and max(m)<=2 and all(sum(m[v] for v in C)<=4 for C in CLQ)
ok=all(valid(m) for m in raw)
out={'known_orbits':len(reps),'declared_orbit_sizes_sum':sum(sizes),'distinct_raw_images':len(raw),'per_orbit_image_counts_match_declared':persize==[int(x) for x in sizes],'all_raw_valid_sum22_clique4':ok,'expected_raw_count':23912,'matches_23912':len(raw)==23912}
json.dump(out,open('outputs/known_raw_verification.json','w'),indent=2); print(out)
