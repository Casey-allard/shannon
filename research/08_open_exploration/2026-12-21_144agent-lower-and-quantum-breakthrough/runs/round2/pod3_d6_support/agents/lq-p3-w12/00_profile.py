import sys,time,json,pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent))
import z7d6 as Z
import numpy as np
w,pts=Z.load_base()
t=time.time()
print('M',len(pts),'d',w['d'],'id',w.get('witness_id'),'sha?',flush=True)
ok,rep=Z.verify_independent(pts)
print('verify base',ok,rep,'time',time.time()-t,flush=True)
# build signatures
t=time.time()
sig=[0]*Z.N
seed_index={Z.encode(p):i for i,p in enumerate(pts)}
for i,p in enumerate(pts):
    bit=1<<i
    for off in Z.OFFSETS:
        q=tuple((p[k]+off[k])%7 for k in range(Z.D))
        sig[Z.encode(q)]|=bit
print('sig built',time.time()-t,flush=True)
zero=sum(1 for x in sig if x==0)
print('outside vertices with zero blockers:',zero)
# blocker histogram outside
from collections import Counter
hist=Counter(x.bit_count() for x in sig if x.bit_count()>1)
print('blocker count hist outside',sorted(hist.items())[:20])
# per coordinate symbol counts
for c in range(Z.D):
    cnt=[sum(1 for p in pts if p[c]==b) for b in range(7)]
    print('coord',c,cnt)
# save sig? not needed
out={"M":len(pts),"d":w["d"],"base_witness_id":w.get("witness_id"),"verify":rep,"zero_blocker_outside":zero,"blocker_hist":dict(sorted(hist.items()))}
pathlib.Path(__file__).with_name('profile.json').write_text(json.dumps(out,indent=2)+"\n")
