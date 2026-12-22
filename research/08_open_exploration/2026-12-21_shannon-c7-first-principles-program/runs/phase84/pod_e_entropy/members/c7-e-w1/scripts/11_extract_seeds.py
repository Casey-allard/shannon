import sys, os, json, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import n18_lib as L
runs = sys.argv[1]
files = []
for p in ['phase69','phase70','phase71','phase72']:
    files += glob.glob(os.path.join(runs,p,'pod_e_entropy','members','**','outputs','*.json'), recursive=True)
files = [f for f in files if not any(x in f for x in ['validation','baseline'])]
seen = {}
def add(obj, src):
    if isinstance(obj, dict):
        K = obj.get('K')
        if isinstance(K, list) and len(K)==6 and all(isinstance(r,list) and len(r)==18 for r in K):
            try: KK = np.array(K,dtype=np.int64)%7
            except Exception: return
            rr = L.rref_mod7(KK)
            if rr is None: return
            R,piv = rr
            key = R.astype(np.uint8).tobytes()
            if key in seen: return
            bad = L.hitting_bad(R)
            rec = L.evaluate(R, use_cache=False, check_hitting=False)
            r = {'K':[[int(x) for x in row] for row in R],'pivots':[int(x) for x in piv],'hit_bad':int(bad),'D':int(rec['D']),'R_phi':float(rec['R_phi']),'R2':float(rec['R2'])}
            if bad==0:
                rec2=L.evaluate(R, use_cache=False, check_hitting=True)
                if rec2 is None: return
                seen[key]=r
        for v in obj.values():
            if isinstance(v,(dict,list)): add(v, src)
    elif isinstance(obj, list):
        for v in obj:
            if isinstance(v,(dict,list)): add(v, src)
for f in files:
    try: d=json.load(open(f))
    except Exception: continue
    add(d, f)
out = sorted(seen.values(), key=lambda r:r['R_phi'])
print('unique valid seeds', len(out))
for r in out[:15]: print(f"{r['R_phi']:.10f} D={r['D']} piv={r['pivots']}")
os.makedirs('outputs/seeds', exist_ok=True)
with open('outputs/seeds/prior_valid_seeds.json','w') as fh: json.dump(out, fh)
