import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from d5_tools import *

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'outputs')

def load_records():
    # collect unique 367 codes from scan_known results + saved npy files
    codes = []
    seen = set()
    with open(os.path.join(OUT, 'scan_known_d5_367.json')) as f:
        scan = json.load(f)
    for rec in scan:
        # load first valid source
        pts = None
        for src in rec['sources']:
            try:
                q = load_points(src)
                if len(q) == 367 and check_independent(q)[0]:
                    pts = q; break
            except Exception:
                pass
        if pts is None: continue
        key = tuple(sorted(pts))
        if key in seen: continue
        seen.add(key)
        codes.append((rec['canonical_sha16'], rec['t'], pts))
    # also explicit saved library files from prior round2 pod2 (already in scan but ensure)
    return codes

def main():
    rng = np.random.default_rng(20261222)
    codes = load_records()
    print("unique known codes", len(codes), flush=True)
    results = []
    for sha16, t_total, pts in codes:
        t0=time.time()
        cen = census(pts)
        ev = GadgetEvaluator(pts)
        pairs = cen['pairs']
        # restrict pairs to R in pts etc already
        state, res = ev.best_compatible_subset(pairs, tries=250, rng=rng)
        rec = {"sha16": sha16, "census_t": cen['t'],
               "distinct_centres": cen['distinct_centres'],
               "best_compatible_t": res.get('t'),
               "profile": res.get('profile'),
               "M10_symmetric": res.get('M10_symmetric'),
               "s": res.get('s'), "o": res.get('o'), "h": res.get('h'), "v": res.get('v'),
               "shift": res.get('shift'), "Z_size": res.get('Z_size'),
               "elapsed_s": round(time.time()-t0,1)}
        results.append(rec)
        print(f"sha16={sha16} census_t={cen['t']} best_compat_t={res.get('t')} profile={res.get('profile')} M10={res.get('M10_symmetric')} time={rec['elapsed_s']}", flush=True)
        # save points for high-t codes
        np.save(os.path.join(OUT, f'eval_code_{sha16}.npy'), np.array(sorted(pts), dtype=np.int64))
    with open(os.path.join(OUT, 'eval_known_gadgets.json'), 'w') as f:
        json.dump(results, f, indent=1)
    best = max(results, key=lambda r: (r['M10_symmetric'] or 0))
    print("BEST", best)

if __name__ == '__main__':
    main()
