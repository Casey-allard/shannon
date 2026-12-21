import sys, os, json, glob, hashlib, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from d5_tools import *
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration"
PRIOR = os.path.join(ROOT, "2026-12-21_144agent-lower-and-quantum-breakthrough")
CAMP = os.path.join(ROOT, "2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
paths = [
 os.path.join(CAMP, "seeds/d5_M367.txt"),
 os.path.join(PRIOR, "runs/round1/pod3_blowup/agents/lq-p3-w09/witness_d5_M367_canonicalPS.json"),
 os.path.join(CAMP, "runs/round1/pod3_lower_bound/agents/qd-p3-w20/gadget_d5_seed.json"),
 os.path.join(CAMP, "runs/round1/pod3_lower_bound/agents/qd-p3-w20/gadget_d5_canonical.json"),
 os.path.join(PRIOR, "runs/round1/pod2_torus_highd/agents/lq-p2-w15/outputs/witnesses/pod2-w15-product-d5-M367-v1.json"),
]
# add any witness JSON in prior/current round1 with d=5 and claimed_M=367
for base in [os.path.join(PRIOR, "runs/round1"), os.path.join(PRIOR, "runs/round2/pod2_d5_push/agents"),
             os.path.join(CAMP, "runs/round1/pod3_lower_bound/agents")]:
    if not os.path.isdir(base): continue
    for dp, dn, fns in os.walk(base):
        # skip massive dirs if any
        for fn in fns:
            if not fn.endswith('.json'): continue
            fp = os.path.join(dp, fn)
            try:
                if os.path.getsize(fp) > 3000000: continue
                with open(fp) as fh: obj = json.load(fh)
            except Exception:
                continue
            if isinstance(obj, dict) and obj.get('d') == 5 and (obj.get('claimed_M') == 367 or len(obj.get('points', [])) == 367):
                paths.append(fp)
            elif isinstance(obj, dict) and obj.get('dimension') == 5 and len(obj.get('I', [])) == 367:
                paths.append(fp)
seen = {}
results = []
for p in paths:
    if not os.path.exists(p): continue
    try:
        pts = load_points(p)
    except Exception as e:
        continue
    if len(pts) != 367: continue
    # canonical key: sorted tuple
    key = tuple(sorted(pts))
    h = hashlib.sha256(np.array(key, dtype=np.int64).tobytes()).hexdigest()[:16]
    if key in seen:
        seen[key]["sources"].append(p); continue
    ok, pair = check_independent(pts)
    if not ok:
        print("INVALID", p, pair); continue
    cen = census(pts)
    rec = {"canonical_sha16": h, "sources": [p], "t": cen["t"],
           "hist": cen["hist"], "distinct_centres": cen["distinct_centres"],
           "centre_multiplicity": cen["centre_multiplicity"]}
    seen[key] = rec
    results.append((h, rec, pts))
    print(f"t={cen['t']:3d} centres={cen['distinct_centres']:3d} sha16={h} {p}", flush=True)
print("unique codes", len(results))
out = [{"canonical_sha16": h, "t": r["t"], "hist": r["hist"], "sources": r["sources"]} for h, r, pts in results]
outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'outputs')
with open(os.path.join(outdir, 'scan_known_d5_367.json'), 'w') as f:
    json.dump(out, f, indent=1)
# save point sets for any code with t>8 (or all unique)
for h, r, pts in results:
    if r["t"] >= 8:
        np.save(os.path.join(outdir, f'd5_367_{h}_t{r["t"]}.npy'), np.array(sorted(pts), dtype=np.int64))
