import json, time, os, sys
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "tools")))
import pod2_exact as PE
t0 = time.time()
obj = json.load(open("witness_k6_M235298.json"))
v = PE.verify_discrete(obj["points"], 11, methods=("kdtree",))
out = {"elapsed": round(time.time()-t0, 2), "verification": v,
       "bound": PE.check_bound(obj["claimed_M"], 11),
       "sha256": PE.sha256_file("witness_k6_M235298.json")}
json.dump(out, open("verify_witness_kdtree.json", "w"), indent=1)
print(json.dumps(out, indent=1))
