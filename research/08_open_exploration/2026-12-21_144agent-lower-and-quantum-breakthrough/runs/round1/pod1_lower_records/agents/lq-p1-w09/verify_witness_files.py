"""Read witness_d6_M1120.json (and M1119) back from disk and re-run the two
exact verification methods on the embedded integer coordinates."""
import json, os, sys
import common
for fn in sys.argv[1:]:
    with open(os.path.join(common.ROOT, fn)) as f:
        w = json.load(f)
    assert w["kind"] == "discrete_z7"
    pts = [[int(c) for c in p] for p in w["points"]]
    assert len(pts) == w["claimed_M"] and all(len(p) == w["d"] for p in pts)
    v = common.verify_two_methods(pts, w["d"])
    assert v["both_ok"]
    print(f"{fn}: witness_id={w['witness_id']} d={w['d']} claimed_M={w['claimed_M']} "
          f"len(points)={len(pts)} method_i_ok={v['method_bitmask']['ok']} "
          f"method_ii_ok={v['method_direct']['ok']} sha256={v['sha256']}")
