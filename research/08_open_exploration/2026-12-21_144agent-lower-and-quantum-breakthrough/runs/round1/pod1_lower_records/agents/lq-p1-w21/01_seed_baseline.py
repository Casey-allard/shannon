"""Verify the read-only seed records with the two independent exact methods
and report rates / baseline comparisons.  Outputs seed_baseline.json."""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import w21_common as C

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    out = {"agent": "lq-p1-w21", "kind": "seed_baseline_verification", "records": []}
    for d in (4, 5, 6, 7, 8):
        pts, path = C.load_seed(d)
        t0 = time.time()
        res = C.verify(pts, d)
        dt = time.time() - t0
        rec = {
            "d": d,
            "M": len(pts),
            "seed_file": os.path.relpath(path, C._CAMPAIGN_ROOT),
            "seed_sha256": C.sha256_file(path),
            "rate": C.rate_str(len(pts), d),
            "beats_certified_baseline": C.beats_baseline(len(pts), d),
            "verification": res,
            "verify_seconds": round(dt, 2),
        }
        out["records"].append(rec)
        print(f"d={d} M={len(pts)} rate={rec['rate']} ok={res['ok']} "
              f"beats_baseline={rec['beats_certified_baseline']} ({dt:.2f}s)")
        assert res["ok"], f"seed d={d} failed verification!"
    out["cert_baseline"] = str(C.CERT_BASELINE)
    out["thresholds"] = C.THRESHOLDS
    with open(os.path.join(HERE, "seed_baseline.json"), "w") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print("wrote seed_baseline.json")


if __name__ == "__main__":
    main()
