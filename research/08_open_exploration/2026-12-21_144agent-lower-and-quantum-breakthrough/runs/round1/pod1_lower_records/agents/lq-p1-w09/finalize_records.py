"""Finalize the verified d6 intermediate records found by LNS.

Independently exact-verifies output/lns_s13_M1120.txt (M=1120) and the M=1119
files by three integer-only methods:
  (i)  exact big-integer bitmask closed-neighbourhood test (common.verify_bitmask),
  (ii) direct cyclic-coordinate/Chebyshev pair test (common.verify_direct),
  (iii) numpy pairwise cyclic-L_inf distance matrix (min over pairs >= 2).
Writes witness_d6_M1120.json / witness_d6_M1119.json (WITNESS_FORMAT.md),
their .sha256 companion files, and captured output verify_records.{txt,json}.
"""
import hashlib, json, os, time
from decimal import Decimal, getcontext
import numpy as np
import common

BASE = Decimal("3.2588407547461085")

def raw_sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def third_method_pairwise(pts):
    """Independent numpy integer pairwise cyclic-L_inf verification."""
    P = np.asarray(pts, dtype=np.int64)
    n, d = P.shape
    mind = 99
    conflicts = 0
    for i in range(n):
        diff = np.abs(P[i + 1:] - P[i])
        cyc = np.minimum(diff, 7 - diff)
        cheb = cyc.max(axis=1)
        if len(cheb):
            mind = min(mind, int(cheb.min()))
            conflicts += int((cheb <= 1).sum())
    return {"method": "numpy_pairwise_cyclic_linf", "pairs": n * (n - 1) // 2,
            "min_cyclic_linf_distance": mind, "conflicts": conflicts, "ok": conflicts == 0}

def main():
    t0 = time.time()
    specs = [
        ("output/lns_s13_M1120.txt", 1120, "lq-p1-w09-d6-M1120-lns-v1", "witness_d6_M1120.json",
         "M=1120 intermediate d6 record found by randomised LNS (seed 1118, seed13, iter 30645, band/ball moves)."),
        ("output/lns_s12_M1119.txt", 1119, "lq-p1-w09-d6-M1119-lns-v1", "witness_d6_M1119.json",
         "M=1119 intermediate d6 record found by randomised LNS (seed 1118, seed12, iter 22941)."),
    ]
    report = {"verified_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "baseline": str(BASE),
              "records": []}
    txt_lines = []
    for relpath, claimed, wid, wfname, notes in specs:
        path = os.path.join(common.ROOT, relpath)
        pts = np.loadtxt(path, dtype=np.int64)
        assert pts.shape == (claimed, 6), pts.shape
        ptsl = pts.tolist()
        v = common.verify_two_methods(ptsl, 6)
        assert v["both_ok"], v
        third = third_method_pairwise(ptsl)
        assert third["ok"] and third["conflicts"] == 0
        assert third["min_cyclic_linf_distance"] >= 2
        # exact rational comparison M^(1/d) vs certified baseline
        getcontext().prec = 70
        root = Decimal(claimed) ** (Decimal(1) / Decimal(6))
        beats = Decimal(claimed) > BASE ** 6
        rec = {"source_file": relpath, "source_file_sha256": raw_sha(path),
               "claimed_M": claimed, "d": 6,
               "canonical_points_sha256": v["sha256"],
               "method_i_bitmask": v["method_bitmask"],
               "method_ii_direct": v["method_direct"],
               "method_iii_numpy_pairwise": third,
               "both_ok": v["both_ok"],
               "rate_M_pow_1_over_6": str(root)[:40],
               "baseline_pow_6": str(BASE ** 6)[:40],
               "beats_certified_baseline": bool(beats),
               "witness_json": wfname}
        report["records"].append(rec)
        # write witness JSON
        obj, wpath, v2 = common.write_witness(
            ptsl, 6, wid, "LNS (randomised large-neighbourhood search with greedy refill; seed 1118; see output/lns_s*.txt)",
            notes, fname=wfname,
            extra_source={"lns_log": "output/lns_s13.txt" if claimed == 1120 else "output/lns_s12.txt",
                          "raw_coordinates": relpath,
                          "raw_coordinates_sha256": raw_sha(path),
                          "method_iii": third})
        obj["source"]["method"] = "LNS"
        obj["beats_certified_baseline"] = bool(beats)
        obj["certified_baseline"] = str(BASE)
        obj["status_label"] = "intermediate integer record; NOT beating certified baseline (needs M>=1198)" if not beats else "beats certified baseline"
        with open(wpath, "w") as f:
            json.dump(obj, f, indent=1)
        # .sha256 companion = sha256 of the witness json file
        wsha = raw_sha(wpath)
        with open(wpath + ".sha256", "w") as f:
            f.write(f"{wsha}  {os.path.basename(wpath)}\n")
        rec["witness_json_sha256"] = wsha
        txt_lines.append(f"=== {relpath}  claimed_M={claimed}  d=6")
        txt_lines.append(f"raw file sha256: {rec['source_file_sha256']}")
        txt_lines.append(f"canonical points sha256: {v['sha256']}")
        txt_lines.append(f"method (i) big-integer bitmask: ok={v['method_bitmask']['ok']} conflicts={v['method_bitmask']['conflicts']} M={v['method_bitmask']['M']}")
        txt_lines.append(f"method (ii) direct cyclic/Chebyshev: ok={v['method_direct']['ok']} conflicts={v['method_direct']['conflicts']} M={v['method_direct']['M']}")
        txt_lines.append(f"method (iii) numpy pairwise cyclic L_inf: ok={third['ok']} conflicts={third['conflicts']} pairs={third['pairs']} min_distance={third['min_cyclic_linf_distance']}")
        txt_lines.append(f"M^(1/6) = {str(root)[:40]}")
        txt_lines.append(f"beats 3.2588407547461085? {beats}  (requires M >= 1198)")
        txt_lines.append(f"witness JSON: {wpath}  sha256: {wsha}")
        txt_lines.append("")
    report["elapsed_sec"] = round(time.time() - t0, 2)
    with open(os.path.join(common.ROOT, "output", "verify_records.json"), "w") as f:
        json.dump(report, f, indent=1)
    with open(os.path.join(common.ROOT, "output", "verify_records.txt"), "w") as f:
        f.write("\n".join(txt_lines) + "\n")
    print("\n".join(txt_lines))
    print("elapsed", report["elapsed_sec"])

if __name__ == "__main__":
    main()
