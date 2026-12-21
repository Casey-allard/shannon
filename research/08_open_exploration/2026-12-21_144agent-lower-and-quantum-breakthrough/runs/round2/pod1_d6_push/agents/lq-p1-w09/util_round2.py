"""Helpers to save a verified d6 improvement immediately (raw txt, WITNESS_FORMAT
JSON, .sha256 sidecar, shared Pod-6 verifier log)."""
import hashlib, json, os, subprocess, sys, time
import numpy as np
import common

CAMPAIGN = os.path.normpath(os.path.join(common.ROOT, "..", "..", "..", "..", ".."))
CHECKS = os.path.join(CAMPAIGN, "checks", "verify_lower_and_quantum.py")
PY_BIN = "/opt/homebrew/opt/python@3.15/bin/python3"
ENV = dict(os.environ)
ENV.update({"CUDA_VISIBLE_DEVICES": "", "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1"})

def raw_sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def save_candidate(points, tag, method, notes, run_shared=True, write_json=True):
    """Verify with two exact methods, write raw coords + witness JSON + sha256,
    and invoke the shared Pod-6 verifier.  Returns metadata dict."""
    pts = [[int(c) for c in p] for p in points]
    d = 6
    M = len(pts)
    v = common.verify_two_methods(pts, d)
    assert v["both_ok"], v
    outdir = os.path.join(common.ROOT, "output", "candidates")
    os.makedirs(outdir, exist_ok=True)
    raw = os.path.join(outdir, f"d6_M{M}_{tag}.txt")
    arr = np.array(pts, dtype=np.int64)
    arr = arr[np.lexsort(arr.T[::-1])]  # deterministic sorted rows
    tmp = raw + f".tmp{os.getpid()}"
    np.savetxt(tmp, arr, fmt="%d")
    os.replace(tmp, raw)   # atomic: other workers never see a partial candidate
    meta = {"tag": tag, "M": M, "raw": raw, "raw_sha256": raw_sha(raw),
            "canonical_points_sha256": v["sha256"], "method": method, "time": time.strftime("%Y-%m-%dT%H:%M:%S%z")}
    if write_json:
        wf = f"witness_d6_M{M}_{tag}.json"
        obj, wpath, v2 = common.write_witness(pts, d, f"lq-p1-w09-d6-M{M}-{tag}", method, notes, fname=wf)
        with open(wpath, "w") as f:
            json.dump(obj, f, indent=1)
        wsha = raw_sha(wpath)
        with open(wpath + ".sha256", "w") as f:
            f.write(f"{wsha}  {os.path.basename(wpath)}\n")
        meta["witness_json"] = wpath
        meta["witness_json_sha256"] = wsha
        if run_shared and os.path.exists(CHECKS):
            rep = os.path.join(common.ROOT, "output", f"verify_shared_{tag}_M{M}.json")
            log = os.path.join(common.ROOT, "output", f"verify_shared_{tag}_M{M}.txt")
            with open(log, "w") as lf:
                r = subprocess.run([PY_BIN, "-B", "-W", "error", CHECKS, "--witness", wpath,
                                    "--json-out", rep], env=ENV, stdout=lf, stderr=subprocess.STDOUT)
            meta["shared_returncode"] = r.returncode
            ok = False
            try:
                with open(rep) as f:
                    ok = bool(json.load(f).get("ok"))
            except Exception as e:
                meta["shared_error"] = str(e)
            meta["shared_ok"] = ok
            with open(os.path.join(common.ROOT, "output", "improvements.jsonl"), "a") as f:
                f.write(json.dumps(meta) + "\n")
    return meta
