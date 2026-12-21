#!/usr/bin/env python3
"""Read-only scan of same-pod workers w09-w12 output dirs for float/exact
packing candidates; attempt exact snapping and verification.

Writes only in this directory:
  candidate_scan.json            full scan record
  witness_<tag>_d<d>_M<M>.json   exact witness if a snapped config reaches
                                 the campaign threshold for its dimension
  verify_<tag>_d<d>_M<M>*.json   shared-tool + campaign-checker receipts
"""
import hashlib
import json
import os
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENTS = HERE.parent
TOOLS = HERE.parents[1] / "tools"
CAMPAIGN = HERE.parents[4]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(TOOLS))

import numpy as np  # noqa: E402
import pod2_exact  # noqa: E402
import snap  # noqa: E402

TARGET_DIRS = ["lq-p2-w09", "lq-p2-w10", "lq-p2-w11", "lq-p2-w12"]
CHECKER = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def float_minsep(A):
    M = len(A)
    T = 3.5
    best = float("inf")
    for i in range(M - 1):
        diff = np.abs(A[i + 1:] - A[i])
        cyc = np.minimum(diff, T - diff)
        v = float(cyc.max(axis=1).min())
        if v < best:
            best = v
    return best


def extract_arrays(obj, path=""):
    """Yield (path, kind, array_or_rows) for 2D numeric/string tables in JSON."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from extract_arrays(v, f"{path}.{k}")
    elif isinstance(obj, list):
        if obj and all(isinstance(row, (list, tuple)) for row in obj):
            lens = {len(row) for row in obj}
            if len(lens) == 1 and 1 <= next(iter(lens)) <= 16:
                rows = [list(r) for r in obj]
                is_num = all(
                    isinstance(x, (int, float)) and not isinstance(x, bool)
                    for r in rows for x in r)
                is_str = all(isinstance(x, str) for r in rows for x in r)
                if is_num:
                    yield path, "numeric", rows
                    return
                if is_str:
                    yield path, "strings", rows
                    return
        for i, v in enumerate(obj):
            yield from extract_arrays(v, f"{path}[{i}]")


def parse_file(p):
    """Return list of (label, kind, data)."""
    out = []
    ext = p.suffix.lower()
    try:
        if ext == ".npy":
            a = np.load(p, allow_pickle=False)
            if isinstance(a, np.ndarray) and a.ndim == 2 and a.dtype.kind in "fiu":
                out.append(("npy", "numeric", a.tolist()))
        elif ext == ".npz":
            z = np.load(p, allow_pickle=False)
            for k in z.files:
                a = z[k]
                if a.ndim == 2 and a.dtype.kind in "fiu":
                    out.append((f"npz:{k}", "numeric", a.tolist()))
        elif ext == ".json":
            obj = json.loads(p.read_text())
            for jp, kind, rows in extract_arrays(obj):
                out.append((f"json{jp}", kind, rows))
        elif ext in (".csv", ".dat", ".txt"):
            try:
                a = np.loadtxt(p, delimiter="," if ext == ".csv" else None)
            except Exception:
                a = None
            if a is not None and getattr(a, "ndim", 0) == 2 and a.dtype.kind in "fiu":
                out.append(("table", "numeric", a.tolist()))
    except Exception as e:  # noqa: BLE001
        return [("parse_error", "error", f"{type(e).__name__}: {e}")]
    return out


def interpretations(A):
    """Return candidate torus interpretations of a numeric (M,d) array."""
    A = np.asarray(A, dtype=np.float64)
    res = []
    res.append(("wrap_mod_T", np.mod(A, 3.5)))
    if A.min() >= -1e-6 and A.max() <= 1.0 + 1e-6:
        res.append(("normalized_period1_x3.5", np.mod(A * 3.5, 3.5)))
    if (A.min() >= -1e-9 and A.max() <= 7 + 1e-9
            and np.all(np.abs(A - np.rint(A)) < 1e-9)):
        res.append(("z7_int_halfgrid", np.mod(np.rint(A), 7) / 2.0))
    if A.min() >= -1e-6 and A.max() <= 7 + 1e-6:
        res.append(("normalized_0_7_div2", np.mod(A, 7) / 2.0))
    return res


def emit_record_witness(tag, pts, d, M, src_path, interp, sn, report):
    """Save a verified exact witness + receipts if M meets the threshold."""
    wid = f"pod2-w13-{tag}-d{d}-M{M}-v1"
    w = snap.grid_witness(
        sn["Y"], sn["Q"], d, witness_id=wid,
        method=(f"snapped float candidate {src_path.name} "
                f"[{interp}] with round_points_to_grid(Q={sn['Q']})"),
        notes=(f"Snapped from same-pod read-only candidate {src_path} "
               f"(sha256 {sha256_file(src_path)}); exact Fraction cyclic "
               f"L_inf verification only."),
        source={"pod": "pod2_torus_highd", "agent": "lq-p2-w13",
                "method": f"read-only scan of {src_path.name} + exact snap"})
    wpath = HERE / f"witness_{tag}_d{d}_M{M}.json"
    wpath.write_text(json.dumps(w, indent=1, sort_keys=True) + "\n")
    ver = pod2_exact.verify_witness_file(wpath)
    vpath = HERE / f"verify_{tag}_d{d}_M{M}.json"
    vpath.write_text(json.dumps(snap.to_jsonable(ver), indent=1,
                                sort_keys=True) + "\n")
    report["witness_file"] = wpath.name
    report["verify_file"] = vpath.name
    report["witness_sha256"] = ver["sha256"]
    report["verify_ok"] = ver["ok"]
    report["bound"] = ver["bound"]
    if CHECKER.exists():
        cp = HERE / f"verify_{tag}_d{d}_M{M}_campaign_checks.json"
        cmd = [sys.executable, "-B", "-W", "error", str(CHECKER),
               "--witness", str(wpath), "--json-out", str(cp)]
        env = dict(os.environ)
        env["CUDA_VISIBLE_DEVICES"] = ""
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        r = subprocess.run(cmd, capture_output=True, text=True, env=env,
                           timeout=240)
        (HERE / f"verify_{tag}_d{d}_M{M}_campaign_checks.log").write_text(
            r.stdout + r.stderr)
        report["campaign_checker_exit"] = r.returncode
        if cp.exists():
            rep = json.loads(cp.read_text())
            report["campaign_checker_ok"] = bool(rep.get("ok"))
    return w


def main():
    t0 = time.time()
    report = {"scanned_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
              "target_dirs": TARGET_DIRS, "files": [], "record_witnesses": []}
    seen = set()
    for td in TARGET_DIRS:
        root = AGENTS / td
        if not root.exists():
            continue
        for dirpath, dirnames, filenames in os.walk(root):
            dirnames.sort()
            for fn in sorted(filenames):
                p = Path(dirpath) / fn
                if p.suffix.lower() not in (".npy", ".npz", ".json", ".csv",
                                            ".dat", ".txt"):
                    continue
                if p.name == "submission.json":
                    continue
                if p in seen:
                    continue
                seen.add(p)
                try:
                    st = p.stat()
                except OSError:
                    continue
                rel = str(p.relative_to(AGENTS))
                frec = {"path": rel, "size": st.st_size,
                        "mtime": time.strftime("%Y-%m-%dT%H:%M:%S",
                                               time.localtime(st.st_mtime)),
                        "sha256": sha256_file(p), "candidates": []}
                parsed = parse_file(p)
                for label, kind, data in parsed:
                    if kind == "error":
                        frec["candidates"].append({"label": label,
                                                   "kind": "error",
                                                   "error": str(data)[:200]})
                        continue
                    if kind == "strings":
                        rows = data
                        M, d = len(rows), len(rows[0])
                        try:
                            v = pod2_exact.verify_torus(rows, d)
                        except Exception as e:  # noqa: BLE001
                            v = {"ok": False,
                                 "reason": f"{type(e).__name__}: {e}"}
                        crec = {"label": label, "kind": "strings",
                                "M": M, "d": d, "tool_verify_ok": bool(v.get("ok")),
                                "tool_min_sep": v.get("min_sep"),
                                "tool_reason": str(v.get("reason"))[:160],
                                "meets_threshold": M >= snap.THRESHOLDS.get(d, 10**18)}
                        frec["candidates"].append(crec)
                        if crec["tool_verify_ok"] and crec["meets_threshold"]:
                            # copy verified exact witness with provenance note
                            tag = f"w13-copy-{td}-{p.stem}"[:60]
                            obj = None
                            if p.suffix == ".json":
                                try:
                                    obj = json.loads(p.read_text())
                                except Exception:  # noqa: BLE001
                                    obj = None
                            if isinstance(obj, dict) and obj.get("kind") == "continuous_torus":
                                nw = dict(obj)
                                nw["witness_id"] = f"pod2-w13-reverified-{tag}-v1"
                                nw["source"] = {"pod": "pod2_torus_highd",
                                                "agent": "lq-p2-w13",
                                                "method": f"independent re-verification of read-only same-pod witness {rel}",
                                                "original_agent": obj.get("source", {}).get("agent")}
                                nw["notes"] = ((obj.get("notes") or "") +
                                               f" [re-verified copy from {rel}, sha256 {frec['sha256']}]")
                                wp = HERE / f"witness_{tag}_d{d}_M{M}.json"
                                wp.write_text(json.dumps(nw, indent=1,
                                                         sort_keys=True) + "\n")
                                ver = pod2_exact.verify_witness_file(wp)
                                (HERE / f"verify_{tag}_d{d}_M{M}.json").write_text(
                                    json.dumps(snap.to_jsonable(ver), indent=1,
                                               sort_keys=True) + "\n")
                                report["record_witnesses"].append(
                                    {"source": rel, "witness": wp.name,
                                     "sha256": ver["sha256"], "ok": ver["ok"],
                                     "bound": ver["bound"]})
                        continue
                    # numeric
                    A = np.asarray(data, dtype=np.float64)
                    if A.ndim != 2:
                        continue
                    M, d = A.shape
                    if M < 2 or d < 1 or d > 16:
                        continue
                    for interp, pts in interpretations(A):
                        fm = float_minsep(pts)
                        crec = {"label": label, "kind": "numeric",
                                "interp": interp, "M": M, "d": d,
                                "float_minsep": fm,
                                "meets_threshold": M >= snap.THRESHOLDS.get(d, 10**18)}
                        do_exact = (M <= 1500) or (fm >= 0.95)
                        if do_exact:
                            ex = snap.exact_margin(pts)
                            crec["exact_min_sep"] = str(ex["min_sep"])
                            crec["exact_margin"] = str(ex["min_margin"])
                            crec["exact_ok"] = bool(ex["ok"])
                        # Try snapping every numeric candidate: rounding an
                        # approximately-valid float packing can still land on
                        # an exact valid grid packing of the same M (and Q=2
                        # suffices by the half-grid rounding lemma whenever the
                        # input itself is valid).  Keep attempts bounded.
                        max_it = 8 if M <= 5000 else 3
                        if True:
                            sn = snap.snap_round_to_exact(pts, Q0=2,
                                                          max_iters=max_it)
                            crec["snap_ok"] = sn["ok"]
                            crec["snap_Q"] = sn.get("Q")
                            crec["snap_attempts"] = [
                                {"Q": a["Q"], "ok": a["ok"],
                                 "min_sep": str(a["min_sep"])}
                                for a in sn["attempts"]]
                            if sn["ok"] and crec["meets_threshold"]:
                                tag = f"w13snap-{td}-{p.stem}-{interp}"[:60]
                                emit_record_witness(tag, pts, d, M, p,
                                                    interp, sn, crec)
                                report["record_witnesses"].append(
                                    {"source": rel, "interp": interp,
                                     "witness": crec.get("witness_file"),
                                     "sha256": crec.get("witness_sha256"),
                                     "ok": crec.get("verify_ok"),
                                     "bound": crec.get("bound")})
                        frec["candidates"].append(crec)
                report["files"].append(frec)
    report["elapsed_s"] = round(time.time() - t0, 2)
    out = HERE / "candidate_scan.json"
    out.write_text(json.dumps(snap.to_jsonable(report), indent=1,
                              sort_keys=True) + "\n")
    print("scanned files:", len(report["files"]), "elapsed",
          report["elapsed_s"], "s")
    for frec in report["files"]:
        for c in frec["candidates"]:
            if c.get("kind") == "numeric":
                print(f"  {frec['path']} :: {c['label']} [{c['interp']}] "
                      f"M={c['M']} d={c['d']} float_minsep={c['float_minsep']:.6f} "
                      f"exact_ok={c.get('exact_ok')} snap_ok={c.get('snap_ok')} "
                      f"Q={c.get('snap_Q')}")
            elif c.get("kind") == "strings":
                print(f"  {frec['path']} :: {c['label']} [strings] "
                      f"M={c['M']} d={c['d']} tool_ok={c['tool_verify_ok']} "
                      f"min_sep={c['tool_min_sep']}")
    print("record witnesses:", len(report["record_witnesses"]))
    for rw in report["record_witnesses"]:
        print("  RECORD:", rw)
    return 0


if __name__ == "__main__":
    sys.exit(main())
