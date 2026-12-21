#!/usr/bin/env python3
"""package_witness.py -- evidence packager / auditor for C7⊠² POVM witnesses.

Matches the shared Pod-6 verifier schema (checks/verify_lower_and_quantum.py,
manifest_kind = "povm_code"):

  required keys: manifest_kind, claim_id, claim_type, graph, m, rank,
                 local_dimension, sites, data
  claim_type:    "povm_m11_code" (only accepted for m=11) or "povm_control"
  graph:         "C7 strong C7"  (passes the shared _is_c7_square test)
  rank:          integer == rho dimension == numeric rank (eigs > 1e-9)
  local_dimension: integer >= rank
  sites:         all 49 vertices [[x,y],...] in effect-axis order u = 7*x + y
  data:          {"path":"arrays.npz","sha256":<file bytes sha256>,
                  "rho_key":"rho","effects_key":"effects",
                  "vectors_key":"vectors"}   (vectors optional)

IMPORTANT convention of the shared verifier: the array stored under
`effects_key` is the BETA ensemble: sum_u effects_i^u == rho and
effects_i^u @ effects_j^v == 0 for confusable u~v and i != j.  It is NOT the
A-form (which sums to I).  Optional `vectors` (m,49,r) must satisfy
effects = vectors vectors^H.  Our own verify_povm_witness.py also accepts this
`effects` key (auto-detecting beta vs A-form by comparing the sum to rho/I).

The packager converts any W04 witness form (betas, A/effects-as-A, frames,
exact Fractions / Q(i) / number fields) into the numeric shared format, runs
both verifiers, and writes a self-contained bundle:

    outdir/arrays.npz          rho, effects (=beta), optional vectors
    outdir/manifest.json       Pod-6 schema + W04 receipts
    outdir/exact_witness.json  copy of the exact JSON source (if any)
    outdir/w04_verify.json     our independent verifier report on the source
    outdir/shared_verify.json  shared Pod-6 verifier JSON output (if available)
    outdir/package_report.json audit summary

Usage:
  python -B -W error scripts/package_witness.py --witness PATH --outdir DIR \
      [--claim-id ID] [--claim-type povm_control|povm_m11_code] \
      [--local-dimension N] [--notes TEXT] [--no-shared]
  python -B -W error scripts/package_witness.py --audit MANIFEST [--shared]

All writes go to --outdir (must be inside the agent directory).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import verify_povm_witness as V  # noqa: E402

N7 = 7
NV = 49
SITES = [[i, j] for i in range(N7) for j in range(N7)]


def _find_shared_verifier(start):
    d = os.path.abspath(start)
    for _ in range(16):
        cand = os.path.join(d, "checks", "verify_lower_and_quantum.py")
        if os.path.isfile(cand):
            return cand
        nd = os.path.dirname(d)
        if nd == d:
            break
        d = nd
    return os.path.join(os.path.abspath(start), "checks",
                        "verify_lower_and_quantum.py")


SHARED_VERIFIER = _find_shared_verifier(HERE)
RANK_TOL = 1e-9


def _sha256_bytes(b):
    import hashlib
    return hashlib.sha256(b).hexdigest()


def _sha256_file(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _runs_inside(base, path):
    base = os.path.abspath(base)
    path = os.path.abspath(path)
    return path == base or path.startswith(base + os.sep)


# ---------------------------------------------------------------------------
# exact field element -> approximate complex scalar (for numeric packaging)
# ---------------------------------------------------------------------------
_ZETA7 = complex(math.cos(2 * math.pi / 7), math.sin(2 * math.pi / 7))
_RHO7 = 2 * math.cos(math.pi / 7)


def field_elem_to_complex(field, elem):
    if field.kind == "rational":
        return complex(float(elem), 0.0)
    name = (field.name or "").replace(" ", "").lower()
    if name in ("q(i)", "qi", "gaussian"):
        return complex(float(elem[0]), float(elem[1]))
    if "zeta" in name:
        z = complex(0.0, 0.0)
        pw = complex(1.0, 0.0)
        for c in elem:
            z += float(c) * pw
            pw *= _ZETA7
        return z
    if "sqrt(2)" in name or "sqrt2" in name:
        return complex(float(elem[0]) + float(elem[1]) * math.sqrt(2.0), 0.0)
    if "rho" in name:
        # rho = 2cos(pi/7), minimal polynomial x^3 - x^2 - 2x + 1
        vals = [float(c) for c in elem]
        x = _RHO7
        z = 0.0
        for c in reversed(vals):
            z = z * x + c
        return complex(z, 0.0)
    raise ValueError("cannot evaluate field %r to a complex number" % (field.name,))


def tensor_to_numeric(T, field, r, m):
    arr = np.zeros((m, NV, r, r), dtype=np.complex128)
    for i in range(m):
        for u in range(NV):
            for a in range(r):
                for b in range(r):
                    arr[i, u, a, b] = field_elem_to_complex(field, T[i][u][a][b])
    return arr


# ---------------------------------------------------------------------------
# canonical numeric conversion from any witness file
# ---------------------------------------------------------------------------
def witness_to_arrays(path):
    """Return dict rho, effects (beta ensemble), vectors or None, plus meta."""
    low = path.lower()
    if low.endswith(".npz"):
        model = V.load_npz_witness(path)
        exact = False
    elif low.endswith(".json"):
        model = V.load_witness(path)
        exact = bool(model["exact"])
    else:
        raise ValueError("unsupported witness extension: %s" % path)
    rep = model["representation"]
    m = int(model["m"])
    r = int(model["r"])
    vectors = None
    field = model.get("field") if exact else None

    def conv(Mat):
        if not exact:
            return np.asarray(Mat, dtype=np.complex128)
        arr = np.zeros((r, r), dtype=np.complex128)
        for a in range(r):
            for b in range(r):
                arr[a, b] = field_elem_to_complex(field, Mat[a][b])
        return arr

    if exact:
        rho = conv(model["rho"])
        if rep == "betas":
            effects = np.zeros((m, NV, r, r), dtype=np.complex128)
            for i in range(m):
                for u in range(NV):
                    effects[i, u] = conv(model["betas"][i][u])
        elif rep == "A":
            R, _ = V._herm_sqrt(rho, inverse=False)
            effects = np.zeros((m, NV, r, r), dtype=np.complex128)
            for i in range(m):
                for u in range(NV):
                    effects[i, u] = R @ conv(model["A"][i][u]) @ R
        else:  # frames
            W = model["W"]
            Wf = np.zeros((m, NV, r), dtype=np.complex128)
            for i in range(m):
                for u in range(NV):
                    for a in range(r):
                        Wf[i, u, a] = field_elem_to_complex(field, W[i][u][a])
            vectors = Wf
            effects = np.einsum("iua,iub->iuab", Wf, Wf.conj())
            rho = effects[0].sum(axis=0)
        if rep == "frames":
            rho = np.einsum("iua,iub->iuab", vectors, vectors.conj())[0].sum(axis=0)
    else:
        rho = np.asarray(model["rho"], dtype=np.complex128)
        if rep == "betas":
            effects = np.asarray(model["betas"], dtype=np.complex128)
        elif rep == "A":
            R, _ = V._herm_sqrt(rho, inverse=False)
            A = np.asarray(model["A"], dtype=np.complex128)
            effects = np.einsum("ab,iubc,cd->iuad", R, A, R)
        else:
            W = np.asarray(model["W"], dtype=np.complex128)
            vectors = W
            effects = np.einsum("iua,iub->iuab", W, W.conj())
            rho = effects[0].sum(axis=0)
    return {
        "rho": np.asarray(rho, dtype=np.complex128),
        "effects": np.asarray(effects, dtype=np.complex128),
        "vectors": vectors,
        "source_representation": rep,
        "exact": exact,
        "m": m,
        "r": r,
        "model_meta": model.get("meta", {}),
    }


def _support_compress(rho, effects, vectors):
    """If rho is rank deficient beyond the shared verifier's 1e-9 rank
    threshold, compress to the support so that rho dim == numeric rank."""
    H = 0.5 * (rho + rho.conj().T)
    w, U = np.linalg.eigh(H)
    keep = w > RANK_TOL
    r_eff = int(np.sum(keep))
    info = {"original_r": int(rho.shape[0]), "rank_tolerance": RANK_TOL,
            "eigenvalues": [float(x) for x in w],
            "kept": r_eff, "compressed": bool(r_eff != rho.shape[0])}
    if not info["compressed"]:
        return rho, effects, vectors, info
    Vv = U[:, keep]
    rho2 = Vv.conj().T @ rho @ Vv
    # eff2[i,u] = Vv^H @ effects[i,u] @ Vv
    eff2 = np.einsum("ca,iucd,db->iuab", Vv.conj().T, effects, Vv)
    vec2 = None
    if vectors is not None:
        vec2 = np.einsum("iua,ab->iub", vectors, Vv)
    info["rho_trace_before"] = complex(np.trace(rho))
    info["rho_trace_after"] = complex(np.trace(rho2))
    # restore exact trace 1 if compression dropped tiny weight
    tr = complex(np.trace(rho2))
    if abs(tr - 1.0) > 1e-12:
        scale = 1.0 / tr
        rho2 = rho2 * scale
        eff2 = eff2 * scale
        info["rescaled_by"] = complex(scale)
    return rho2, eff2, vec2, info


def _rank_one_vectors(effects, r):
    """Return (vectors, max_gram_residual) if every effect is (numerically)
    rank one, else (None, None)."""
    m, nv, _, _ = effects.shape
    vec = np.zeros((m, nv, r), dtype=np.complex128)
    worst = 0.0
    for i in range(m):
        for u in range(nv):
            E = 0.5 * (effects[i, u] + effects[i, u].conj().T)
            w, U = np.linalg.eigh(E)
            lam = float(w[-1]) if w.size else 0.0
            if lam <= 0:
                vec[i, u] = 0.0
                worst = max(worst, float(np.max(np.abs(E))))
                continue
            if float(w[-2]) > 1e-12 * max(lam, 1.0) if r > 1 else False:
                return None, None
            v = U[:, -1] * math.sqrt(lam)
            vec[i, u] = v
            rec = np.outer(v, v.conj())
            worst = max(worst, float(np.max(np.abs(rec - E))))
    if worst > 5e-13:
        return None, worst
    return vec, worst


def _array_bytes(arr):
    return np.ascontiguousarray(arr).tobytes()


def _write_npz(outdir, rho, effects, vectors):
    path = os.path.join(outdir, "arrays.npz")
    arrays = {"rho": rho, "effects": effects}
    if vectors is not None:
        arrays["vectors"] = vectors
    # save real arrays as float64 when imaginary parts vanish
    save = {}
    for k, a in arrays.items():
        a = np.asarray(a, dtype=np.complex128)
        if np.max(np.abs(a.imag)) <= 1e-15:
            save[k] = np.ascontiguousarray(a.real.astype(np.float64))
        else:
            save[k] = np.ascontiguousarray(a)
    np.savez(path, **save)
    receipts = []
    for k, a in save.items():
        receipts.append({"key": k, "shape": list(a.shape), "dtype": str(a.dtype),
                         "nbytes": int(a.nbytes), "sha256": _sha256_bytes(a.tobytes())})
    return path, receipts


def _run_shared(manifest_path, out_json):
    if not os.path.isfile(SHARED_VERIFIER):
        return {"available": False, "reason": "shared verifier not found",
                "expected_path": SHARED_VERIFIER}
    cmd = [sys.executable, "-B", "-W", "error", SHARED_VERIFIER,
           "--manifest", manifest_path, "--json-out", out_json]
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    p = subprocess.run(cmd, env=env, capture_output=True, text=True)
    res = {"available": True, "command": cmd, "exit_code": p.returncode,
           "stdout_tail": p.stdout[-4000:], "stderr_tail": p.stderr[-2000:],
           "json_out": out_json,
           "json_out_exists": os.path.isfile(out_json)}
    if os.path.isfile(out_json):
        with open(out_json, "r", encoding="utf-8") as fh:
            res["report"] = json.load(fh)
    return res


def package(witness, outdir, claim_id=None, claim_type=None,
            local_dimension=None, notes="", no_shared=False, no_vectors=False):
    witness = os.path.abspath(witness)
    outdir = os.path.abspath(outdir)
    if not _runs_inside(AGENT, outdir):
        raise ValueError("outdir must be inside the W04 agent directory: %s" % AGENT)
    os.makedirs(outdir, exist_ok=True)
    arrs = witness_to_arrays(witness)
    rho, effects, vectors = arrs["rho"], arrs["effects"], arrs["vectors"]
    rho, effects, vectors, comp_info = _support_compress(rho, effects, vectors)
    m = int(effects.shape[0])
    r = int(effects.shape[2])
    if rho.shape != (r, r) or effects.shape != (m, NV, r, r):
        raise ValueError("internal shape error after compression")
    # optional vectors
    gram_res = None
    if vectors is None and not no_vectors:
        vectors, gram_res = _rank_one_vectors(effects, r)
    elif vectors is not None:
        rec = np.einsum("iua,iub->iuab", vectors, vectors.conj())
        gram_res = float(np.max(np.abs(rec - effects)))
        if gram_res > 1e-11:
            # vectors inconsistent after optional compression? recompute
            vectors, gram_res = _rank_one_vectors(effects, r)
    if no_vectors:
        vectors = None
    npz_path, receipts = _write_npz(outdir, rho, effects, vectors)
    sha = _sha256_file(npz_path)
    if claim_id is None:
        base = os.path.basename(witness)
        claim_id = "w04-" + os.path.splitext(base)[0]
    if claim_type is None:
        claim_type = "povm_m11_code" if m == 11 else "povm_control"
    if claim_type not in ("povm_m11_code", "povm_control"):
        raise ValueError("claim_type must be povm_m11_code or povm_control")
    if local_dimension is None:
        local_dimension = r
    data = {"path": "arrays.npz", "sha256": sha,
            "rho_key": "rho", "effects_key": "effects"}
    if vectors is not None:
        data["vectors_key"] = "vectors"
    # numeric residual summary from our own verifier (on the packaged npz)
    rep = V.verify_file(npz_path, tol=1e-9)
    rres = rep["result"]
    res_summary = {
        "w04_verdict": rep["verdict"],
        "w04_checks": rres.get("checks"),
        "rho_min_eigenvalue": rres.get("details", {}).get("eigenvalues", {}).get("rho_min_eig"),
        "effects_min_eigenvalue": rres.get("details", {}).get("eigenvalues", {}).get("beta_min_eig"),
        "trace": rres.get("details", {}).get("trace"),
        "sum_residual": rres.get("details", {}).get("sum_u_beta_minus_rho"),
        "cross_residual": rres.get("details", {}).get("cross_message_zero_product"),
        "gram_residual_max_abs": gram_res,
    }
    manifest = {
        "manifest_kind": "povm_code",
        "claim_id": claim_id,
        "claim_type": claim_type,
        "graph": "C7 strong C7",
        "m": m,
        "rank": r,
        "local_dimension": int(local_dimension),
        "sites": SITES,
        "data": data,
        "witness_id": claim_id,
        "generator": "W04 lq-p4l-w04 package_witness.py v1.0",
        "arrays": receipts,
        "notes": notes,
        "source": {"path": witness, "sha256": _sha256_file(witness),
                   "exact": bool(arrs["exact"]),
                   "representation": arrs["source_representation"]},
        "w04": {"compression": comp_info,
                "residual_summary": res_summary,
                "array_receipts": rep["input"]["receipt"]},
    }
    manifest_path = os.path.join(outdir, "manifest.json")
    with open(manifest_path, "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2)
    # copy exact source JSON if applicable
    exact_copy = None
    if witness.lower().endswith(".json"):
        exact_copy = os.path.join(outdir, "exact_witness.json")
        shutil.copyfile(witness, exact_copy)
    with open(os.path.join(outdir, "w04_verify.json"), "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=2)
    shared = None
    if not no_shared:
        shared = _run_shared(manifest_path, os.path.join(outdir, "shared_verify.json"))
    report = {
        "outdir": outdir,
        "manifest": manifest_path,
        "arrays_npz": npz_path,
        "arrays_sha256": sha,
        "m": m, "rank": r, "claim_type": claim_type,
        "compression": comp_info,
        "gram_residual_max_abs": gram_res,
        "w04_verdict": rep["verdict"],
        "exact_copy": exact_copy,
        "shared": shared,
    }
    with open(os.path.join(outdir, "package_report.json"), "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
    return report


def audit(manifest_path, shared=True):
    manifest_path = os.path.abspath(manifest_path)
    base = os.path.dirname(manifest_path)
    with open(manifest_path, "r", encoding="utf-8") as fh:
        man = json.load(fh)
    out = {"manifest": manifest_path, "checks": {}, "problems": []}

    def chk(name, ok, detail=None):
        out["checks"][name] = bool(ok)
        if not ok:
            out["problems"].append({"check": name, "detail": detail})

    required = ["manifest_kind", "claim_id", "claim_type", "graph", "m",
                "rank", "local_dimension", "sites", "data"]
    for k in required:
        chk("required." + k, k in man)
    chk("manifest_kind", man.get("manifest_kind") == "povm_code", man.get("manifest_kind"))
    chk("claim_type", man.get("claim_type") in ("povm_m11_code", "povm_control"),
        man.get("claim_type"))
    sites = man.get("sites")
    sites_ok = (isinstance(sites, list) and len(sites) == 49 and
                all(isinstance(x, list) and len(x) == 2 and
                    all(isinstance(v, int) and not isinstance(v, bool) and 0 <= v <= 6
                        for v in x) for x in sites) and
                len({tuple(x) for x in sites}) == 49)
    chk("sites_49", sites_ok)
    chk("sites_effect_axis_order", sites_ok and
        [tuple(x) for x in sites] == [tuple(s) for s in SITES])
    data = man.get("data") or {}
    chk("data.path", isinstance(data.get("path"), str) and bool(data.get("path")))
    chk("data.keys", data.get("rho_key", "rho") == "rho" and
        data.get("effects_key", "effects") == "effects",
        {"rho_key": data.get("rho_key"), "effects_key": data.get("effects_key")})
    target = data.get("path") if isinstance(data.get("path"), str) else ""
    target = os.path.abspath(os.path.join(base, target)) if not os.path.isabs(target) else target
    chk("data.exists", os.path.isfile(target), target)
    if os.path.isfile(target):
        actual = _sha256_file(target)
        chk("data.sha256", actual == data.get("sha256"),
            {"declared": data.get("sha256"), "actual": actual})
        # array receipts
        arr_ok = True
        if isinstance(man.get("arrays"), list):
            try:
                with np.load(target, allow_pickle=False) as z:
                    names = set(z.files)
                    for rec in man["arrays"]:
                        k = rec.get("key")
                        if k not in names:
                            arr_ok = False
                            continue
                        a = np.asarray(z[k])
                        if list(a.shape) != list(rec.get("shape", [])):
                            arr_ok = False
                        if str(a.dtype) != rec.get("dtype"):
                            arr_ok = False
                        if _sha256_bytes(np.ascontiguousarray(a).tobytes()) != rec.get("sha256"):
                            arr_ok = False
                chk("arrays.receipts", arr_ok)
            except Exception as exc:
                chk("arrays.receipts", False, str(exc))
        # our own verifier
        rep = V.verify_file(target, tol=1e-9)
        out["w04_verdict"] = rep["verdict"]
        out["w04_checks"] = rep["result"]["checks"]
        chk("w04_verifier_pass", rep["verdict"] == "PASS_NUMERIC",
            rep["verdict"])
        chk("m_matches_arrays", rep["result"]["m"] == man.get("m"),
            {"manifest": man.get("m"), "arrays": rep["result"]["m"]})
        chk("rank_matches_arrays", rep["result"]["r"] == man.get("rank"),
            {"manifest": man.get("rank"), "arrays": rep["result"]["r"]})
        # optional vectors key presence
        if "vectors_key" in data:
            with np.load(target, allow_pickle=False) as z:
                chk("vectors.present", data["vectors_key"] in z.files)
    # shared verifier
    out["shared"] = None
    if shared:
        sjson = os.path.join(base, "audit_shared_verify.json")
        s = _run_shared(manifest_path, sjson)
        # avoid writing a second copy into the bundle if manifest lives there
        out["shared"] = {"exit_code": s.get("exit_code"), "available": s.get("available"),
                         "stderr_tail": s.get("stderr_tail")}
        rep = s.get("report")
        if isinstance(rep, dict):
            out["shared"]["report"] = rep
            results = rep.get("results") or rep.get("reports") or []
            if isinstance(results, list) and results:
                r0 = results[0]
                out["shared"]["manifest_ok"] = r0.get("ok")
                out["shared"]["manifest_status"] = r0.get("status")
                out["shared"]["manifest_accepted"] = r0.get("accepted")
                out["shared"]["failed_checks"] = [c["name"] for c in r0.get("checks", [])
                                                  if not c.get("ok")]
                chk("shared.ok", bool(r0.get("ok")), r0.get("status"))
            else:
                # maybe report is keyed by manifest path
                out["shared"]["raw_keys"] = list(rep.keys())[:20]
    out["ok"] = all(out["checks"].values()) if not (shared and out.get("shared", {}).get("report")) else (
        all(v for k, v in out["checks"].items()) and bool(out.get("shared", {}).get("manifest_ok", True)))
    # note: audit cannot certify absence of shared verifier; caller sees shared.available
    out["architecture_note"] = (
        "manifest data.effects is the BETA ensemble (sum=rho), matching the "
        "shared Pod-6 verifier; rank must equal dim(rho) and numeric rank; "
        "local_dimension may exceed rank.")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", default=None,
                    help="source witness (.npz or .json, numeric or exact)")
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--claim-id", default=None)
    ap.add_argument("--claim-type", default=None,
                    choices=["povm_control", "povm_m11_code"])
    ap.add_argument("--local-dimension", type=int, default=None)
    ap.add_argument("--notes", default="")
    ap.add_argument("--no-shared", action="store_true")
    ap.add_argument("--no-vectors", action="store_true")
    ap.add_argument("--audit", default=None, help="audit a manifest.json")
    ap.add_argument("--shared", action="store_true", default=True,
                    help="also invoke the shared Pod-6 verifier")
    ap.add_argument("--no-audit-shared", dest="shared", action="store_false")
    ap.add_argument("--json", default=None)
    args = ap.parse_args(argv)
    if args.audit:
        res = audit(args.audit, shared=args.shared)
        if args.json:
            with open(args.json, "w", encoding="utf-8") as fh:
                json.dump(res, fh, indent=2)
        print(json.dumps(res, indent=2)[:12000])
        return 0 if res.get("ok") else 1
    if not args.witness or not args.outdir:
        ap.error("--witness and --outdir are required (or --audit MANIFEST)")
    res = package(args.witness, args.outdir, claim_id=args.claim_id,
                  claim_type=args.claim_type,
                  local_dimension=args.local_dimension, notes=args.notes,
                  no_shared=args.no_shared, no_vectors=args.no_vectors)
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(res, fh, indent=2)
    sh = res.get("shared") or {}
    rep = sh.get("report")
    summary = {k: res[k] for k in ("outdir", "manifest", "arrays_npz", "m", "rank",
                                   "claim_type", "w04_verdict",
                                   "gram_residual_max_abs")}
    summary["shared_exit_code"] = sh.get("exit_code")
    if isinstance(rep, dict):
        summary["shared_report_keys"] = list(rep.keys())
        summary["shared_results"] = rep.get("results") or rep.get("reports") or rep
    print(json.dumps(summary, indent=2)[:12000])
    return 0 if res["w04_verdict"] == "PASS_NUMERIC" else 1


if __name__ == "__main__":
    sys.exit(main())
