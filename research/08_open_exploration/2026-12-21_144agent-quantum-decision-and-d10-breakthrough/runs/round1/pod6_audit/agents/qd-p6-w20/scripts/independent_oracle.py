#!/usr/bin/env python3
"""Independent exact-rational oracle for the qd-p6-w20 fixture suite.

This file shares no code with checks/verify_rational_farkas.py: it re-derives
the algebra from the schema documented by the verifier (v1.0.0) using
fractions.Fraction and a separately written exact PSD test.  It is used to
double-check that the generated fixture labels (accept / reject) are forced by
the mathematics and the stated manifest protocol, not by the shared verifier's
implementation details.

It is NOT the authoritative verifier; checks/verify_rational_farkas.py is.

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    scripts/independent_oracle.py --expected expected/expected_results.json
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
WORKDIR = HERE.parent
RAT_RE = re.compile(r"^[+-]?[0-9]+(?:/[0-9]+)?$")
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
CLAIM_TYPES = {"exclusion_certificate", "feasibility_certificate", "diagnostic"}
KINDS = {"infeasibility_farkas", "feasibility_primal"}


class Bad(ValueError):
    pass


def as_rat(v, where="rational"):
    if type(v) is int:
        return Fraction(v, 1)
    if type(v) is str and RAT_RE.fullmatch(v):
        if "/" in v:
            p, q = v.split("/", 1)
            qn = int(q)
            if qn <= 0:
                raise Bad(f"{where}: denominator must be positive ({v!r})")
            return Fraction(int(p), qn)
        return Fraction(int(v), 1)
    raise Bad(f"{where}: not an allowed rational ({v!r})")


def as_vec(v, where, length=None):
    if not isinstance(v, list):
        raise Bad(f"{where}: expected list")
    if length is not None and len(v) != length:
        raise Bad(f"{where}: length {len(v)} != {length}")
    return [as_rat(x, f"{where}[{i}]") for i, x in enumerate(v)]


def as_mat(v, where, n, symmetric=True):
    if not isinstance(v, list) or len(v) != n:
        raise Bad(f"{where}: expected {n}x{n}")
    rows = []
    for i, row in enumerate(v):
        if not isinstance(row, list) or len(row) != n:
            raise Bad(f"{where}: bad row {i}")
        rows.append([as_rat(x, f"{where}[{i}][{j}]") for j, x in enumerate(row)])
    if symmetric:
        for i in range(n):
            for j in range(i + 1, n):
                if rows[i][j] != rows[j][i]:
                    raise Bad(f"{where}: not symmetric at ({i},{j})")
    return rows


def canon(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True, allow_nan=False)


def sha(obj):
    import hashlib
    return hashlib.sha256(canon(obj).encode("utf-8")).hexdigest()


def is_psd(M):
    """Independent exact symmetric elimination: PSD iff all pivots >= 0 and a
    zero pivot has a zero remaining row/column."""
    n = len(M)
    A = [row[:] for row in M]
    for i in range(n):
        if A[i][i] < 0:
            return False
        if A[i][i] == 0:
            for j in range(i + 1, n):
                if A[i][j] != 0:
                    return False
            continue
        piv = A[i][i]
        for r in range(i + 1, n):
            if A[r][i] == 0:
                continue
            f = A[r][i] / piv
            for c in range(i + 1, n):
                A[r][c] -= f * A[i][c]
            A[r][i] = Fraction(0)
    return True


def check_factor(S, factor):
    n = len(S)
    if not isinstance(factor, dict):
        raise Bad("factor not object")
    if "weights" in factor or "vectors" in factor:
        if "weights" not in factor or "vectors" not in factor:
            raise Bad("factor missing weights/vectors")
        w = as_vec(factor["weights"], "weights")
        vs = factor["vectors"]
        if not isinstance(vs, list) or len(vs) != len(w):
            raise Bad("weights/vectors length mismatch")
        if any(x < 0 for x in w):
            raise Bad("negative weight")
        acc = [[Fraction(0)] * n for _ in range(n)]
        for j, vr in enumerate(vs):
            v = as_vec(vr, "vector", n)
            for a in range(n):
                for b in range(n):
                    acc[a][b] += w[j] * v[a] * v[b]
        if acc != S:
            raise Bad("weighted rank-one sum != slack")
        return
    if "L" in factor or "D" in factor:
        if "L" not in factor or "D" not in factor:
            raise Bad("factor missing L/D")
        L = as_mat(factor["L"], "L", n, symmetric=False)
        D = as_vec(factor["D"], "D", n)
        if any(x < 0 for x in D):
            raise Bad("negative D entry")
        for a in range(n):
            for b in range(n):
                s = sum(L[a][k] * D[k] * L[b][k] for k in range(n))
                if s != S[a][b]:
                    raise Bad("L D L^T != slack")
        return
    raise Bad("unknown factor shape")


def oracle_verify(m: dict) -> dict:
    failed = []

    def need(cond, name):
        if not cond:
            failed.append(name)
        return bool(cond)

    try:
        if not isinstance(m, dict):
            return {"ok": False, "accepted": False, "failed_checks": ["manifest.object"]}
        if m.get("manifest_kind") != "rational_farkas":
            return {"ok": False, "accepted": False, "failed_checks": ["manifest.kind"]}
        claim_id = m.get("claim_id")
        if not isinstance(claim_id, str) or not claim_id.strip():
            return {"ok": False, "accepted": False, "failed_checks": ["claim_id"]}
        claim_type = m.get("claim_type")
        if claim_type not in CLAIM_TYPES:
            return {"ok": False, "accepted": False, "failed_checks": ["claim_type"]}

        # ---- system
        system = m.get("system")
        if not isinstance(system, dict):
            return {"ok": False, "accepted": False,
                    "failed_checks": ["system.present"]}
        if "rhs" not in system or "psd_blocks" not in system:
            return {"ok": False, "accepted": False, "failed_checks": ["system.hashable"]}
        hashes = {
            "system_sha256": sha(system),
            "blocks_sha256": sha(system["psd_blocks"]),
            "equations_sha256": sha({"rhs": system["rhs"],
                                     "free_variables": system.get("free_variables")}),
        }
        # parse structure
        rhs_raw = system["rhs"]
        if not isinstance(rhs_raw, list) or len(rhs_raw) == 0:
            return {"ok": False, "accepted": False, "failed_checks": ["system.structure"]}
        L = len(rhs_raw)
        rhs = as_vec(rhs_raw, "rhs", L)
        fvs = []
        if not isinstance(system.get("free_variables"), list):
            return {"ok": False, "accepted": False, "failed_checks": ["system.structure"]}
        names = set()
        for i, fv in enumerate(system["free_variables"]):
            if not isinstance(fv, dict):
                return {"ok": False, "accepted": False,
                        "failed_checks": ["system.structure"]}
            name = fv.get("name")
            if not isinstance(name, str) or not name or name in names:
                return {"ok": False, "accepted": False,
                        "failed_checks": ["system.structure"]}
            names.add(name)
            fvs.append((name, as_vec(fv.get("coeffs"), f"fv[{i}]", L)))
        blocks_raw = system["psd_blocks"]
        if not isinstance(blocks_raw, list) or not blocks_raw:
            return {"ok": False, "accepted": False, "failed_checks": ["system.structure"]}
        blocks = []
        bnames = set()
        for blk in blocks_raw:
            if not isinstance(blk, dict):
                return {"ok": False, "accepted": False,
                        "failed_checks": ["system.structure"]}
            name = blk.get("name")
            sz = blk.get("size")
            if (not isinstance(name, str) or not name or name in bnames
                    or type(sz) is not int or sz < 1):
                return {"ok": False, "accepted": False,
                        "failed_checks": ["system.structure"]}
            bnames.add(name)
            cc_raw = blk.get("constraint_coeffs")
            if not isinstance(cc_raw, list) or len(cc_raw) != L:
                return {"ok": False, "accepted": False,
                        "failed_checks": ["system.structure"]}
            cc = [as_mat(c, f"{name}.C[{k}]", sz) for k, c in enumerate(cc_raw)]
            blocks.append({"name": name, "size": sz, "cc": cc})

        # ---- reconstruction
        rec = m.get("reconstruction")
        if not isinstance(rec, dict):
            return {"ok": False, "accepted": False,
                    "failed_checks": ["reconstruction.present"]}
        for hname in ("system_sha256", "blocks_sha256", "equations_sha256"):
            d = rec.get(hname)
            if not isinstance(d, str) or not HEX64_RE.fullmatch(d) or d != hashes[hname]:
                failed.append(f"reconstruction.{hname}")
        if any(f.startswith("reconstruction.") for f in failed):
            return {"ok": False, "accepted": False, "failed_checks": failed}
        reduced_system = m.get("reduced_system")
        if reduced_system is not None:
            if not isinstance(reduced_system, dict):
                return {"ok": False, "accepted": False,
                        "failed_checks": ["reduced_system.structure"]}
            try:
                rsha = sha(reduced_system)
                if rec.get("reduced_system_sha256") != rsha:
                    return {"ok": False, "accepted": False,
                            "failed_checks": ["reconstruction.reduced_system_sha256"]}
            except (TypeError, ValueError):
                return {"ok": False, "accepted": False,
                        "failed_checks": ["reduced_system.structure"]}
        try:
            reduced_y = as_vec(rec.get("reduced_y"), "reduced_y")
        except Bad:
            return {"ok": False, "accepted": False,
                    "failed_checks": ["reconstruction.map"]}
        R = len(reduced_y)
        map_raw = rec.get("map")
        if not isinstance(map_raw, list) or len(map_raw) != L:
            return {"ok": False, "accepted": False,
                    "failed_checks": ["reconstruction.map"]}
        try:
            mp = [as_vec(row, "map", R) for row in map_raw]
        except Bad:
            return {"ok": False, "accepted": False,
                    "failed_checks": ["reconstruction.map"]}
        y_full = [sum(mp[k][j] * reduced_y[j] for j in range(R)) for k in range(L)]

        # ---- certificate
        cert = m.get("certificate")
        if not isinstance(cert, dict):
            return {"ok": False, "accepted": False,
                    "failed_checks": ["certificate.present"]}
        kind = cert.get("kind")
        if kind not in KINDS:
            return {"ok": False, "accepted": False,
                    "failed_checks": ["certificate.kind"]}
        if claim_type == "exclusion_certificate" and kind != "infeasibility_farkas":
            return {"ok": False, "accepted": False,
                    "failed_checks": ["claim_type_matches_certificate"]}
        if claim_type == "feasibility_certificate" and kind != "feasibility_primal":
            return {"ok": False, "accepted": False,
                    "failed_checks": ["claim_type_matches_certificate"]}

        if kind == "infeasibility_farkas":
            if "y" in cert:
                try:
                    yd = as_vec(cert["y"], "certificate.y", L)
                    need(yd == y_full, "certificate.y_equals_map_reduced_y")
                except Bad:
                    need(False, "certificate.y_equals_map_reduced_y")
            obj = sum(y_full[k] * rhs[k] for k in range(L))
            need(obj < 0, "farkas.dual_objective_negative")
            if "claimed_dual_objective" in cert:
                try:
                    need(as_rat(cert["claimed_dual_objective"]) == obj,
                         "farkas.claimed_dual_objective")
                except Bad:
                    need(False, "farkas.claimed_dual_objective")
            if "claimed_margin" in cert:
                try:
                    cm = as_rat(cert["claimed_margin"])
                    need(cm == -obj and cm > 0, "farkas.claimed_margin")
                except Bad:
                    need(False, "farkas.claimed_margin")
            for name, coeffs in fvs:
                s = sum(y_full[k] * coeffs[k] for k in range(L))
                need(s == 0, f"farkas.free_variable_zero:{name}")
            opt = cert.get("psd_factors")
            if opt is not None and not isinstance(opt, dict):
                failed.append("psd_factors.object")
                opt = None
            if isinstance(opt, dict):
                need(set(opt) <= bnames, "psd_factors.keys")
            for blk in blocks:
                n = blk["size"]
                S = [[Fraction(0)] * n for _ in range(n)]
                for k in range(L):
                    if y_full[k] == 0:
                        continue
                    C = blk["cc"][k]
                    for i in range(n):
                        for j in range(n):
                            S[i][j] += y_full[k] * C[i][j]
                need(is_psd(S), f"psd.block:{blk['name']}")
                if isinstance(opt, dict) and blk["name"] in opt:
                    try:
                        check_factor(S, opt[blk["name"]])
                        need(True, f"psd.factor:{blk['name']}")
                    except Bad:
                        need(False, f"psd.factor:{blk['name']}")
            if isinstance(opt, dict):
                need(bnames <= set(opt), "psd_factors.complete")
            ok = not failed
            accepted = ok and claim_type == "exclusion_certificate"
            return {"ok": ok, "accepted": accepted, "failed_checks": failed}

        # ---- feasibility_primal
        cblocks = cert.get("blocks")
        if not isinstance(cblocks, dict) or set(cblocks) != bnames:
            return {"ok": False, "accepted": False,
                    "failed_checks": ["primal.block_keys"]}
        X = {}
        for blk in blocks:
            try:
                mat = as_mat(cblocks[blk["name"]], f"cert[{blk['name']}]", blk["size"])
            except Bad:
                failed.append(f"primal.psd:{blk['name']}")
                return {"ok": False, "accepted": False, "failed_checks": failed}
            need(is_psd(mat), f"primal.psd:{blk['name']}")
            X[blk["name"]] = mat
        try:
            z = as_vec(cert.get("free_values", []), "free_values", len(fvs))
            need(True, "primal.free_values")
        except Bad:
            failed.append("primal.free_values")
            return {"ok": False, "accepted": False, "failed_checks": failed}
        for k in range(L):
            s = Fraction(0)
            for blk in blocks:
                n = blk["size"]
                C = blk["cc"][k]
                Xb = X[blk["name"]]
                for i in range(n):
                    for j in range(n):
                        s += C[i][j] * Xb[i][j]
            for vi, (_, coeffs) in enumerate(fvs):
                s += coeffs[k] * z[vi]
            need(s == rhs[k], f"primal.equation:{k}")
        ok = not failed
        accepted = ok and claim_type == "feasibility_certificate"
        return {"ok": ok, "accepted": accepted, "failed_checks": failed}
    except Bad as exc:
        # A Bad raised before any check failed comes from parsing the system
        # structure (bad rational encoding or asymmetry); label it accordingly.
        failed.append("system.structure" if not failed else "input_error")
        return {"ok": False, "accepted": False, "failed_checks": failed,
                "error": str(exc)}
    except Exception as exc:  # fail closed
        return {"ok": False, "accepted": False,
                "failed_checks": failed + ["internal_error"],
                "error": f"{type(exc).__name__}: {exc}"}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--expected", default=str(WORKDIR / "expected" / "expected_results.json"))
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args(argv)
    exp = json.loads(Path(args.expected).read_text(encoding="utf-8"))
    results = []
    matched = 0
    for ent in exp["fixtures"]:
        path = WORKDIR / ent["file"]
        try:
            with path.open("r", encoding="utf-8") as fh:
                m = json.load(fh)
        except (OSError, ValueError) as exc:
            res = {"ok": False, "accepted": False, "failed_checks": ["load"],
                   "error": str(exc)}
        else:
            res = oracle_verify(m)
        verdict_match = (res["ok"] == ent["expected_ok"]
                         and res["accepted"] == ent["expected_accepted"])
        missing_checks = [
            sub for sub in ent["expected_failed_check_contains"]
            if not any(sub in fc or fc in sub for fc in res["failed_checks"])
        ]
        match = verdict_match and not missing_checks
        if match:
            matched += 1
        results.append({
            "fixture_id": ent["fixture_id"],
            "expected_ok": ent["expected_ok"],
            "oracle_ok": res["ok"],
            "expected_accepted": ent["expected_accepted"],
            "oracle_accepted": res["accepted"],
            "oracle_failed_checks": res["failed_checks"],
            "missing_expected_failed_checks": missing_checks,
            "matched": match,
        })
    report = {
        "tool": "qd-p6-w20/independent_oracle.py",
        "note": "independent exact-rational re-derivation; not the authoritative verifier",
        "summary": {"total": len(results), "matched": matched,
                    "mismatched": len(results) - matched},
        "ok": matched == len(results),
        "results": results,
    }
    if args.json_out:
        Path(args.json_out).write_text(json.dumps(report, sort_keys=True, indent=2) + "\n",
                                       encoding="utf-8")
    print(json.dumps(report, sort_keys=True))
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
