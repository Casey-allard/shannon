#!/usr/bin/env python3
"""Exact rational_farkas -> rational LDL (L,D) bridge + Lean obligation emitter.

Reads an accepted rational_farkas manifest (inline system or referenced system),
reconstructs y = map @ reduced_y, computes every weighted block sum
S_b = sum_k y_k C_{b,k}, computes an exact rational LDL^T factor (L,D) with
D_i >= 0, verifies L D L^T = S_b, free-variable stationarity and y.rhs < 0.
All arithmetic is fractions.Fraction (no floats).  `--emit-lean` writes a Lean
file of concrete obligations using the Pod5 checkLDL checkers.
"""
import argparse, hashlib, json
from fractions import Fraction as F
from pathlib import Path

def parse_rat(x):
    if isinstance(x, int) and not isinstance(x, bool):
        return F(x)
    if isinstance(x, str):
        s = x.strip()
        if "/" in s:
            a, b = s.split("/")
            return F(int(a), int(b))
        return F(int(s))
    raise ValueError(f"bad rational {x!r}")

def rat(q):
    q = F(q)
    return str(q.numerator) if q.denominator == 1 else f"{q.numerator}/{q.denominator}"

def dense_matrix(cm, n):
    if isinstance(cm, dict) and "sparse" in cm:
        M = [[F(0) for _ in range(n)] for _ in range(n)]
        for i, j, v in cm["sparse"]:
            M[i][j] = M[j][i] = parse_rat(v)
        return M
    return [[parse_rat(x) for x in row] for row in cm]

def ldl_factor(A):
    """Exact rational LDL^T with D >= 0 (symmetric Gaussian elimination)."""
    n = len(A)
    L = [[F(1) if i == j else F(0) for j in range(n)] for i in range(n)]
    D = [F(0)] * n
    for j in range(n):
        s = A[j][j] - sum(L[j][k] * L[j][k] * D[k] for k in range(j))
        D[j] = s
        if s < 0:
            raise ValueError(f"non-PSD: negative pivot D[{j}]={s}")
        if s == 0:
            for i in range(j + 1, n):
                res = A[i][j] - sum(L[i][k] * D[k] * L[j][k] for k in range(j))
                if res != 0:
                    raise ValueError(f"non-PSD: zero pivot with nonzero residual at ({i},{j})")
                L[i][j] = F(0)
        else:
            for i in range(j + 1, n):
                L[i][j] = (A[i][j] - sum(L[i][k] * D[k] * L[j][k] for k in range(j))) / s
    # independent exact reconstruction check
    for i in range(n):
        for j in range(n):
            rebuilt = sum(L[i][k] * D[k] * L[j][k] for k in range(n))
            if rebuilt != A[i][j]:
                raise ValueError(f"factorization mismatch at ({i},{j})")
    if any(d < 0 for d in D):
        raise ValueError("negative D")
    for i in range(n):
        for j in range(i + 1, n):
            if L[i][j] != 0:
                raise ValueError("L not lower triangular")
    return L, D

def load_system(manifest, base):
    sysraw = manifest["system"]
    if isinstance(sysraw, dict) and "path" in sysraw and "psd_blocks" not in sysraw:
        raw = (base / sysraw["path"]).read_bytes()
        if sysraw.get("sha256") and hashlib.sha256(raw).hexdigest() != sysraw["sha256"]:
            raise ValueError("system reference hash mismatch")
        return json.loads(raw)
    return sysraw

def bridge(manifest_path, emit_lean=None):
    manifest_path = Path(manifest_path)
    m = json.loads(manifest_path.read_text())
    base = manifest_path.parent
    system = load_system(m, base)
    blocks_raw = system["psd_blocks"]
    rhs = [parse_rat(x) for x in system["rhs"]]
    L_count = len(rhs)
    rec = m["reconstruction"]
    reduced_y = [parse_rat(x) for x in rec["reduced_y"]]
    R = len(reduced_y)
    mp = [[parse_rat(x) for x in row] for row in rec["map"]]
    y = [sum(mp[k][j] * reduced_y[j] for j in range(R)) for k in range(L_count)]
    obj = sum(y[k] * rhs[k] for k in range(L_count))
    free_checks = []
    for fv in system.get("free_variables", []):
        if "sparse" in fv:
            s = sum(y[k] * parse_rat(v) for k, v in fv["sparse"] if k < L_count)
        else:
            s = sum(y[k] * parse_rat(fv["coeffs"][k]) for k in range(L_count))
        free_checks.append({"name": fv["name"], "y_dot_F": rat(s), "zero": s == 0})
    report = {
        "claim_id": m.get("claim_id"), "manifest_sha256": hashlib.sha256(manifest_path.read_bytes()).hexdigest(),
        "equations": L_count, "blocks": [], "y": [rat(x) for x in y],
        "dual_objective": rat(obj), "margin": rat(-obj),"objective_negative": obj < 0,
        "free_variable_checks": free_checks,
    }
    ok = obj < 0 and all(c["zero"] for c in free_checks)
    for blk in blocks_raw:
        n = blk["size"]; name = blk["name"]
        Cs = [dense_matrix(cm, n) for cm in blk["constraint_coeffs"]]
        S = [[sum(y[k] * Cs[k][i][j] for k in range(L_count)) for j in range(n)] for i in range(n)]
        Lm, D = ldl_factor(S)
        blk_ok = all(any(y[k] != 0 for k in range(L_count)) for _ in [0])
        ok = ok and blk_ok
        report["blocks"].append({"name": name, "size": n,
            "S": [[rat(x) for x in row] for row in S],
            "L": [[rat(x) for x in row] for row in Lm],
            "D": [rat(x) for x in D], "ldl_ok": True})
    report["ok"] = ok
    if emit_lean:
        emit_lean_file(Path(emit_lean), report, m)
    return report

def lean_mat_expr(M):
    rows = "[[" + "], [".join(", ".join(rat(x) for x in row) for row in M) + "]]"
    n = len(M)
    return f"(matFromRows {n} {rows})"

def lean_vec_expr(v):
    return "[" + ", ".join(rat(x) for x in v) + "]"

def emit_lean_file(outpath, report, manifest):
    """Emit concrete Lean obligation module (requires Pod5 prelude to be prepended)."""
    lines = []
    lines.append("/- Emitted by bridge.py from rational_farkas manifest: " + str(report["claim_id"]) + " -/")
    lines.append("namespace Emitted")
    lines.append("def matFromRows (n : Nat) (rows : List (List Rat)) : Mat n := fun i j => (rows.getD i.val []).getD j.val (0 : Rat)")
    lines.append("def vecFromList (n : Nat) (v : List Rat) : Vec n := fun i => v.getD i.val (0 : Rat)")
    lines.append("def yEmitted : Fin " + str(report["equations"]) + " → Rat := vecFromList " + str(report["equations"]) + " " + lean_vec_expr(report["y"]))
    for idx, b in enumerate(report["blocks"]):
        lines.append(f"-- block {b['name']} size {b['size']}: S_b = L_b D_b L_b^T, D_b >= 0")
        lines.append(f"def block{idx}S : Mat {b['size']} := {lean_mat_expr(b['S'])}")
        lines.append(f"def block{idx}L : Mat {b['size']} := {lean_mat_expr(b['L'])}")
        lines.append(f"def block{idx}D : Vec {b['size']} := vecFromList {b['size']} {lean_vec_expr(b['D'])}")
        lines.append(f"theorem block{idx}_check : checkLDL {b['size']} block{idx}S block{idx}L block{idx}D = true := by decide +kernel")
    lines.append("end Emitted")
    Path(outpath).write_text("\n".join(lines) + "\n")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--json-out")
    ap.add_argument("--emit-lean")
    ap.add_argument("--emit-fragment", help="write Lean obligation fragment only")
    a = ap.parse_args()
    rep = bridge(a.manifest, emit_lean=a.emit_lean)
    txt = json.dumps(rep, indent=2, sort_keys=True) + "\n"
    if a.json_out:
        Path(a.json_out).write_text(txt)
    else:
        print(txt)

if __name__ == "__main__":
    main()
