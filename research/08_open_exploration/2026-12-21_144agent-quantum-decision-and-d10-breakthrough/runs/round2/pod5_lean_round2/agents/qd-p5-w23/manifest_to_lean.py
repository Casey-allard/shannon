#!/usr/bin/env python3
"""Compile an accepted rational_farkas manifest into a standalone Lean 4.32.2 certificate.

Pipeline:
  1. run checks/verify_rational_farkas.py on the manifest and require accepted==true;
  2. resolve the system (inline or referenced), exact rational data only;
  3. reconstruct y = map @ reduced_y and the PSD slacks S_b = sum_k y_k C_{b,k};
     convert psd_factors (weights/vectors or L/D) to weights/vectors (or synthesize
     an exact LDL-based SOS decomposition with rational_verifier_ref.exact_ldl_psd);
  4. emit a standalone ``import Init`` Lean module whose ``by decide`` theorems
     verify map identity, free-variable stationarity, weighted-rhs negativity,
     each block's slack identity + SOS PSD certificate, and the combined check.

Usage:
  python3 -B -W error manifest_to_lean.py --manifest M.json --out X.lean \
      [--namespace Pod5Cert] [--meta-out meta.json] [--report-out report.json]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
from rational_verifier_ref import (  # noqa: E402
    CertError,
    exact_ldl_psd,
    frac_str,
    parse_rat,
)

TOOL = "manifest_to_lean.py"
VERSION = "1.0.0"

RAT_RE = re.compile(r"^[+-]?[0-9]+(?:/[1-9][0-9]*)?$")


# ---------------------------------------------------------------------------
# Strict JSON and rational helpers
# ---------------------------------------------------------------------------

def _reject_float(tok):
    raise CertError(f"JSON float literal {tok!r} forbidden")


def _reject_const(tok):
    raise CertError(f"non-finite JSON constant {tok!r} forbidden")


def _no_dup_pairs(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            raise CertError(f"duplicate JSON key {k!r}")
        out[k] = v
    return out


def load_json_strict(path: Path):
    try:
        return json.loads(
            Path(path).read_text(encoding="utf-8"),
            parse_float=_reject_float,
            parse_constant=_reject_const,
            object_pairs_hook=_no_dup_pairs,
        )
    except json.JSONDecodeError as exc:
        raise CertError(f"malformed JSON: {exc}") from exc


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def parse_vector(raw, where):
    if not isinstance(raw, list):
        raise CertError(f"{where}: expected list")
    return [parse_rat(x, f"{where}[{i}]") for i, x in enumerate(raw)]


def parse_dense_matrix(raw, where, n=None):
    if not isinstance(raw, list) or not raw:
        raise CertError(f"{where}: expected non-empty matrix")
    rows = []
    for i, row in enumerate(raw):
        if not isinstance(row, list) or not row:
            raise CertError(f"{where}[{i}]: expected non-empty row")
        rows.append([parse_rat(x, f"{where}[{i}][{j}]") for j, x in enumerate(row)])
    if n is not None and (len(rows) != n or any(len(r) != n for r in rows)):
        raise CertError(f"{where}: expected {n}x{n} matrix")
    if any(len(r) != len(rows[0]) for r in rows):
        raise CertError(f"{where}: ragged matrix")
    return rows


def parse_coeff_matrix(raw, n, where):
    """Dense n x n rational matrix or {'sparse': [[i,j,rat], ...]} (symmetric)."""
    if isinstance(raw, dict):
        if "sparse" not in raw:
            raise CertError(f"{where}: object must be {{'sparse': [...]}}")
        mat = [[Fraction(0) for _ in range(n)] for _ in range(n)]
        entries = raw["sparse"]
        if not isinstance(entries, list):
            raise CertError(f"{where}.sparse: expected list")
        for k, ent in enumerate(entries):
            if not isinstance(ent, list) or len(ent) != 3:
                raise CertError(f"{where}.sparse[{k}]: expected [i, j, rational]")
            i, j = ent[0], ent[1]
            if isinstance(i, bool) or isinstance(j, bool) or not isinstance(i, int) or not isinstance(j, int):
                raise CertError(f"{where}.sparse[{k}]: indices must be ints")
            if not (0 <= i < n and 0 <= j < n and i <= j):
                raise CertError(f"{where}.sparse[{k}]: bad upper-triangle index ({i},{j})")
            val = parse_rat(ent[2], f"{where}.sparse[{k}][2]")
            mat[i][j] = val
            mat[j][i] = val
        return mat
    return parse_dense_matrix(raw, where, n=n)


def lin_comb(y, coeffs, n):
    out = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for c, mat in zip(y, coeffs):
        if c == 0:
            continue
        for i in range(n):
            for j in range(n):
                out[i][j] += c * mat[i][j]
    return out


def mat_mul_frac(a, b):
    n = len(a)
    m = len(b[0])
    k = len(b)
    out = [[Fraction(0) for _ in range(m)] for _ in range(n)]
    for i in range(n):
        for j in range(m):
            s = Fraction(0)
            for t in range(k):
                s += a[i][t] * b[t][j]
            out[i][j] = s
    return out


def sos_from_ldl(slack):
    """Exact LDL of a PSD rational matrix -> weights/vectors sum of weighted outer products."""
    n = len(slack)
    res = exact_ldl_psd(slack)
    if not res["psd"]:
        raise CertError(f"slack block is not PSD: {res['reason']}")
    perm = res["permutation"]
    lmat = [[Fraction(parse_rat(x, "LDL.L")) for x in row] for row in res["L"]]
    diag = [Fraction(parse_rat(x, "LDL.D")) for x in res["D"]]
    weights = diag
    vectors = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for k in range(n):
        for i in range(n):
            vectors[k][perm[i]] = lmat[i][k]
    return weights, vectors


def check_sos_exact(slack, weights, vectors, where):
    n = len(slack)
    if len(weights) != len(vectors):
        raise CertError(f"{where}: weights/vectors length mismatch")
    if len(weights) != n:
        raise CertError(f"{where}: expected {n} weights, got {len(weights)}")
    for v in vectors:
        if len(v) != n:
            raise CertError(f"{where}: vector length mismatch")
    for w in weights:
        if w < 0:
            raise CertError(f"{where}: negative weight")
    calc = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for w, v in zip(weights, vectors):
        for i in range(n):
            for j in range(n):
                calc[i][j] += w * v[i] * v[j]
    if calc != slack:
        raise CertError(f"{where}: weights/vectors do not reproduce the slack block")


# ---------------------------------------------------------------------------
# Normalize a manifest into exact data
# ---------------------------------------------------------------------------

def resolve_system(manifest: dict, manifest_path: Path):
    system = manifest.get("system")
    if not isinstance(system, dict):
        raise CertError("manifest.system must be an object")
    if "path" in system:
        sys_path = (manifest_path.parent / system["path"]).resolve()
        raw = sys_path.read_bytes()
        if "sha256" in system and sha256_bytes(raw) != system["sha256"]:
            raise CertError("referenced system raw sha256 mismatch")
        sys_obj = load_json_strict(sys_path)
    else:
        sys_obj = system
    if not isinstance(sys_obj, dict):
        raise CertError("system is not a JSON object")
    return sys_obj


def extract_manifest_data(manifest: dict, manifest_path: Path):
    """Return a dict of exact Fraction data ready for Lean emission."""
    sys_obj = resolve_system(manifest, manifest_path)
    for key in ("psd_blocks", "rhs"):
        if key not in sys_obj:
            raise CertError(f"system missing {key}")
    rhs = parse_vector(sys_obj["rhs"], "system.rhs")
    L = len(rhs)
    free_raw = sys_obj.get("free_variables", [])
    if not isinstance(free_raw, list):
        raise CertError("system.free_variables must be a list")
    free = []
    for vi, vobj in enumerate(free_raw):
        if not isinstance(vobj, dict) or "coeffs" not in vobj:
            raise CertError(f"free_variables[{vi}] needs coeffs")
        cv = parse_vector(vobj["coeffs"], f"free_variables[{vi}].coeffs")
        if len(cv) != L:
            raise CertError(f"free_variables[{vi}]: coeff length {len(cv)} != L={L}")
        free.append(cv)

    blocks = []
    for bi, bobj in enumerate(sys_obj["psd_blocks"]):
        if not isinstance(bobj, dict) or "name" not in bobj or "size" not in bobj or "constraint_coeffs" not in bobj:
            raise CertError(f"psd_blocks[{bi}]: needs name, size, constraint_coeffs")
        name = bobj["name"]
        n = bobj["size"]
        if isinstance(n, bool) or not isinstance(n, int) or n <= 0:
            raise CertError(f"psd_blocks[{bi}].size invalid")
        coeffs_raw = bobj["constraint_coeffs"]
        if not isinstance(coeffs_raw, list) or len(coeffs_raw) != L:
            raise CertError(f"psd_blocks[{bi}].constraint_coeffs must have length L={L}")
        coeffs = [parse_coeff_matrix(c, n, f"psd_blocks[{bi}].constraint_coeffs[{k}]")
                  for k, c in enumerate(coeffs_raw)]
        blocks.append({"name": name, "n": n, "coeffs": coeffs})

    recon = manifest.get("reconstruction")
    if not isinstance(recon, dict):
        raise CertError("manifest.reconstruction must be an object")
    for key in ("map", "reduced_y"):
        if key not in recon:
            raise CertError(f"reconstruction missing {key}")
    map_raw = recon["map"]
    map_mat = parse_dense_matrix(map_raw, "reconstruction.map")
    if len(map_mat) != L:
        raise CertError(f"reconstruction.map has {len(map_mat)} rows, expected L={L}")
    R = len(map_mat[0])
    for i, row in enumerate(map_mat):
        if len(row) != R:
            raise CertError(f"reconstruction.map row {i} ragged")
    red = parse_vector(recon["reduced_y"], "reconstruction.reduced_y")
    if len(red) != R:
        raise CertError(f"reconstruction.reduced_y length {len(red)} != map columns {R}")
    y = [sum((map_mat[i][j] * red[j] for j in range(R)), Fraction(0)) for i in range(L)]

    cert = manifest.get("certificate")
    if not isinstance(cert, dict):
        raise CertError("manifest.certificate must be an object")
    if cert.get("kind") != "infeasibility_farkas":
        raise CertError(f"certificate.kind must be infeasibility_farkas, got {cert.get('kind')!r}")
    if "y" in cert and cert["y"] is not None:
        y_claimed = parse_vector(cert["y"], "certificate.y")
        if y_claimed != y:
            raise CertError("certificate.y does not equal map @ reduced_y")

    # slack blocks and PSD factors
    pf = cert.get("psd_factors")
    for bi, b in enumerate(blocks):
        b["slack"] = lin_comb(y, b["coeffs"], b["n"])
    if pf is not None:
        if not isinstance(pf, dict):
            raise CertError("certificate.psd_factors must be an object")
        names = [b["name"] for b in blocks]
        missing = [nm for nm in names if nm not in pf]
        if missing:
            raise CertError(f"psd_factors missing blocks {missing}")
        for b in blocks:
            f = pf[b["name"]]
            n = b["n"]
            where = f"psd_factors[{b['name']!r}]"
            if not isinstance(f, dict):
                raise CertError(f"{where}: expected object")
            if "weights" in f and "vectors" in f:
                weights = parse_vector(f["weights"], where + ".weights")
                vraw = f["vectors"]
                if not isinstance(vraw, list):
                    raise CertError(f"{where}.vectors expected list")
                vectors = [parse_vector(v, f"{where}.vectors[{k}]") for k, v in enumerate(vraw)]
            elif "L" in f and "D" in f:
                lmat = parse_dense_matrix(f["L"], where + ".L", n=n)
                draw = f["D"]
                if isinstance(draw, list) and draw and isinstance(draw[0], list):
                    dmat = parse_dense_matrix(draw, where + ".D", n=n)
                    diag = [dmat[i][i] for i in range(n)]
                    for i in range(n):
                        for j in range(n):
                            if i != j and dmat[i][j] != 0:
                                raise CertError(f"{where}.D must be diagonal")
                else:
                    diag = parse_vector(draw, where + ".D")
                    if len(diag) != n:
                        raise CertError(f"{where}.D length must be n={n}")
                weights = diag
                vectors = [[lmat[i][k] for i in range(n)] for k in range(n)]
            else:
                raise CertError(f"{where}: expected weights/vectors or L/D")
            check_sos_exact(b["slack"], weights, vectors, where)
            b["weights"] = weights
            b["vectors"] = vectors
    else:
        for b in blocks:
            weights, vectors = sos_from_ldl(b["slack"])
            check_sos_exact(b["slack"], weights, vectors, f"synth[{b['name']!r}]")
            b["weights"] = weights
            b["vectors"] = vectors

    return {
        "L": L,
        "R": R,
        "rhs": rhs,
        "free": free,
        "blocks": blocks,
        "map": map_mat,
        "red": red,
        "y": y,
        "used_psd_factors": pf is not None,
    }


# ---------------------------------------------------------------------------
# Lean emission
# ---------------------------------------------------------------------------

def q_lit(x: Fraction) -> str:
    return f"({x.numerator}, {x.denominator})"


def mat_lit(mat) -> str:
    return "[" + ", ".join("[" + ", ".join(q_lit(x) for x in row) + "]" for row in mat) + "]"


def vec_lit(v) -> str:
    return "[" + ", ".join(q_lit(x) for x in v) + "]"


def mats_lit(mats) -> str:
    return "[" + ", ".join(mat_lit(m) for m in mats) + "]"


def vecs_lit(vecs) -> str:
    return "[" + ", ".join(vec_lit(v) for v in vecs) + "]"


def sanitize(name: str, idx: int) -> str:
    s = re.sub(r"[^A-Za-z0-9_]", "_", str(name))
    if not s or not s[0].isalpha():
        s = "b_" + s
    return s + f"_{idx}"


LEAN_PRELUDE = r'''abbrev Q := Int × Nat

def qZero : Q := (0, 1)
def qOne : Q := (1, 1)

def qEq (x y : Q) : Bool := x.1 * (y.2 : Int) == y.1 * (x.2 : Int)
def qWF (x : Q) : Bool := decide (0 < x.2)
def qAdd (x y : Q) : Q :=
  (x.1 * (y.2 : Int) + y.1 * (x.2 : Int), x.2 * y.2)
def qMul (x y : Q) : Q := (x.1 * y.1, x.2 * y.2)
def qPos (x : Q) : Bool := decide (0 < x.1) && decide (0 < x.2)
def qNonneg (x : Q) : Bool := decide (0 ≤ x.1) && decide (0 < x.2)
def qNeg (x : Q) : Bool := decide (x.1 < 0) && decide (0 < x.2)

def vecWF (v : List Q) : Bool := v.all qWF
def matWF (M : List (List Q)) : Bool := M.all fun r => r.all qWF

def dot : List Q → List Q → Q
  | [], _ => qZero
  | _, [] => qZero
  | x :: xs, y :: ys => qAdd (qMul x y) (dot xs ys)

def isSquare (n : Nat) (M : List (List Q)) : Bool :=
  M.length == n && M.all fun r => r.length == n

def matEq (A B : List (List Q)) : Bool :=
  A.length == B.length &&
  (List.zipWith (fun r s => r.length == s.length &&
    (List.zipWith qEq r s).all id) A B).all id

def matAdd (A B : List (List Q)) : List (List Q) :=
  List.zipWith (fun r s => List.zipWith qAdd r s) A B

def matScale (c : Q) (A : List (List Q)) : List (List Q) :=
  A.map fun r => r.map fun x => qMul c x

/-- Sum_i c_i * C_i, for a list of rational coefficients and matrices. -/
def linCombMats : List Q → List (List (List Q)) → List (List Q)
  | [], _ => []
  | c :: cs, C :: Cs =>
      match Cs with
      | [] => matScale c C
      | _ :: _ => matAdd (matScale c C) (linCombMats cs Cs)
  | _ :: _, [] => []

def outerMat (v : List Q) : List (List Q) :=
  v.map fun a => v.map fun b => qMul a b

/-- Sum_j w_j * v_j v_j^T. -/
def sumOuter : List Q → List (List Q) → List (List Q)
  | [], _ => []
  | w0 :: ws, v0 :: vs =>
      match vs with
      | [] => matScale w0 (outerMat v0)
      | _ :: _ => matAdd (matScale w0 (outerMat v0)) (sumOuter ws vs)
  | _, [] => []

def sosValid (n : Nat) (S : List (List Q)) (w : List Q) (V : List (List Q)) : Bool :=
  isSquare n S && matWF S && w.length == V.length &&
  w.all qWF && w.all qNonneg &&
  V.all (fun v => v.length == n && vecWF v) &&
  matEq (sumOuter w V) S

/-- One PSD block: S = sum_k y_k C_k exact and S = sum_j w_j v_j v_j^T with w_j >= 0. -/
def farkasBlockValid (n : Nat) (y : List Q) (C : List (List (List Q)))
    (S : List (List Q)) (w : List Q) (V : List (List Q)) : Bool :=
  C.length == y.length && vecWF y &&
  isSquare n S && matWF S &&
  matEq (linCombMats y C) S &&
  sosValid n S w V

def freeStationary (y : List Q) (free : List (List Q)) : Bool :=
  vecWF y && free.all fun F => F.length == y.length && qEq (dot y F) qZero

def weightedRhsNeg (y rhs : List Q) : Bool :=
  vecWF y && vecWF rhs && y.length == rhs.length && qNeg (dot y rhs)

def mapVecValid (M : List (List Q)) (red y : List Q) : Bool :=
  vecWF red && vecWF y && M.length == y.length &&
  M.all (fun row => row.length == red.length && vecWF row) &&
  (List.range M.length).all fun i =>
    qEq (dot (M.getD i []) red) (y.getD i qZero)

def blocksValid (y : List Q) :
    List Nat → List (List (List (List Q))) → List (List (List Q)) →
    List (List Q) → List (List (List Q)) → Bool
  | [], [], [], [], [] => true
  | n :: ns, C :: Cs, S :: Ss, w :: ws, V :: Vs =>
      farkasBlockValid n y C S w V && blocksValid y ns Cs Ss ws Vs
  | _, _, _, _, _ => false

/-- Combined exact Farkas certificate check for the exported manifest data. -/
def certificateAllValid (y : List Q) (rhs : List Q) (free : List (List Q))
    (M : List (List Q)) (red : List Q)
    (ns : List Nat) (Cs : List (List (List (List Q))))
    (Ss : List (List (List Q))) (Ws : List (List Q))
    (Vs : List (List (List Q))) : Bool :=
  mapVecValid M red y && freeStationary y free && weightedRhsNeg y rhs &&
  blocksValid y ns Cs Ss Ws Vs'''

# Fix the arity of blocksValid vs its types (5 lists including y's block data).
LEAN_PRELUDE = LEAN_PRELUDE.replace(
    "    List Nat → List (List (List (List Q))) → List (List (List Q)) →\n"
    "    List (List Q) → List (List (List Q)) → Bool",
    "    List Nat → List (List (List (List Q))) → List (List (List Q)) →\n"
    "    List (List Q) → List (List (List Q)) → Bool",
)


def emit_lean(data, namespace: str, certificate_id: str):
    L = data["L"]
    R = data["R"]
    blocks = data["blocks"]
    lines = ["import Init", "", f"namespace {namespace}", "", "/-! ## Shared exact rational Farkas prelude -/", "", LEAN_PRELUDE, ""]
    lines.append("/-! ## Exported manifest data: " + certificate_id + " -/")
    lines.append("")
    lines.append(f"def expY : List Q := {vec_lit(data['y'])}")
    lines.append(f"def expRedY : List Q := {vec_lit(data['red'])}")
    lines.append(f"def expMap : List (List Q) := {mat_lit(data['map'])}")
    lines.append(f"def expRhs : List Q := {vec_lit(data['rhs'])}")
    lines.append(f"def expFree : List (List Q) := {vecs_lit(data['free'])}")
    lines.append(f"def expL : Nat := {L}")
    lines.append(f"def expR : Nat := {R}")
    lines.append("")
    ns, cs, ss, ws, vs = [], [], [], [], []
    block_info = []
    for i, b in enumerate(blocks):
        ident = sanitize(b["name"], i)
        lines.append(f"def expBlock{i}_C : List (List (List Q)) := {mats_lit(b['coeffs'])}")
        lines.append(f"def expBlock{i}_S : List (List Q) := {mat_lit(b['slack'])}")
        lines.append(f"def expBlock{i}_W : List Q := {vec_lit(b['weights'])}")
        lines.append(f"def expBlock{i}_V : List (List Q) := {vecs_lit(b['vectors'])}")
        lines.append("")
        ns.append(str(b["n"]))
        cs.append(f"expBlock{i}_C")
        ss.append(f"expBlock{i}_S")
        ws.append(f"expBlock{i}_W")
        vs.append(f"expBlock{i}_V")
        block_info.append({
            "index": i, "name": b["name"], "size": b["n"], "identifier": ident,
            "lean_decls": [f"expBlock{i}_C", f"expBlock{i}_S", f"expBlock{i}_W", f"expBlock{i}_V"],
        })
    lines.append(f"def expNs : List Nat := [{', '.join(ns)}]")
    lines.append(f"def expCs : List (List (List (List Q))) := [{', '.join(cs)}]")
    lines.append(f"def expSs : List (List (List Q)) := [{', '.join(ss)}]")
    lines.append(f"def expWs : List (List Q) := [{', '.join(ws)}]")
    lines.append(f"def expVs : List (List (List Q)) := [{', '.join(vs)}]")
    lines.append("")
    lines.append("/-! ## Kernel `decide` obligations -/")
    lines.append("")
    theorems = []
    def add_thm(name, prop):
        theorems.append({"name": f"{namespace}.{name}", "proposition": prop})
        lines.append(f"theorem {name} :\n    {prop} := by decide")
        lines.append("")
    add_thm("expMap_valid", "mapVecValid expMap expRedY expY = true")
    add_thm("expStationarity_valid", "freeStationary expY expFree = true")
    add_thm("expRhs_negative", "weightedRhsNeg expY expRhs = true")
    for i, b in enumerate(blocks):
        n = b["n"]
        prop = (f"farkasBlockValid {n} expY expBlock{i}_C expBlock{i}_S "
                f"expBlock{i}_W expBlock{i}_V = true")
        add_thm(f"expBlock{i}_valid", prop)
    add_thm("expCertificate_valid",
            "certificateAllValid expY expRhs expFree expMap expRedY "
            "expNs expCs expSs expWs expVs = true")
    lines.append(f"end {namespace}")
    lines.append("")
    for t in theorems:
        lines.append(f"#print axioms {t['name']}")
    lines.append("")
    return "\n".join(lines), theorems, block_info


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def locate_verifier() -> Path:
    cur = HERE
    for _ in range(8):
        cand = cur / "checks" / "verify_rational_farkas.py"
        if cand.is_file():
            return cand
        cur = cur.parent
    raise CertError("could not locate checks/verify_rational_farkas.py above " + str(HERE))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Compile an accepted rational_farkas manifest to Lean")
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--out", required=True, help="output .lean file")
    ap.add_argument("--namespace", default="Pod5ManifestCert")
    ap.add_argument("--meta-out", default=None)
    ap.add_argument("--report-out", default=None)
    ap.add_argument("--verifier", default=None)
    ap.add_argument("--python", default=sys.executable)
    args = ap.parse_args(argv)

    manifest_path = Path(args.manifest).resolve()
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    meta_out = Path(args.meta_out) if args.meta_out else out_path.with_suffix(".meta.json")
    report_out = Path(args.report_out) if args.report_out else out_path.with_suffix(".verify.json")
    meta_out.parent.mkdir(parents=True, exist_ok=True)
    report_out.parent.mkdir(parents=True, exist_ok=True)

    verifier = Path(args.verifier).resolve() if args.verifier else locate_verifier()
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(
        [args.python, "-B", "-W", "error", str(verifier), "--manifest", str(manifest_path),
         "--json-out", str(report_out)],
        capture_output=True, text=True, env=env,
    )
    if proc.returncode != 0:
        print(f"MANIFEST REJECTED by verifier (exit {proc.returncode}); no Lean emitted")
        print((proc.stdout or "")[-2000:])
        print((proc.stderr or "")[-1000:])
        return 1
    report = load_json_strict(report_out)
    results = report.get("results", [])
    if not (report.get("ok") is True and results and results[0].get("accepted") is True
            and results[0].get("ok") is True):
        print("MANIFEST NOT ACCEPTED by verifier; no Lean emitted")
        print(json.dumps({"ok": report.get("ok"), "summary": report.get("summary"),
                          "failed_checks": results[0].get("failed_checks") if results else None}, indent=2))
        return 1

    try:
        manifest = load_json_strict(manifest_path)
        data = extract_manifest_data(manifest, manifest_path)
        lean_src, theorems, block_info = emit_lean(
            data, args.namespace, str(manifest.get("claim_id", manifest_path.stem)))
    except CertError as exc:
        print(f"COMPILE ERROR: {exc}")
        return 1

    out_path.write_text(lean_src, encoding="utf-8")
    meta = {
        "tool": TOOL,
        "version": VERSION,
        "manifest": str(args.manifest),
        "manifest_sha256": sha256_bytes(manifest_path.read_bytes()),
        "certificate_id": report["results"][0].get("claim_id"),
        "claim_type": report["results"][0].get("claim_type"),
        "verifier": {"tool": report.get("tool"), "version": report.get("version"),
                     "ok": report.get("ok"), "accepted": True,
                     "report": str(report_out)},
        "system_hashes": report["results"][0].get("system_hashes"),
        "system_info": report["results"][0].get("system_info"),
        "lean_file": str(args.out),
        "namespace": args.namespace,
        "shape": {"L": data["L"], "R": data["R"], "num_blocks": len(data["blocks"]),
                  "free_variables": len(data["free"]),
                  "block_sizes": [b["n"] for b in data["blocks"]],
                  "used_psd_factors": data["used_psd_factors"]},
        "y_full": [frac_str(x) for x in data["y"]],
        "reduced_y": [frac_str(x) for x in data["red"]],
        "blocks": block_info,
        "theorems": theorems,
    }
    meta_out.write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"VERIFIER ACCEPTED {manifest_path.name}")
    print(f"emitted {out_path} namespace={args.namespace} blocks={len(data['blocks'])} "
          f"free={len(data['free'])} L={data['L']} R={data['R']} theorems={len(theorems)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
