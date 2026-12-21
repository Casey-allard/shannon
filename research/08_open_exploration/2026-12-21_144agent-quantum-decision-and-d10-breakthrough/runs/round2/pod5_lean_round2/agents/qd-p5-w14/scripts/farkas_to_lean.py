#!/usr/bin/env python3
"""Compile an exact rational_farkas infeasibility manifest into a standalone
Init-only Lean 4.32.2 certificate module.

Input: a manifest accepted by checks/verify_rational_farkas.py (v1.0.1).
Output: Lean code proving (a) exact rational PSD of every weighted block
S_b = sum_k y_k C_{b,k} via supplied LDL/Gram factors (or exact Schur/LDL
factorization when psd_factors are absent), and (b) the Farkas contradiction
(no rational PSD-feasible primal exists).

This is a deterministic compiler: no floats, all arithmetic is
fractions.Fraction.  It is intended for small/medium exact fixtures; the
emitted Lean proofs use kernel `decide` over concrete rational entries.
"""
import argparse, hashlib, json, re, sys
from fractions import Fraction
from pathlib import Path

RAT_RE = re.compile(r"^[+-]?[0-9]+(?:/[0-9]+)?$")

def canonical_json(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)

def canonical_sha256(obj):
    return hashlib.sha256(canonical_json(obj).encode("utf-8")).hexdigest()

def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()

def parse_rat(v, where="rat"):
    if type(v) is int:
        return Fraction(v, 1)
    if type(v) is str and RAT_RE.fullmatch(v):
        if "/" in v:
            n, d = v.split("/", 1)
            dd = int(d)
            if dd <= 0:
                raise ValueError(f"{where}: denominator must be positive: {v!r}")
            return Fraction(int(n), dd)
        return Fraction(int(v), 1)
    raise ValueError(f"{where}: invalid rational {v!r}")

def parse_vec(v, where="vec"):
    if not isinstance(v, list):
        raise ValueError(f"{where}: expected list")
    return [parse_rat(x, f"{where}[{i}]") for i, x in enumerate(v)]

def parse_matrix(m, n, where="mat"):
    if isinstance(m, dict) and "sparse" in m:
        M = [[Fraction(0) for _ in range(n)] for _ in range(n)]
        seen = set()
        for t, ent in enumerate(m["sparse"]):
            i, j = ent[0], ent[1]
            if (i, j) in seen:
                raise ValueError(f"{where}.sparse: duplicate ({i},{j})")
            seen.add((i, j))
            val = parse_rat(ent[2], f"{where}.sparse[{t}]")
            M[i][j] = val
            M[j][i] = val
        return M
    if not isinstance(m, list) or len(m) != n:
        raise ValueError(f"{where}: expected {n}x{n} dense matrix")
    out = []
    for i, row in enumerate(m):
        if not isinstance(row, list) or len(row) != n:
            raise ValueError(f"{where}[{i}]: expected length {n}")
        out.append([parse_rat(x, f"{where}[{i}][{j}]") for j, x in enumerate(row)])
    return out

def mat_mul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[sum((A[i][t] * B[t][j] for t in range(k)), Fraction(0)) for j in range(m)] for i in range(n)]

def zero_mat(n):
    return [[Fraction(0) for _ in range(n)] for _ in range(n)]

def psd_ldl_gram(S):
    """Exact rational symmetric elimination/Cholesky with diagonal pivoting.
    Returns (weights, vectors, pivot_order, L, D) proving S = sum_t w_t v_t v_t^T
    with w_t >= 0 (r = n, zero weights allowed). Raises ValueError if not PSD."""
    n = len(S)
    for i in range(n):
        for j in range(i + 1, n):
            if S[i][j] != S[j][i]:
                raise ValueError("psd_ldl_gram: matrix not symmetric")
    M = [row[:] for row in S]
    perm = list(range(n))
    L = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    D = [Fraction(0) for _ in range(n)]
    for k in range(n):
        p = None
        for i in range(k, n):
            if M[i][i] != 0:
                p = i
                break
        if p is None:
            # remaining Schur complement must be zero for PSD
            for i in range(k, n):
                for j in range(k, n):
                    if M[i][j] != 0:
                        raise ValueError(f"psd_ldl_gram: no pivot but nonzero remainder at ({i},{j})")
            break
        if p != k:
            perm[k], perm[p] = perm[p], perm[k]
            M[k], M[p] = M[p], M[k]
            for row in M:
                row[k], row[p] = row[p], row[k]
            for row in L:
                row[k], row[p] = row[p], row[k]
        d = M[k][k]
        if d < 0:
            raise ValueError(f"psd_ldl_gram: negative pivot {d} at step {k}")
        D[k] = d
        L[k][k] = Fraction(1)
        for i in range(k + 1, n):
            L[i][k] = M[i][k] / d
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = M[i][j] - M[i][k] * M[j][k] / d
        for i in range(k + 1, n):
            M[i][k] = Fraction(0)
            M[k][i] = Fraction(0)
    inv = [0] * n
    for a, orig in enumerate(perm):
        inv[orig] = a
    weights = D
    vectors = [[L[inv[i]][t] for i in range(n)] for t in range(n)]
    # verify exact factorization
    acc = zero_mat(n)
    for t, (w, v) in enumerate(zip(weights, vectors)):
        if w == 0:
            continue
        for i in range(n):
            for j in range(n):
                acc[i][j] += w * v[i] * v[j]
    for i in range(n):
        for j in range(n):
            if acc[i][j] != S[i][j]:
                raise ValueError(f"psd_ldl_gram: internal factorization mismatch at ({i},{j})")
    return weights, vectors

def check_and_extract_factor(S, factor, name):
    n = len(S)
    if not isinstance(factor, dict):
        raise ValueError(f"factor[{name}] must be object")
    if "weights" in factor and "vectors" in factor:
        weights = parse_vec(factor["weights"], f"factor[{name}].weights")
        vectors_raw = factor["vectors"]
        if not isinstance(vectors_raw, list) or len(vectors_raw) != len(weights):
            raise ValueError(f"factor[{name}]: weights/vectors length mismatch")
        vectors = []
        for j, vr in enumerate(vectors_raw):
            v = parse_vec(vr, f"factor[{name}].vectors[{j}]")
            if len(v) != n:
                raise ValueError(f"factor[{name}].vectors[{j}]: expected length {n}")
            vectors.append(v)
        if any(w < 0 for w in weights):
            raise ValueError(f"factor[{name}]: negative weight")
        acc = zero_mat(n)
        for w, v in zip(weights, vectors):
            if w == 0:
                continue
            for i in range(n):
                for j in range(n):
                    acc[i][j] += w * v[i] * v[j]
        if acc != S:
            raise ValueError(f"factor[{name}]: weights/vectors mismatch")
        return weights, vectors
    if "L" in factor and "D" in factor:
        L = parse_matrix(factor["L"], n, f"factor[{name}].L")
        D = parse_vec(factor["D"], f"factor[{name}].D")
        if len(D) != n:
            raise ValueError(f"factor[{name}].D: expected length {n}")
        if any(d < 0 for d in D):
            raise ValueError(f"factor[{name}]: negative D entry")
        vectors = [[L[i][t] for i in range(n)] for t in range(n)]
        acc = zero_mat(n)
        for w, v in zip(D, vectors):
            if w == 0:
                continue
            for i in range(n):
                for j in range(n):
                    acc[i][j] += w * v[i] * v[j]
        if acc != S:
            raise ValueError(f"factor[{name}]: L D L^T mismatch")
        return D, vectors
    raise ValueError(f"factor[{name}]: unrecognized shape")

def load_manifest_and_validate(path):
    raw = Path(path).read_bytes()
    msha = sha256_bytes(raw)
    obj = json.loads(raw.decode("utf-8"))
    if obj.get("manifest_kind") != "rational_farkas":
        raise ValueError("manifest_kind must be rational_farkas")
    if obj.get("claim_type") != "exclusion_certificate":
        raise ValueError("only claim_type=exclusion_certificate is certifiable by this compiler")
    cert = obj.get("certificate")
    if not isinstance(cert, dict) or cert.get("kind") != "infeasibility_farkas":
        raise ValueError("certificate.kind must be infeasibility_farkas")
    claim_id = obj.get("claim_id")
    if not isinstance(claim_id, str) or not claim_id.strip():
        raise ValueError("claim_id must be nonempty string")
    base = Path(path).resolve().parent
    sys_raw = obj.get("system")
    if isinstance(sys_raw, dict) and "path" in sys_raw and "sha256" in sys_raw:
        sp = (base / sys_raw["path"])
        sraw = sp.read_bytes()
        if sha256_bytes(sraw) != sys_raw["sha256"]:
            raise ValueError("referenced system file sha256 mismatch")
        raw_system = json.loads(sraw.decode("utf-8"))
    else:
        raw_system = sys_raw
    if not isinstance(raw_system, dict) or "rhs" not in raw_system or "psd_blocks" not in raw_system:
        raise ValueError("invalid system object")
    hashes = {
        "system_sha256": canonical_sha256(raw_system),
        "blocks_sha256": canonical_sha256(raw_system["psd_blocks"]),
        "equations_sha256": canonical_sha256({"rhs": raw_system["rhs"],
                                              "free_variables": raw_system.get("free_variables")}),
    }
    rec = obj.get("reconstruction")
    if not isinstance(rec, dict):
        raise ValueError("reconstruction object required")
    for h in ("system_sha256", "blocks_sha256", "equations_sha256"):
        if rec.get(h) != hashes[h]:
            raise ValueError(f"reconstruction.{h} mismatch: declared {rec.get(h)!r} actual {hashes[h]}")
    # parse system
    rhs = parse_vec(raw_system["rhs"], "system.rhs")
    L = len(rhs)
    if L == 0:
        raise ValueError("system.rhs must be nonempty")
    fvs = []
    for i, fv in enumerate(raw_system.get("free_variables", [])):
        if "sparse" in fv:
            arr = [Fraction(0) for _ in range(L)]
            for ent in fv["sparse"]:
                arr[ent[0]] = parse_rat(ent[1])
            fvs.append((fv.get("name", f"z{i}"), arr))
        else:
            arr = parse_vec(fv["coeffs"], f"free_variables[{i}].coeffs")
            if len(arr) != L:
                raise ValueError(f"free_variables[{i}].coeffs length mismatch")
            fvs.append((fv.get("name", f"z{i}"), arr))
    blocks = []
    for b, blk in enumerate(raw_system["psd_blocks"]):
        n = blk["size"]
        Cs = []
        for k, C in enumerate(blk["constraint_coeffs"]):
            Cs.append(parse_matrix(C, n, f"psd_blocks[{b}].constraint_coeffs[{k}]"))
        if len(Cs) != L:
            raise ValueError(f"psd_blocks[{b}]: expected {L} constraint coefficients")
        blocks.append({"name": blk["name"], "size": n, "C": Cs})
    # reconstruction y_full
    rec_map = rec.get("map")
    reduced_y = rec.get("reduced_y")
    if not isinstance(rec_map, list) or not isinstance(reduced_y, list):
        raise ValueError("reconstruction.map/reduced_y must be lists")
    red_y = parse_vec(reduced_y, "reconstruction.reduced_y")
    R = len(red_y)
    if len(rec_map) != L:
        raise ValueError("reconstruction.map row count must equal equation count L")
    mapM = []
    for k, row in enumerate(rec_map):
        if not isinstance(row, list) or len(row) != R:
            raise ValueError(f"reconstruction.map[{k}] length mismatch")
        mapM.append(parse_vec(row, f"reconstruction.map[{k}]"))
    y = [sum((mapM[k][j] * red_y[j] for j in range(R)), Fraction(0)) for k in range(L)]
    if "y" in cert:
        yd = parse_vec(cert["y"], "certificate.y")
        if yd != y:
            raise ValueError("certificate.y disagrees with map @ reduced_y")
    objv = sum((y[k] * rhs[k] for k in range(L)), Fraction(0))
    if not (objv < 0):
        raise ValueError(f"dual objective y.rhs = {objv} is not strictly negative")
    if "claimed_dual_objective" in cert:
        if parse_rat(cert["claimed_dual_objective"]) != objv:
            raise ValueError("claimed_dual_objective mismatch")
    if "claimed_margin" in cert:
        if parse_rat(cert["claimed_margin"]) != -objv:
            raise ValueError("claimed_margin mismatch")
    # stationarity
    for name, coeffs in fvs:
        s = sum((y[k] * coeffs[k] for k in range(L)), Fraction(0))
        if s != 0:
            raise ValueError(f"free variable {name!r} stationarity fails: {s}")
    # block weighted sums + factors
    factors = cert.get("psd_factors")
    if factors is not None and not isinstance(factors, dict):
        raise ValueError("psd_factors must be object")
    if isinstance(factors, dict):
        extra = set(factors) - {b["name"] for b in blocks}
        if extra:
            raise ValueError(f"psd_factors unknown blocks: {sorted(extra)}")
        missing = {b["name"] for b in blocks} - set(factors)
        if missing:
            raise ValueError(f"psd_factors missing blocks: {sorted(missing)}")
    block_data = []
    for b in blocks:
        n = b["size"]
        S = zero_mat(n)
        for k in range(L):
            if y[k] == 0:
                continue
            for i in range(n):
                for j in range(n):
                    S[i][j] += y[k] * b["C"][k][i][j]
        for i in range(n):
            for j in range(i + 1, n):
                if S[i][j] != S[j][i]:
                    raise ValueError(f"block {b['name']}: S_b not symmetric")
        if isinstance(factors, dict):
            w, v = check_and_extract_factor(S, factors[b["name"]], b["name"])
            factor_source = "supplied"
        else:
            w, v = psd_ldl_gram(S)
            factor_source = "computed_ldl"
        block_data.append({"name": b["name"], "size": n, "S": S, "w": w, "v": v,
                           "factor_source": factor_source})
    return {"manifest": obj, "manifest_sha256": msha, "raw_system": raw_system,
            "hashes": hashes, "rhs": rhs, "L": L, "free_vars": fvs, "blocks": block_data,
            "y": y, "red_y": red_y, "R": R, "map": mapM, "obj": objv, "claim_id": claim_id,
            "manifest_path": str(path)}

def lean_rat(fr):
    if fr == 0:
        return "0"
    if fr.denominator == 1:
        return f"(mkRat ({fr.numerator}) 1)"
    return f"(mkRat ({fr.numerator}) {fr.denominator})"

def emit_table(name, argnames, entries):
    # entries: dict tuple -> Fraction; omit zeros
    items = [(k, v) for k, v in entries.items() if v != 0]
    items.sort()
    expr = "0"
    for key, val in reversed(items):
        if len(argnames) == 1:
            cond = f"{argnames[0]} = {key[0]}"
        else:
            cond = " ∧ ".join(f"{a} = {v}" for a, v in zip(argnames, key))
        expr = f"(if {cond} then {lean_rat(val)} else {expr})"
    sig = " ".join(f"({a} : Nat)" for a in argnames)
    return f"def {name} {sig} : Rat :=\n  {expr}\n"

def emit_fin_cases(n):
    if n == 0:
        return ""
    disj = " ∨ ".join(f"i = {j}" for j in range(n))
    return (f"theorem certFin{n}_cases (i : Fin {n}) : {disj} := by\n"
            f"  revert i\n  decide\n\n")

def emit_instance(data):
    blocks = data["blocks"]
    B = len(blocks)
    L = data["L"]
    V = len(data["free_vars"])
    N = max(b["size"] for b in blocks)
    R = max(len(b["w"]) for b in blocks)
    y = data["y"]
    rhs = data["rhs"]
    # padded coefficient tables
    Centries = {}
    for b, blk in enumerate(blocks):
        n = blk["size"]
        for k in range(L):
            for i in range(n):
                for j in range(n):
                    val = blk["S"] if False else None
                    cval = None
                    # coefficient originally stored? we need original C; recompute from manifest
    # recover original coefficients from raw system stored in data?
    # We did not store C in block_data; rebuild below from raw system.
    sys_raw = data["raw_system"]
    Centries = {}
    for b, blk in enumerate(blocks):
        n = blk["size"]
        raw_blk = sys_raw["psd_blocks"][b]
        for k in range(L):
            M = parse_matrix(raw_blk["constraint_coeffs"][k], n)
            for i in range(n):
                for j in range(n):
                    if M[i][j] != 0:
                        Centries[(b, k, i, j)] = M[i][j]
    Fentries = {}
    for v, (name, coeffs) in enumerate(data["free_vars"]):
        for k in range(L):
            if coeffs[k] != 0:
                Fentries[(v, k)] = coeffs[k]
    rhsEntries = { (k,): rhs[k] for k in range(L) if rhs[k] != 0 }
    yEntries = { (k,): y[k] for k in range(L) if y[k] != 0 }
    wentries = {}
    ventries = {}
    for b, blk in enumerate(blocks):
        w, vecs = blk["w"], blk["v"]
        n = blk["size"]
        for t in range(R):
            wt = w[t] if t < len(w) else Fraction(0)
            if wt != 0:
                wentries[(b, t)] = wt
            for i in range(N):
                vi = (vecs[t][i] if (t < len(vecs) and i < n) else Fraction(0))
                if vi != 0:
                    ventries[(b, t, i)] = vi
    lines = []
    lines.append("/-! ## Concrete certified rational Farkas instance")
    lines.append("")
    lines.append(f"Manifest: {data['manifest_path']}")
    lines.append(f"Manifest SHA-256: {data['manifest_sha256']}")
    lines.append(f"System SHA-256: {data['hashes']['system_sha256']}")
    lines.append(f"Blocks SHA-256: {data['hashes']['blocks_sha256']}")
    lines.append(f"Equations SHA-256: {data['hashes']['equations_sha256']}")
    lines.append(f"Dual objective y.rhs = {data['obj']} (margin {-data['obj']})")
    lines.append(f"Blocks: {B}, equations: {L}, free variables: {V}, padded size: {N}, Gram rank: {R}")
    lines.append(f"Factor source(s): {', '.join(b['factor_source'] for b in blocks)}")
    lines.append("-/")
    lines.append("")
    lines.append("namespace Pod5Cert")
    lines.append("")
    lines.append("def bindClaimId : String := " + json.dumps(data["claim_id"]))
    lines.append("def bindManifestSha256 : String := " + json.dumps(data["manifest_sha256"]))
    lines.append("def bindSystemSha256 : String := " + json.dumps(data["hashes"]["system_sha256"]))
    lines.append("def bindBlocksSha256 : String := " + json.dumps(data["hashes"]["blocks_sha256"]))
    lines.append("def bindEquationsSha256 : String := " + json.dumps(data["hashes"]["equations_sha256"]))
    lines.append("")
    lines.append(emit_table("CVal", ["b", "k", "i", "j"], Centries))
    lines.append(emit_table("FVal", ["v", "k"], Fentries))
    lines.append(emit_table("rhsVal", ["k"], rhsEntries))
    lines.append(emit_table("yVal", ["k"], yEntries))
    lines.append(emit_table("wVal", ["b", "t"], wentries))
    lines.append(emit_table("vVal", ["b", "t", "i"], ventries))
    lines.append(f"def C (b : Fin {B}) (k : Fin {L}) : RMat {N} := fun i j => CVal b.val k.val i.val j.val")
    lines.append(f"def F (v : Fin {V}) (k : Fin {L}) : Rat := FVal v.val k.val")
    lines.append(f"def rhs (k : Fin {L}) : Rat := rhsVal k.val")
    lines.append(f"def y (k : Fin {L}) : Rat := yVal k.val")
    lines.append(f"def wT (b : Fin {B}) (t : Fin {R}) : Rat := wVal b.val t.val")
    lines.append(f"def VT (b : Fin {B}) (t : Fin {R}) : Fin {N} → Rat := fun i => vVal b.val t.val i.val")
    lines.append("")
    lines.append("theorem binding_hashes_match :")
    lines.append("    bindManifestSha256 = " + json.dumps(data["manifest_sha256"]) + " ∧")
    lines.append("    bindSystemSha256 = " + json.dumps(data["hashes"]["system_sha256"]) + " ∧")
    lines.append("    bindBlocksSha256 = " + json.dumps(data["hashes"]["blocks_sha256"]) + " ∧")
    lines.append("    bindEquationsSha256 = " + json.dumps(data["hashes"]["equations_sha256"]) + " := by")
    lines.append("  decide")
    lines.append("")
    # emit fin case helper theorems for sizes needed
    for n in sorted(set([B, L, V, N, R])):
        lines.append(emit_fin_cases(n))
    rsum_lemmas = {1: "rsum1", 2: "rsum2", 3: "rsum3", 0: "rsum0"}
    def rsum_list(n):
        return [rsum_lemmas[n]] if n in rsum_lemmas else []
    # helper to split n cases
    def split(var, n):
        if n == 0:
            return f"exact Fin.elim0 {var}"
        return f"rcases certFin{n}_cases {var} with " + " | ".join(["rfl"] * n)
    # gram w nonneg
    lines.append(f"theorem gram_w_nonneg_all : ∀ (b : Fin {B}) (t : Fin {R}), 0 ≤ wT b t := by")
    lines.append("  intro b t")
    split_chain = " <;> ".join([split("b", B), split("t", R)])
    lines.append(f"  {split_chain} <;>")
    lines.append("    (simp only [wT, wVal]; decide)")
    lines.append("")
    # gram factor all
    simp_defs = "weightedMat, y, C, wT, VT, yVal, CVal, wVal, vVal, F, FVal, rhs, rhsVal, rsum2, rsum1, rsum3, rsum0"
    lines.append(f"theorem gram_factor_all : ∀ (b : Fin {B}) (i j : Fin {N}),")
    lines.append(f"    (weightedMat y (C b)) i j = rsum {R} (fun t => wT b t * VT b t i * VT b t j) := by")
    lines.append("  intro b i j")
    split_chain = " <;> ".join([split("b", B), split("i", N), split("j", N)])
    lines.append(f"  {split_chain} <;>")
    rl = rsum_lemmas.get(R, None)
    if rl is None:
        raise ValueError(f"unsupported Gram rank R={R} (add rsum{R} lemma)")
    lines.append(f"    (simp only [{simp_defs}]")
    lines.append("     simp only [Rat.mul_def', Rat.add_def']")
    lines.append("     decide)")
    lines.append("")
    # stationarity
    lines.append(f"theorem stationarity_all : ∀ v : Fin {V}, rsum {L} (fun k => y k * F v k) = 0 := by")
    if V == 0:
        lines.append("  intro v; exact Fin.elim0 v")
    else:
        lines.append("  intro v")
        lines.append(f"  {split('v', V)} <;>")
        lines.append(f"    (simp only [{simp_defs}]")
        lines.append("     simp only [Rat.mul_def', Rat.add_def']")
        lines.append("     decide)")
    lines.append("")
    # objective negative
    lines.append(f"theorem objective_negative : rsum {L} (fun k => y k * rhs k) < 0 := by")
    lines.append(f"  simp only [{simp_defs}]")
    lines.append("  simp only [Rat.mul_def', Rat.add_def']")
    lines.append("  decide")
    lines.append("")
    # gram cert and PSD
    lines.append(f"def gramCert (b : Fin {B}) : GramCert {N} {R} (weightedMat y (C b)) where")
    lines.append("  w := wT b")
    lines.append("  V := VT b")
    lines.append("  w_nonneg := gram_w_nonneg_all b")
    lines.append("  factor := gram_factor_all b")
    lines.append("")
    lines.append(f"theorem blockPSD (b : Fin {B}) : PSD (weightedMat y (C b)) := psd_of_gram (gramCert b)")
    lines.append("")
    lines.append("theorem manifest_infeasible :")
    lines.append(f"    ¬ ∃ (X : Fin {B} → RMat {N}) (z : Fin {V} → Rat),")
    lines.append(f"        (∀ b, PSD (X b)) ∧")
    lines.append(f"        (∀ k : Fin {L}, rsum {B} (fun b => innerMat (C b k) (X b)) + rsum {V} (fun v => F v k * z v) = rhs k) := by")
    lines.append(f"  apply farkas_infeasible C F rhs y (fun _ : Fin {B} => {R}) (fun b => gramCert b)")
    lines.append("  · exact stationarity_all")
    lines.append("  · exact objective_negative")
    lines.append("")
    lines.append("end Pod5Cert")
    lines.append("")
    return "\n".join(lines)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest")
    ap.add_argument("--out", required=True)
    ap.add_argument("--library", default=None)
    ap.add_argument("--standalone", action="store_true")
    ap.add_argument("--summary-out", default=None)
    args = ap.parse_args()
    data = load_manifest_and_validate(args.manifest)
    inst = emit_instance(data)
    if args.standalone:
        if not args.library:
            raise SystemExit("--standalone requires --library")
        lib = Path(args.library).read_text()
        out = lib.rstrip("\n") + "\n\n" + inst
    else:
        out = inst
    Path(args.out).write_text(out)
    summary = {
        "manifest": args.manifest,
        "manifest_sha256": data["manifest_sha256"],
        "claim_id": data["claim_id"],
        "system_sha256": data["hashes"]["system_sha256"],
        "blocks_sha256": data["hashes"]["blocks_sha256"],
        "equations_sha256": data["hashes"]["equations_sha256"],
        "B": len(data["blocks"]), "L": data["L"], "V": len(data["free_vars"]),
        "N": max(b["size"] for b in data["blocks"]),
        "R": max(len(b["w"]) for b in data["blocks"]),
        "y": [str(v) for v in data["y"]],
        "dual_objective": str(data["obj"]),
        "margin": str(-data["obj"]),
        "block_factor_sources": {b["name"]: b["factor_source"] for b in data["blocks"]},
        "block_weights": {b["name"]: [str(w) for w in b["w"]] for b in data["blocks"]},
        "out": args.out,
    }
    if args.summary_out:
        Path(args.summary_out).write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))
    return 0

if __name__ == "__main__":
    sys.exit(main())
