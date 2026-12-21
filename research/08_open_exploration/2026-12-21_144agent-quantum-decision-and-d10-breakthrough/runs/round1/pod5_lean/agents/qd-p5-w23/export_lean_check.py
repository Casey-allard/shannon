#!/usr/bin/env python3
"""Export a validated Pod-1 rational Farkas/PSD certificate into the Lean schema.

Pipeline
--------
1. Load a canonical ``pod5-rational-cert/1.0`` certificate, or a Pod-1 style
   payload using the documented aliases (``matrix`` for ``A``, ``A_ub`` /
   ``b_ub`` / ``multiplier`` for Farkas data, ``sdp`` for
   ``sdp_infeasibility``, ...).
2. Re-verify it with the exact ``fractions.Fraction`` reference checker
   ``rational_verifier_ref.py``.  Nothing is exported unless the reference
   checker returns PASS.
3. Emit ``ExportedCheck.lean``: the shared Lean schema prelude is extracted
   from the marker block of ``qd-p5-w23.lean`` (so the exported module checks
   exactly the kernel-verified schema definitions), followed by the exported
   rational data as ``(Int, Nat)`` pairs and one ``by decide`` theorem per
   obligation, then ``#print axioms`` for every theorem.
4. With ``--compile`` also run pinned Lean 4.32.2, capture ``compile.log`` /
   ``exit_code.txt``, and write a strict v1.1.0 ``lean_manifest.json`` plus a
   machine-readable ``ExportLeanData.json`` obligation map.

Only exact integer/rational data are handled.  JSON floats are rejected.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

from rational_verifier_ref import (
    SCHEMA,
    CertError,
    exact_ldl_psd,
    frac_str,
    load_json_strict,
    parse_matrix,
    parse_rat,
    parse_vector,
    verify_certificate,
)

TOOL = "export_lean_check.py"
VERSION = "1.0.0"
LEAN_SCHEMA = "pod5-lean-rational-cert/1.0"
BEGIN_MARKER = "-- BEGIN LEAN_SCHEMA_PRELUDE"
END_MARKER = "-- END LEAN_SCHEMA_PRELUDE"


# ---------------------------------------------------------------------------
# Certificate normalization (Pod-1 aliases -> canonical schema)
# ---------------------------------------------------------------------------

def _pick(obj, keys, where):
    for key in keys:
        if key in obj and obj[key] is not None:
            return obj[key]
    raise CertError(f"{where}: expected one of the fields {list(keys)}")


def _normalize_block(block, index):
    where = f"psd_blocks[{index}]"
    if not isinstance(block, dict):
        raise CertError(f"{where}: expected an object")
    out = {}
    out["id"] = block.get("id", block.get("block_id", f"block{index}"))
    out["A"] = _pick(block, ("A", "matrix"), f"{where}.A")
    if "ldl" in block and block["ldl"] is not None:
        out["ldl"] = block["ldl"]
    elif "L" in block and "D" in block:
        out["ldl"] = {"L": block["L"], "D": block["D"]}
    if "cholesky" in block and block["cholesky"] is not None:
        out["cholesky"] = block["cholesky"]
    elif "G" in block and block["G"] is not None:
        out["cholesky"] = {"G": block["G"]}
    return out


def normalize_certificate(raw):
    """Accept canonical and documented Pod-1 alias forms; return canonical."""
    if not isinstance(raw, dict):
        raise CertError("certificate root must be a JSON object")
    out = {
        "schema": SCHEMA,
        "certificate_id": raw.get(
            "certificate_id", raw.get("claim_id", raw.get("id", "pod1-export"))
        ),
    }
    blocks = []
    if "psd_blocks" in raw and raw["psd_blocks"] is not None:
        if not isinstance(raw["psd_blocks"], list):
            raise CertError("psd_blocks must be a list")
        for i, block in enumerate(raw["psd_blocks"]):
            blocks.append(_normalize_block(block, i))
    elif "blocks" in raw and raw["blocks"] is not None:
        if not isinstance(raw["blocks"], list):
            raise CertError("blocks must be a list")
        for i, block in enumerate(raw["blocks"]):
            blocks.append(_normalize_block(block, i))
    if "psd" in raw and raw["psd"] is not None:
        if isinstance(raw["psd"], list):
            for i, block in enumerate(raw["psd"]):
                blocks.append(_normalize_block(block, len(blocks)))
        else:
            blocks.append(_normalize_block(raw["psd"], len(blocks)))
    if blocks:
        out["psd_blocks"] = blocks

    farkas_raw = None
    if "farkas" in raw and raw["farkas"] is not None:
        farkas_raw = raw["farkas"]
    elif "farkas_dual" in raw and raw["farkas_dual"] is not None:
        farkas_raw = raw["farkas_dual"]
    if farkas_raw is not None:
        if not isinstance(farkas_raw, dict):
            raise CertError("farkas must be an object")
        out["farkas"] = {
            "A": _pick(farkas_raw, ("A", "A_ub", "A_ineq"), "farkas.A"),
            "b": _pick(farkas_raw, ("b", "b_ub", "rhs"), "farkas.b"),
            "y": _pick(farkas_raw, ("y", "dual", "multiplier"), "farkas.y"),
        }

    sdp_raw = None
    if "sdp_infeasibility" in raw and raw["sdp_infeasibility"] is not None:
        sdp_raw = raw["sdp_infeasibility"]
    elif "sdp" in raw and raw["sdp"] is not None:
        sdp_raw = raw["sdp"]
    if sdp_raw is not None:
        if not isinstance(sdp_raw, dict):
            raise CertError("sdp_infeasibility must be an object")
        equations = _pick(sdp_raw, ("equations", "constraints"), "sdp.equations")
        ns = {"equations": equations, "y": _pick(sdp_raw, ("y", "dual", "multiplier"), "sdp.y")}
        if "S" in sdp_raw and sdp_raw["S"] is not None:
            ns["S"] = sdp_raw["S"]
        if "S_ldl" in sdp_raw and sdp_raw["S_ldl"] is not None:
            ns["S_ldl"] = sdp_raw["S_ldl"]
        elif "ldl" in sdp_raw and sdp_raw["ldl"] is not None:
            ns["S_ldl"] = sdp_raw["ldl"]
        out["sdp_infeasibility"] = ns

    if not any(k in out for k in ("psd_blocks", "farkas", "sdp_infeasibility")):
        raise CertError("no recognized certificate section to export")
    return out


# ---------------------------------------------------------------------------
# Lean literal emission
# ---------------------------------------------------------------------------

def _sanitize_id(text: str, fallback: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9_]", "_", str(text))
    if not cleaned or not cleaned[0].isalpha():
        cleaned = "b_" + cleaned
    return cleaned or fallback


def q_lit(value: Fraction) -> str:
    return f"({value.numerator}, {value.denominator})"


def mat_lit(mat) -> str:
    return "[" + ", ".join(
        "[" + ", ".join(q_lit(x) for x in row) + "]" for row in mat
    ) + "]"


def vec_lit(vec) -> str:
    return "[" + ", ".join(q_lit(x) for x in vec) + "]"


def diag_matrix(diag):
    n = len(diag)
    return [[diag[i] if i == j else Fraction(0) for j in range(n)] for i in range(n)]


def parse_ldl_payload(payload, where):
    if not isinstance(payload, dict) or "L" not in payload or "D" not in payload:
        raise CertError(f"{where}: expected an ldl object with L and D")
    l_mat = parse_matrix(payload["L"], f"{where}.L", square=True)
    raw_d = payload["D"]
    if isinstance(raw_d, list) and raw_d and isinstance(raw_d[0], list):
        d_mat = parse_matrix(raw_d, f"{where}.D", square=True)
        n = len(d_mat)
        for i in range(n):
            for j in range(n):
                if i != j and d_mat[i][j] != 0:
                    raise CertError(f"{where}.D: off-diagonal entry must be zero")
        diag = [d_mat[i][i] for i in range(n)]
    else:
        diag = parse_vector(raw_d, f"{where}.D")
    return l_mat, diag


def extract_prelude(primary_path: Path):
    text = primary_path.read_text(encoding="utf-8")
    lines = text.splitlines()
    try:
        begin = lines.index(BEGIN_MARKER)
        end = lines.index(END_MARKER)
    except ValueError as exc:
        raise CertError(
            f"markers {BEGIN_MARKER!r}/{END_MARKER!r} not found in {primary_path}"
        ) from exc
    if end <= begin:
        raise CertError("schema prelude markers are out of order")
    return "\n".join(lines[begin + 1:end]).strip("\n")


# ---------------------------------------------------------------------------
# Export builder
# ---------------------------------------------------------------------------

class Exported:
    def __init__(self, namespace: str, prelude: str):
        self.namespace = namespace
        self.prelude = prelude
        self.data_lines = []
        self.theorem_lines = []
        self.theorem_names = []
        self.obligations = []
        self.declarations = []

    def add_def(self, name: str, ty: str, value: str):
        self.declarations.append(name)
        self.data_lines.append(f"def {name} : {ty} :=\n  {value}")

    def add_theorem(self, name: str, proposition: str, obligation: dict):
        full = f"{self.namespace}.{name}"
        self.theorem_names.append(name)
        self.declarations.append(name)
        self.theorem_lines.append(
            f"theorem {name} :\n    {proposition} := by decide"
        )
        obligation = dict(obligation)
        obligation["lean_declaration"] = full
        obligation["lean_proposition"] = proposition
        obligation["lean_proof"] = "by decide"
        obligation["status"] = "emitted"
        self.obligations.append(obligation)
        return full

    def defer(self, obligation: dict, reason: str):
        obligation = dict(obligation)
        obligation["status"] = "deferred"
        obligation["reason"] = reason
        self.obligations.append(obligation)

    def render(self) -> str:
        parts = ["import Init", ""]
        parts.append(f"namespace {self.namespace}")
        parts.append("")
        parts.append(self.prelude)
        parts.append("")
        parts.append("/-! ## Exported rational certificate data -/")
        parts.append("")
        parts.extend(self.data_lines)
        parts.append("")
        parts.append("/-! ## Kernel `decide` obligations -/")
        parts.append("")
        parts.extend(self.theorem_lines)
        parts.append("")
        parts.append("end " + self.namespace)
        parts.append("")
        for name in self.theorem_names:
            parts.append(f"#print axioms {self.namespace}.{name}")
        parts.append("")
        return "\n".join(parts)


def build_export(norm_cert, namespace: str, prelude: str):
    exp = Exported(namespace, prelude)

    # --- PSD blocks -------------------------------------------------------
    for idx, block in enumerate(norm_cert.get("psd_blocks", [])):
        bid = _sanitize_id(block.get("id", f"block{idx}"), f"block{idx}")
        prefix = "exp_" + bid
        where = f"psd_blocks[{idx}]({bid})"
        a_mat = parse_matrix(block["A"], f"{where}.A", square=True)
        n = len(a_mat)
        exp.add_def(f"{prefix}_A", "List (List Q)", mat_lit(a_mat))

        has_ldl = "ldl" in block and block["ldl"] is not None
        has_chol = "cholesky" in block and block["cholesky"] is not None

        if has_ldl:
            l_mat, diag = parse_ldl_payload(block["ldl"], f"{where}.ldl")
            d_mat = diag_matrix(diag)
            exp.add_def(f"{prefix}_L", "List (List Q)", mat_lit(l_mat))
            exp.add_def(f"{prefix}_D", "List (List Q)", mat_lit(d_mat))
            prop = f"ldlValid {n} {prefix}_A {prefix}_L {prefix}_D = true"
            exp.add_theorem(
                f"{prefix}_ldl_valid",
                prop,
                {
                    "obligation_id": f"psd.{bid}.ldl",
                    "certificate_section": where,
                    "kind": "ldl_factorization",
                    "dimension": n,
                    "source": "explicit ldl certificate",
                },
            )
        if has_chol:
            g_raw = block["cholesky"]
            if not isinstance(g_raw, dict) or "G" not in g_raw:
                raise CertError(f"{where}.cholesky: expected object with G")
            g_mat = parse_matrix(g_raw["G"], f"{where}.cholesky.G", square=True)
            if len(g_mat) != n:
                raise CertError(f"{where}.cholesky.G: dimension mismatch")
            exp.add_def(f"{prefix}_G", "List (List Q)", mat_lit(g_mat))
            prop = f"choleskyValid {n} {prefix}_A {prefix}_G = true"
            exp.add_theorem(
                f"{prefix}_cholesky_valid",
                prop,
                {
                    "obligation_id": f"psd.{bid}.cholesky",
                    "certificate_section": where,
                    "kind": "cholesky_factorization",
                    "dimension": n,
                    "source": "explicit cholesky certificate",
                },
            )
        if not has_ldl and not has_chol:
            computed = exact_ldl_psd(a_mat)
            if not computed["psd"]:
                raise CertError(f"{where}: reference checker did not accept PSD")
            if computed["permutation"] != list(range(n)):
                exp.defer(
                    {
                        "obligation_id": f"psd.{bid}.ldl",
                        "certificate_section": where,
                        "kind": "ldl_factorization",
                        "dimension": n,
                    },
                    "computed LDL needs a non-identity symmetric permutation; "
                    "a permutation-soundness lemma is not part of the current Lean prelude",
                )
            else:
                l_mat = [
                    [parse_rat(x, f"{where}.computedL") for x in row]
                    for row in computed["L"]
                ]
                diag = [parse_rat(x, f"{where}.computedD") for x in computed["D"]]
                d_mat = diag_matrix(diag)
                exp.add_def(f"{prefix}_L", "List (List Q)", mat_lit(l_mat))
                exp.add_def(f"{prefix}_D", "List (List Q)", mat_lit(d_mat))
                prop = f"ldlValid {n} {prefix}_A {prefix}_L {prefix}_D = true"
                exp.add_theorem(
                    f"{prefix}_ldl_valid",
                    prop,
                    {
                        "obligation_id": f"psd.{bid}.ldl",
                        "certificate_section": where,
                        "kind": "ldl_factorization",
                        "dimension": n,
                        "source": "synthesized by exact_ldl_psd (permutation identity)",
                    },
                )

    # --- Linear Farkas ----------------------------------------------------
    if "farkas" in norm_cert:
        fk = norm_cert["farkas"]
        a_mat = parse_matrix(fk["A"], "farkas.A")
        b_vec = parse_vector(fk["b"], "farkas.b")
        y_vec = parse_vector(fk["y"], "farkas.y")
        m = len(a_mat)
        n = len(a_mat[0])
        if len(b_vec) != m or len(y_vec) != m:
            raise CertError("farkas: b/y length must match number of rows")
        exp.add_def("expFarkas_A", "List (List Q)", mat_lit(a_mat))
        exp.add_def("expFarkas_b", "List Q", vec_lit(b_vec))
        exp.add_def("expFarkas_y", "List Q", vec_lit(y_vec))
        prop = "farkasValid %d %d expFarkas_A expFarkas_b expFarkas_y = true" % (m, n)
        exp.add_theorem(
            "expFarkas_valid",
            prop,
            {
                "obligation_id": "farkas.linear_infeasibility",
                "certificate_section": "farkas",
                "kind": "linear_farkas",
                "dimension": [m, n],
                "source": "explicit rational A, b, y",
            },
        )

    # --- SDP infeasibility ------------------------------------------------
    if "sdp_infeasibility" in norm_cert:
        sdp = norm_cert["sdp_infeasibility"]
        equations = sdp["equations"]
        y_vec = parse_vector(sdp["y"], "sdp_infeasibility.y")
        if len(y_vec) != len(equations):
            raise CertError("sdp_infeasibility: y length must match equation count")
        mats = []
        b_vec = []
        n = None
        for i, eq in enumerate(equations):
            if not isinstance(eq, dict) or "A" not in eq or "b" not in eq:
                raise CertError(f"sdp_infeasibility.equations[{i}]: needs A and b")
            a_i = parse_matrix(eq["A"], f"sdp_infeasibility.equations[{i}].A", square=True)
            if n is None:
                n = len(a_i)
            elif len(a_i) != n:
                raise CertError(f"sdp_infeasibility.equations[{i}].A: dimension mismatch")
            mats.append(a_i)
            b_vec.append(parse_rat(eq["b"], f"sdp_infeasibility.equations[{i}].b"))
        s_calc = [[Fraction(0) for _ in range(n)] for _ in range(n)]
        for coeff, a_i in zip(y_vec, mats):
            for r in range(n):
                for c in range(n):
                    s_calc[r][c] += coeff * a_i[r][c]
        if "S" in sdp and sdp["S"] is not None:
            s_mat = parse_matrix(sdp["S"], "sdp_infeasibility.S", square=True)
            if s_mat != s_calc:
                raise CertError("sdp_infeasibility.S does not equal sum_i y_i A_i")
        else:
            s_mat = s_calc

        if "S_ldl" in sdp and sdp["S_ldl"] is not None:
            sl_mat, sdiag = parse_ldl_payload(sdp["S_ldl"], "sdp_infeasibility.S_ldl")
            if len(sl_mat) != n:
                raise CertError("sdp_infeasibility.S_ldl: dimension mismatch")
            s_ldl_ok = True
        else:
            computed = exact_ldl_psd(s_mat)
            s_ldl_ok = computed["psd"] and computed["permutation"] == list(range(n))
            if s_ldl_ok:
                sl_mat = [
                    [parse_rat(x, "sdp.computedL") for x in row] for row in computed["L"]
                ]
                sdiag = [parse_rat(x, "sdp.computedD") for x in computed["D"]]
            else:
                sl_mat, sdiag = None, None

        for i, a_i in enumerate(mats):
            exp.add_def(f"expSdp_A{i}", "List (List Q)", mat_lit(a_i))
        exp.add_def(
            "expSdp_As",
            "List (List (List Q))",
            "[" + ", ".join(f"expSdp_A{i}" for i in range(len(mats))) + "]",
        )
        exp.add_def("expSdp_b", "List Q", vec_lit(b_vec))
        exp.add_def("expSdp_y", "List Q", vec_lit(y_vec))
        exp.add_def("expSdp_S", "List (List Q)", mat_lit(s_mat))
        if s_ldl_ok:
            exp.add_def("expSdp_SL", "List (List Q)", mat_lit(sl_mat))
            exp.add_def("expSdp_SD", "List (List Q)", mat_lit(diag_matrix(sdiag)))
            prop = (
                "sdpInfeasibleValid %d expSdp_As expSdp_b expSdp_y expSdp_S "
                "expSdp_SL expSdp_SD = true" % n
            )
            exp.add_theorem(
                "expSdp_infeasible_valid",
                prop,
                {
                    "obligation_id": "sdp_infeasibility.farkas",
                    "certificate_section": "sdp_infeasibility",
                    "kind": "sdp_infeasibility",
                    "dimension": n,
                    "source": "explicit equations, y, S, S_ldl",
                },
            )
        else:
            exp.defer(
                {
                    "obligation_id": "sdp_infeasibility.farkas",
                    "certificate_section": "sdp_infeasibility",
                    "kind": "sdp_infeasibility",
                    "dimension": n,
                },
                "no rational S_ldl with identity permutation available; "
                "supply S_ldl in the certificate to export this obligation",
            )
    return exp


# ---------------------------------------------------------------------------
# Lean compile and strict v1.1.0 manifest
# ---------------------------------------------------------------------------

_AXIOM_NONE_RE = re.compile(r"^'(?P<name>[^']+)' does not depend on any axioms[ \t]*$")
_AXIOM_DEP_RE = re.compile(
    r"^'(?P<name>[^']+)' depends on axioms: \[(?P<body>[^\]]*)\][ \t]*$"
)


def parse_axioms_log(text: str):
    parsed = {}
    for line in text.splitlines():
        m = _AXIOM_NONE_RE.match(line.strip())
        if m:
            parsed[m.group("name")] = []
            continue
        m = _AXIOM_DEP_RE.match(line.strip())
        if m:
            body = m.group("body").strip()
            parsed[m.group("name")] = [
                tok.strip() for tok in body.split(",") if tok.strip()
            ] if body else []
    return parsed


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compile_and_manifest(exp: Exported, out_dir: Path, lean_bin: str, certificate_id: str):
    source_path = out_dir / "ExportedCheck.lean"
    proc = subprocess.run(
        [lean_bin, source_path.name],
        cwd=str(out_dir),
        capture_output=True,
        text=True,
    )
    log = (proc.stdout or "") + (proc.stderr or "")
    (out_dir / "compile.log").write_text(log, encoding="utf-8")
    (out_dir / "exit_code.txt").write_text(str(proc.returncode) + "\n", encoding="utf-8")
    parsed = parse_axioms_log(log)
    full_names = [f"{exp.namespace}.{n}" for n in exp.theorem_names]
    axioms = {name: sorted(parsed.get(name, [])) for name in full_names}
    missing = [name for name in full_names if name not in parsed]
    manifest = {
        "manifest_kind": "lean_module",
        "claim_id": "pod5r1-qd-p5-w23-export-" + certificate_id,
        "files": [
            {
                "path": source_path.name,
                "sha256": sha256_file(source_path),
                "declarations": full_names,
            }
        ],
        "lean": {
            "version": "4.32.2",
            "exit_code": proc.returncode,
            "log_path": "compile.log",
            "command": [lean_bin, source_path.name],
        },
        "axioms": axioms,
    }
    (out_dir / "lean_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return {
        "returncode": proc.returncode,
        "parsed_axioms": parsed,
        "missing_axiom_lines": missing,
        "log": log,
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Export a validated rational certificate into the Lean decide-check schema"
    )
    parser.add_argument("--in", dest="inp", default="example_certificate.json")
    parser.add_argument("--out-dir", default="export_demo")
    parser.add_argument("--namespace", default="Pod5Export")
    parser.add_argument(
        "--prelude-from",
        default=str(Path(__file__).resolve().with_name("qd-p5-w23.lean")),
    )
    parser.add_argument("--compile", action="store_true")
    parser.add_argument("--lean-bin", default="/opt/homebrew/bin/lean")
    args = parser.parse_args(argv)

    in_path = Path(args.inp)
    try:
        raw = load_json_strict(in_path)
        norm = normalize_certificate(raw)
    except (CertError, OSError, json.JSONDecodeError) as exc:
        print(f"EXPORT FAIL: cannot normalize {in_path}: {exc}")
        return 1

    report = verify_certificate(norm, source=str(in_path))
    print(f"reference_verifier: {report['status']} certificate={report.get('certificate_id')}")
    if report["status"] != "PASS":
        for label, sec in sorted(report.get("sections", {}).items()):
            print(f"  {sec.get('status')} {label}: {sec.get('reason', '')}")
        if report.get("error"):
            print(f"  ERROR {report['error']}")
        print("EXPORT FAIL: reference checker rejected the certificate")
        return 1

    try:
        prelude = extract_prelude(Path(args.prelude_from))
        exp = build_export(norm, args.namespace, prelude)
    except (CertError, OSError) as exc:
        print(f"EXPORT FAIL: {exc}")
        return 1

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    lean_source = exp.render()
    (out_dir / "ExportedCheck.lean").write_text(lean_source, encoding="utf-8")

    data = {
        "lean_schema": LEAN_SCHEMA,
        "tool": TOOL,
        "version": VERSION,
        "source_certificate": in_path.name,
        "certificate_id": report.get("certificate_id"),
        "reference_verifier": {
            "tool": report["tool"],
            "version": report["version"],
            "status": report["status"],
            "source_report_schema": report["schema"],
        },
        "namespace": exp.namespace,
        "obligations": exp.obligations,
        "lean_declarations": [
            {"name": f"{exp.namespace}.{name}"} for name in exp.declarations
        ],
    }
    if args.compile:
        result = compile_and_manifest(
            exp, out_dir, args.lean_bin, str(report.get("certificate_id", "export"))
        )
        data["lean_compile"] = {
            "exit_code": result["returncode"],
            "log_path": "compile.log",
            "theorems": len(exp.theorem_names),
            "missing_axiom_lines": result["missing_axiom_lines"],
            "axioms": {
                f"{exp.namespace}.{n}": sorted(
                    result["parsed_axioms"].get(f"{exp.namespace}.{n}", [])
                )
                for n in exp.theorem_names
            },
        }
    (out_dir / "ExportLeanData.json").write_text(
        json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )

    print(f"emitted: {out_dir / 'ExportedCheck.lean'}")
    print(f"obligations: {len(exp.obligations)} " + ", ".join(
        f"{o['obligation_id']}={o['status']}" for o in exp.obligations
    ))
    if args.compile:
        print(f"lean_compile_exit: {result['returncode']}")
        print(f"theorems: {len(exp.theorem_names)}")
        for name in exp.theorem_names:
            full = f"{exp.namespace}.{name}"
            print(f"axioms {full}: {sorted(result['parsed_axioms'].get(full, []))}")
        if result["returncode"] != 0:
            print(result["log"])
            return 1
        if result["missing_axiom_lines"]:
            print(f"EXPORT FAIL: missing #print axioms lines for {result['missing_axiom_lines']}")
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
