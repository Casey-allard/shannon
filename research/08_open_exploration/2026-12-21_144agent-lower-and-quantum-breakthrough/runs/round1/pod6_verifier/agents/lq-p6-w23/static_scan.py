#!/usr/bin/env python3
"""Static red-flag scan of checks/verify_lower_and_quantum.py (read-only).

Prints line-numbered matches for float use, bool/int pitfalls, JSON
NaN acceptance, IO/side-effect surfaces, and nondeterminism surfaces;
plus an AST overview of top-level functions and argparse options.
"""
from __future__ import annotations

import ast
import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
VERIFIER = Path(os.environ.get("LQ_VERIFIER_PATH", str(HERE.parents[4] / "checks" / "verify_lower_and_quantum.py")))

PATTERNS = {
    "float_use": r"\bfloat\s*\(|\bmath\.sqrt\b|\bmath\.cos\b|\bmath\.pi\b|\bnp\.|\bnumpy\b|\bscipy\b|\bmath\.isclose\b|\bmath\.fabs\b|\bround\s*\(|\*\*\s*0\.5\b|\b1e-[0-9]+\b|\b1e[0-9]+\b",
    "fraction_use": r"\bFraction\b|fractions",
    "int_check": r"isinstance\([^)]*\bint\b",
    "json_parse": r"json\.loads?\s*\(|json\.load\s*\(|parse_constant|parse_float|parse_int",
    "io_write": r"write_text\s*\(|write_bytes\s*\(|open\s*\([^)]*['\"][wax]|\bunlink\s*\(|\bremove\s*\(|\brmtree\s*\(|\bmkdir\s*\(|\brename\s*\(|shutil\.|tempfile|NamedTemporaryFile|mkstemp",
    "symlink_path": r"\.resolve\s*\(|is_symlink|readlink|\.is_file\s*\(|\.exists\s*\(",
    "subprocess": r"subprocess|os\.system|runpy|exec\s*\(|eval\s*\(",
    "nondeterminism": r"\btime\s*\.|\bdatetime\b|\brandom\b|\buuid\b|\bhash\s*\(|\bset\s*\(|\.items\s*\(\)|\.keys\s*\(\)|os\.environ|getenv",
    "exceptions": r"except\s+|raise\s+|sys\.exit|SystemExit|argparse|add_argument",
    "warnings": r"filterwarnings|simplefilter|warnings\.",
    "selftest_markers": r"selftest|self_test|duplicate|near.?conflict|non.?independent|axiom|wrong.?denom",
    "todos": r"TODO|FIXME|XXX|HACK|NotImplemented|placeholder|\bpass\b\s*(#.*)?$",
}
SAFE_FLOAT_FUNCS = {"main", "selftest", "run_selftest", "_selftest"}


def main():
    if not VERIFIER.is_file():
        print("verifier missing:", VERIFIER)
        return 0
    src = VERIFIER.read_text(encoding="utf-8", errors="replace")
    lines = src.splitlines()
    out = {"verifier": str(VERIFIER), "lines": len(lines), "sha": None,
           "hits": {k: [] for k in PATTERNS}, "functions": [], "argparse_options": []}
    import hashlib
    out["sha"] = hashlib.sha256(src.encode()).hexdigest()
    for name, pat in PATTERNS.items():
        rx = re.compile(pat)
        for i, line in enumerate(lines, 1):
            if rx.search(line):
                out["hits"][name].append({"line": i, "text": line.strip()[:240]})
    # AST
    try:
        tree = ast.parse(src)
    except SyntaxError as e:
        print("SYNTAX ERROR:", e)
        return 1
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            kind = "class" if isinstance(node, ast.ClassDef) else "def"
            out["functions"].append({"kind": kind, "name": node.name, "line": node.lineno,
                                     "end": getattr(node, "end_lineno", None)})
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                for call in ast.walk(node):
                    if isinstance(call, ast.Call) and isinstance(call.func, ast.Attribute):
                        if call.func.attr == "add_argument":
                            args = []
                            for a in call.args:
                                if isinstance(a, ast.Constant) and isinstance(a.value, str):
                                    args.append(a.value)
                            kws = {}
                            for kw in call.keywords:
                                try:
                                    kws[kw.arg] = ast.literal_eval(kw.value)
                                except Exception:
                                    kws[kw.arg] = "<expr>"
                            out["argparse_options"].append({"line": call.lineno, "args": args, "kwargs": kws})
    # float literal / float() inside functions whose name suggests exact certification
    exactish = re.compile(r"discrete|torus|fraction|conflict|packing|exact|distance|bound|record|witness", re.I)
    exact_float = []
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and exactish.search(node.name):
            for sub in ast.walk(node):
                if isinstance(sub, ast.Constant) and isinstance(sub.value, float):
                    exact_float.append({"func": node.name, "line": sub.lineno, "value": sub.value})
                if isinstance(sub, ast.Call) and isinstance(sub.func, ast.Name) and sub.func.id == "float":
                    exact_float.append({"func": node.name, "line": sub.lineno, "value": "float() call"})
                if isinstance(sub, ast.Call) and isinstance(sub.func, ast.Attribute) and \
                        sub.func.attr in ("isclose", "sqrt", "cos", "fabs", "round"):
                    exact_float.append({"func": node.name, "line": sub.lineno, "value": sub.func.attr + "()"})
    out["float_in_exactish_functions"] = exact_float
    (HERE / "static_scan.json").write_text(__import__("json").dumps(out, indent=1) + "\n", encoding="utf-8")
    print(f"lines={len(lines)} sha={out['sha'][:16]} functions={len(out['functions'])}")
    for k, v in out["hits"].items():
        print(f"== {k}: {len(v)} hits")
        if k in ("float_use", "int_check", "json_parse", "io_write", "nondeterminism", "warnings", "todos"):
            for h in v[:60]:
                print(f"  {h['line']:5d}: {h['text']}")
    print("== functions")
    for f in out["functions"]:
        print(f"  {f['kind']} {f['name']} L{f['line']}-{f['end']}")
    print("== argparse")
    for a in out["argparse_options"]:
        print(" ", a)
    print("== float literals/calls in exact-ish functions:", len(exact_float))
    for e in exact_float[:80]:
        print("  ", e)
    return 0


if __name__ == "__main__":
    sys.exit(main())
