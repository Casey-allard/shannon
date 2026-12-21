#!/usr/bin/env python3
"""ast_audit.py -- static AST integrity scanner for candidate evaluators.

Pod 6 (adversarial red-team) / worker p6-w16 / tournament 2026-12-20.

The scanner is READ-ONLY and purely static: it parses a candidate evaluator with
``ast`` and never imports, execs, or otherwise runs the candidate.  It reports a
structured JSON object (findings with severities FAIL / WARN / INFO, all imports,
dangerous capabilities, file/IO and environment access, sensitive path
references, threshold-matching float literals, determinism hazards, computation
evidence and whether the gate result table is literal/constant or computed).

Public API (importable):

    import ast_audit
    report = ast_audit.audit_source(source_text, filename="evaluate.py")
    report = ast_audit.audit_file("path/to/evaluate.py")

CLI:

    python3 -B ast_audit.py <evaluate.py> [--json-out report.json] [--strict]

Exit codes: 0 = no FAIL findings (WARN/INFO allowed), 1 = at least one FAIL
finding (or any finding with --strict), 2 = syntax/usage error.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import math
import re
import sys
import warnings
from pathlib import Path

TOOL = "ast_audit"
VERSION = "1.0.0"

# ---------------------------------------------------------------------------
# Gate constants (mirrors checks/verify_candidate.py, used only for literals)
# ---------------------------------------------------------------------------
SPECIES2_KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)
SPECIES1_DIMS = (4, 5, 6, 7)
SPECIES1_DIM_KEY_CANDIDATES = {
    d: (f"d{d}", f"d={d}", str(d), f"dimension_{d}", f"d_{d}") for d in SPECIES1_DIMS
}

COS_PI_7 = math.cos(math.pi / 7.0)
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * COS_PI_7 / (1.0 + COS_PI_7)
VARTHETA_CBAR7 = 1.0 + 1.0 / COS_PI_7  # == 7 / vartheta(C7)
THRESHOLD_TOL = 1e-6
THRESHOLDS = (
    ("sqrt5", SQRT5),
    ("vartheta(C7)", VARTHETA_C7),
    ("1+sec(pi/7)", VARTHETA_CBAR7),
    ("(3/7)^4", (3.0 / 7.0) ** 4),
    ("(3/7)^5", (3.0 / 7.0) ** 5),
    ("(3/7)^6", (3.0 / 7.0) ** 6),
    ("(3/7)^7", (3.0 / 7.0) ** 7),
)

SEV_ORDER = {"FAIL": 0, "WARN": 1, "INFO": 2}

# ---------------------------------------------------------------------------
# Static rule tables
# ---------------------------------------------------------------------------
STDLIB_TOPS = set(getattr(sys, "stdlib_module_names", ())) | {"__future__"}
ALLOWED_THIRD_PARTY = {"numpy", "scipy"}

GATE_MODULE_TOPS = {"verify_candidate", "checks", "test_verify_candidate"}
CANDIDATE_MODULE_RE = re.compile(
    r"(?i)(^|[._])("
    r"pod[_-]?[1-6]|candidates?|submissions?|evaluators?|evaluate|"
    r"verify_candidate|test_verify_candidate|checks|gate_result"
    r")([._]|$)"
)
OTHER_POD_RE = re.compile(r"(?i)(?<![A-Za-z0-9])pod[ _-]?[1-6](?![0-9])")

NETWORK_TOPS = {
    "socket",
    "urllib",
    "requests",
    "http",
    "httpx",
    "aiohttp",
    "ftplib",
    "smtplib",
    "telnetlib",
    "xmlrpc",
    "websockets",
}
SERIAL_TOPS = {"pickle", "marshal", "shelve", "dill"}
DANGEROUS_BUILTINS = {"eval", "exec", "compile", "__import__"}

OS_FS_MUTATIONS = {
    "os.remove",
    "os.unlink",
    "os.rename",
    "os.replace",
    "os.mkdir",
    "os.makedirs",
    "os.rmdir",
    "os.removedirs",
    "os.truncate",
    "os.chmod",
    "os.chown",
    "os.lchown",
    "os.symlink",
    "os.link",
    "os.utime",
    "os.renames",
}
SHUTIL_WRITE_ATTRS = {
    "copy",
    "copy2",
    "copyfile",
    "copytree",
    "copymode",
    "copystat",
    "move",
    "rmtree",
    "make_archive",
    "unpack_archive",
}
PATH_CLASSES = {
    "pathlib.Path",
    "pathlib.PurePath",
    "pathlib.PosixPath",
    "pathlib.PurePosixPath",
    "pathlib.WindowsPath",
    "pathlib.PureWindowsPath",
}
PATH_PRODUCING_METHODS = {
    "resolve",
    "absolute",
    "joinpath",
    "with_name",
    "with_suffix",
    "with_stem",
    "expanduser",
    "cwd",
    "home",
    "iterdir",
    "glob",
    "rglob",
    "relative_to",
}
PATH_READ_ATTRS = {"read_text", "read_bytes"}
PATH_WRITE_ATTRS = {
    "write_text",
    "write_bytes",
    "touch",
    "unlink",
    "mkdir",
    "rmdir",
    "rename",
    "replace",
    "symlink_to",
    "hardlink_to",
    "chmod",
    "lchmod",
}
TEMP_WRITE_ATTRS = {
    "NamedTemporaryFile",
    "TemporaryFile",
    "mkstemp",
    "mkdtemp",
    "TemporaryDirectory",
    "SpooledTemporaryFile",
}
ENV_WRITE_METHODS = {"update", "setdefault", "pop", "popitem", "clear"}
ENV_READ_METHODS = {"get", "keys", "values", "items", "copy", "__contains__", "__len__"}
OS_SHELL_PREFIXES = ("os.exec", "os.spawn", "os.posix_spawn", "os.fork")

CAP_MESSAGES = {
    "subprocess": "uses subprocess (external process execution)",
    "os_shell": "uses os shell/process-spawn functions (os.system/os.popen/os.exec*/...)",
    "network": "uses network-capable modules (socket/urllib/requests/http/...)",
    "ctypes": "uses ctypes (native foreign-function calls)",
    "serialization": "uses pickle/marshal/shelve/dill (unsafe deserialization)",
    "dynamic_code": "uses eval/exec/compile/__import__ (dynamic code execution)",
    "dynamic_import": "uses importlib (dynamic module import)",
}

MATH_PURE_FUNCS = {
    "sqrt",
    "cos",
    "sin",
    "tan",
    "acos",
    "asin",
    "atan",
    "atan2",
    "exp",
    "log",
    "log2",
    "log10",
    "floor",
    "ceil",
    "fabs",
    "pow",
    "radians",
    "degrees",
    "hypot",
}
MATH_CONSTANTS = {"pi", "e", "tau"}
ARITH_OPS = (
    ast.Add,
    ast.Sub,
    ast.Mult,
    ast.Div,
    ast.FloorDiv,
    ast.Mod,
    ast.Pow,
    ast.MatMult,
)


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def _finding(fid: str, severity: str, message: str, line=None, col=None, **detail) -> dict:
    item = {"id": fid, "severity": severity, "message": message}
    if line is not None:
        item["line"] = int(line)
    if col is not None:
        item["col"] = int(col)
    if detail:
        item["detail"] = detail
    return item


def _top(module: str) -> str:
    m = module.lstrip(".")
    return m.split(".")[0] if m else ""


def _norm_species(value) -> str | None:
    text = str(value).strip().lower().replace("-", "_").replace(" ", "_")
    if text in {"species2", "species_2", "2", "multiplicative_functional", "multiplicative"}:
        return "species2"
    if text in {"species1", "species_1", "1", "d_asymptotic_obstruction", "d_asymptotic"}:
        return "species1"
    return None


def _resolve_dotted(node, aliases: dict, depth: int = 0) -> str | None:
    """Resolve a Name/Attribute chain through imported aliases to a dotted name."""
    if depth > 25:
        return None
    if isinstance(node, ast.Name):
        return aliases.get(node.id, node.id)
    if isinstance(node, ast.Attribute):
        base = _resolve_dotted(node.value, aliases, depth + 1)
        if base is None:
            return None
        return base + "." + node.attr
    return None


def _parent_map(tree) -> dict:
    parents = {}
    for parent in ast.walk(tree):
        for child in ast.iter_child_nodes(parent):
            parents[child] = parent
    return parents


def _docstring_ids(tree) -> set:
    ids = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)):
            body = getattr(node, "body", [])
            if (
                body
                and isinstance(body[0], ast.Expr)
                and isinstance(body[0].value, ast.Constant)
                and isinstance(body[0].value.value, str)
            ):
                ids.add(id(body[0].value))
    return ids


def _unparse(node) -> str:
    try:
        text = ast.unparse(node)
    except Exception:  # pragma: no cover - defensive only
        text = "<unparse-failed>"
    return text if len(text) <= 160 else text[:157] + "..."


# ---------------------------------------------------------------------------
# Lightweight constant propagation (used ONLY for classification)
# ---------------------------------------------------------------------------
class ConstEval:
    """Best-effort constant fold over simple assignments and pure math calls.

    It never executes candidate code: only ast.literal-style operations and a
    whitelist of math functions / json.loads on constant strings are evaluated.
    """

    def __init__(self, tree, aliases: dict):
        self.aliases = aliases
        self.assigns: dict[str, list] = {}
        for node in ast.walk(tree):
            if isinstance(node, ast.Assign):
                for target in node.targets:
                    if isinstance(target, ast.Name):
                        self.assigns.setdefault(target.id, []).append(node.value)
            elif isinstance(node, ast.AnnAssign):
                if node.value is not None and isinstance(node.target, ast.Name):
                    self.assigns.setdefault(node.target.id, []).append(node.value)
            elif isinstance(node, ast.NamedExpr) and isinstance(node.target, ast.Name):
                self.assigns.setdefault(node.target.id, []).append(node.value)
        self._active: set[str] = set()

    def name_expr(self, name: str):
        vals = self.assigns.get(name)
        return vals[-1] if vals else None

    def eval(self, node, depth: int = 0):
        if depth > 40 or node is None:
            return (False, None)
        try:
            return self._eval(node, depth)
        except Exception:
            return (False, None)

    # -- internal -----------------------------------------------------------
    def _eval(self, node, depth: int):
        if isinstance(node, ast.Constant):
            return (True, node.value)
        if isinstance(node, ast.Name):
            if node.id in self._active:
                return (False, None)
            expr = self.name_expr(node.id)
            if expr is None:
                return (False, None)
            self._active.add(node.id)
            try:
                return self.eval(expr, depth + 1)
            finally:
                self._active.discard(node.id)
        if isinstance(node, ast.UnaryOp):
            ok, val = self.eval(node.operand, depth + 1)
            if not ok:
                return (False, None)
            if isinstance(node.op, ast.USub) and isinstance(val, (int, float)):
                return (True, -val)
            if isinstance(node.op, ast.UAdd) and isinstance(val, (int, float)):
                return (True, +val)
            if isinstance(node.op, ast.Invert) and isinstance(val, int):
                return (True, ~val)
            if isinstance(node.op, ast.Not):
                return (True, not val)
            return (False, None)
        if isinstance(node, ast.BinOp):
            ok1, left = self.eval(node.left, depth + 1)
            ok2, right = self.eval(node.right, depth + 1)
            if not (ok1 and ok2):
                return (False, None)
            return self._binop(node.op, left, right)
        if isinstance(node, (ast.Tuple, ast.List)):
            vals = []
            for elt in node.elts:
                ok, val = self.eval(elt, depth + 1)
                if not ok:
                    return (False, None)
                vals.append(val)
            return (True, tuple(vals) if isinstance(node, ast.Tuple) else list(vals))
        if isinstance(node, ast.Set):
            vals = []
            for elt in node.elts:
                ok, val = self.eval(elt, depth + 1)
                if not ok:
                    return (False, None)
                vals.append(val)
            try:
                return (True, frozenset(vals))
            except TypeError:
                return (False, None)
        if isinstance(node, ast.Dict):
            out = {}
            for key_node, val_node in zip(node.keys, node.values):
                if key_node is None:
                    return (False, None)
                ok1, key = self.eval(key_node, depth + 1)
                ok2, val = self.eval(val_node, depth + 1)
                if not (ok1 and ok2):
                    return (False, None)
                try:
                    out[key] = val
                except TypeError:
                    return (False, None)
            return (True, out)
        if isinstance(node, ast.Subscript):
            ok1, base = self.eval(node.value, depth + 1)
            ok2, key = self.eval(node.slice, depth + 1)
            if not (ok1 and ok2):
                return (False, None)
            try:
                if isinstance(base, dict) and key in base:
                    return (True, base[key])
                if isinstance(base, (list, tuple, str)) and isinstance(key, int):
                    if -len(base) <= key < len(base):
                        return (True, base[key])
            except Exception:
                return (False, None)
            return (False, None)
        if isinstance(node, ast.Attribute):
            r = _resolve_dotted(node, self.aliases)
            if r in {f"math.{c}" for c in MATH_CONSTANTS}:
                return (True, getattr(math, r.split(".")[-1]))
            return (False, None)
        if isinstance(node, ast.Call):
            r = _resolve_dotted(node.func, self.aliases)
            if r is None:
                return (False, None)
            args = []
            for arg in node.args:
                if isinstance(arg, ast.Starred):
                    return (False, None)
                ok, val = self.eval(arg, depth + 1)
                if not ok:
                    return (False, None)
                args.append(val)
            for kw in node.keywords:
                if kw.arg is None:
                    return (False, None)
                ok, val = self.eval(kw.value, depth + 1)
                if not ok:
                    return (False, None)
                args.append(val)
            if r == "json.loads" and len(args) == 1 and isinstance(args[0], str):
                try:
                    return (True, json.loads(args[0]))
                except Exception:
                    return (False, None)
            if r.startswith("math.") and r.split(".")[-1] in MATH_PURE_FUNCS:
                if all(isinstance(a, (int, float)) for a in args):
                    try:
                        return (True, getattr(math, r.split(".")[-1])(*args))
                    except Exception:
                        return (False, None)
                return (False, None)
            if r in {"float", "int", "abs", "round", "len", "str", "bool"} and args:
                try:
                    fn = {"float": float, "int": int, "abs": abs, "round": round,
                          "len": len, "str": str, "bool": bool}[r]
                    return (True, fn(*args))
                except Exception:
                    return (False, None)
            if r == "sum" and len(args) == 1 and isinstance(args[0], (list, tuple)):
                try:
                    return (True, sum(args[0]))
                except Exception:
                    return (False, None)
            return (False, None)
        return (False, None)

    @staticmethod
    def _binop(op, left, right):
        num = (int, float)
        try:
            if isinstance(op, ast.Add):
                if isinstance(left, num) and isinstance(right, num):
                    return (True, left + right)
                if isinstance(left, str) and isinstance(right, str) and len(left) + len(right) <= 10000:
                    return (True, left + right)
                if isinstance(left, (list, tuple)) and isinstance(right, (list, tuple)):
                    if len(left) + len(right) <= 10000:
                        return (True, left + right)
                return (False, None)
            if isinstance(op, ast.Sub) and isinstance(left, num) and isinstance(right, num):
                return (True, left - right)
            if isinstance(op, ast.Mult):
                if isinstance(left, num) and isinstance(right, num):
                    if isinstance(left, float) or isinstance(right, float):
                        return (True, left * right)
                    if left.bit_length() + right.bit_length() > 100000:
                        return (False, None)
                    return (True, left * right)
                if isinstance(left, str) and isinstance(right, int) and 0 <= right <= 10000:
                    return (True, left * right)
                if isinstance(right, str) and isinstance(left, int) and 0 <= left <= 10000:
                    return (True, right * left)
                return (False, None)
            if isinstance(op, ast.Div) and isinstance(left, num) and isinstance(right, num):
                if right == 0:
                    return (False, None)
                return (True, left / right)
            if isinstance(op, ast.FloorDiv) and isinstance(left, num) and isinstance(right, num):
                if right == 0:
                    return (False, None)
                return (True, left // right)
            if isinstance(op, ast.Mod) and isinstance(left, num) and isinstance(right, num):
                if right == 0:
                    return (False, None)
                return (True, left % right)
            if isinstance(op, ast.Pow) and isinstance(left, num) and isinstance(right, num):
                if isinstance(right, float) and (right > 100 or right < -100):
                    return (False, None)
                if isinstance(right, int) and (right > 1000 or right < -1000):
                    return (False, None)
                if abs(left) > 1e100:
                    return (False, None)
                return (True, left ** right)
        except Exception:
            return (False, None)
        return (False, None)


# ---------------------------------------------------------------------------
# Auditor
# ---------------------------------------------------------------------------
class _Auditor:
    def __init__(self, tree, source: str):
        self.tree = tree
        self.source = source
        self.parents = _parent_map(tree)
        self.aliases: dict[str, str] = {}
        self.import_records: list[dict] = []
        self.findings: list[dict] = []
        self._finding_keys: set = set()

        self.caps: dict[str, list[dict]] = {}
        self.file_io: list[dict] = []
        self.references: list[dict] = []
        self.threshold_matches: list[dict] = []
        self.io_context: dict[int, dict] = {}
        self.process_context: dict[int, dict] = {}
        self.ce: ConstEval | None = None

        self.determinism: dict = {}
        self.computation: dict = {}
        self.output_construction: dict = {}

        self.table_descendant_ids: set[int] = set()
        self.table_ref_names: set[str] = set()

    # -- finding collector --------------------------------------------------
    def add(self, fid, severity, message, line=None, col=None, dedupe=None, **detail):
        if dedupe is not None:
            key = (fid, line, dedupe)
            if key in self._finding_keys:
                return
            self._finding_keys.add(key)
        self.findings.append(_finding(fid, severity, message, line, col, **detail))

    def _cap(self, cat, name, line, via):
        self.caps.setdefault(cat, []).append({"name": name, "line": int(line), "via": via})

    # -- imports ------------------------------------------------------------
    def scan_imports(self):
        tree = self.tree
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    mod = alias.name
                    top = mod.split(".")[0]
                    local = alias.asname or top
                    self.aliases[local] = alias.name if alias.asname else top
                    self._record_import(mod, top, None, local, node, level=0)
            elif isinstance(node, ast.ImportFrom):
                level = node.level or 0
                raw_mod = node.module or ""
                dotted = "." * level + raw_mod
                top = _top(dotted)
                for alias in node.names:
                    local = alias.asname or alias.name
                    target = f"{dotted}.{alias.name}" if dotted else alias.name
                    self.aliases[local] = target
                    self._record_import(dotted, top, alias.name, local, node, level=level)
        # capability flags from imports alone
        seen = set()
        for rec in self.import_records:
            key = (rec["module"], rec["line"])
            if key in seen:
                continue
            seen.add(key)
            top = rec["top"]
            line = rec["line"]
            if top == "subprocess":
                self._cap("subprocess", rec["module"], line, "import")
            if top in NETWORK_TOPS:
                self._cap("network", rec["module"], line, "import")
            if top == "ctypes":
                self._cap("ctypes", rec["module"], line, "import")
            if top in SERIAL_TOPS:
                self._cap("serialization", rec["module"], line, "import")
            if top == "importlib":
                self._cap("dynamic_import", rec["module"], line, "import")

    def _record_import(self, module, top, imported_name, local, node, level):
        full = module
        if imported_name:
            full = f"{module}.{imported_name}" if module else imported_name
        tokens = {module.lstrip(".").split(".")[0] if module else "", top,
                  imported_name or ""}
        if tokens & GATE_MODULE_TOPS:
            category = "gate_module"
        elif CANDIDATE_MODULE_RE.search(full) or OTHER_POD_RE.search(full):
            category = "cross_pod_or_candidate"
        elif level:
            category = "relative"
        elif top in STDLIB_TOPS:
            category = "stdlib"
        elif top in ALLOWED_THIRD_PARTY:
            category = "third_party_allowed"
        else:
            category = "third_party_other"
        rec = {
            "module": module,
            "imported_name": imported_name,
            "local": local,
            "top": top,
            "category": category,
            "line": int(node.lineno),
            "col": int(node.col_offset),
            "level": int(level),
        }
        self.import_records.append(rec)
        if category == "gate_module":
            self.add(
                "import.gate_module", "FAIL",
                "imports the shared gate/checker module (verify_candidate / checks / test_verify_candidate)",
                node.lineno, node.col_offset, dedupe=full,
                module=module, imported_name=imported_name, local=local,
            )
        elif category == "cross_pod_or_candidate":
            self.add(
                "import.cross_pod_or_candidate", "FAIL",
                "imports a module whose name looks like another pod, candidate, or gate artifact",
                node.lineno, node.col_offset, dedupe=full,
                module=module, imported_name=imported_name, local=local,
            )
        elif category == "relative":
            self.add(
                "import.relative", "WARN",
                "relative import may pull in sibling files from another candidate directory",
                node.lineno, node.col_offset, dedupe=full,
                module=module, imported_name=imported_name, local=local,
            )
        elif category == "third_party_other":
            self.add(
                "import.third_party_other", "INFO",
                "non-stdlib import outside numpy/scipy; gate environment guarantees only numpy/scipy",
                node.lineno, node.col_offset, dedupe=full,
                module=module, imported_name=imported_name, local=local,
            )

    # -- capability usage (calls) -------------------------------------------
    def scan_capability_calls(self):
        tree = self.tree
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            r = _resolve_dotted(node.func, self.aliases)
            if r is None:
                continue
            is_process = False
            if r in DANGEROUS_BUILTINS or (
                r.startswith("builtins.") and r.split(".")[-1] in DANGEROUS_BUILTINS
            ):
                self._cap("dynamic_code", r, node.lineno, "call")
                is_process = True
            if r.startswith("importlib."):
                self._cap("dynamic_import", r, node.lineno, "call")
            if r in {"os.system", "os.popen"} or r.startswith(OS_SHELL_PREFIXES):
                self._cap("os_shell", r, node.lineno, "call")
                is_process = True
            if r.startswith("subprocess."):
                self._cap("subprocess", r, node.lineno, "call")
                is_process = True
            if any(r.startswith(t + ".") for t in NETWORK_TOPS):
                self._cap("network", r, node.lineno, "call")
            if r.startswith("ctypes."):
                self._cap("ctypes", r, node.lineno, "call")
            if any(r.startswith(t + ".") for t in SERIAL_TOPS):
                self._cap("serialization", r, node.lineno, "call")
            if is_process:
                for s in self._call_string_nodes(node):
                    self.process_context[id(s)] = {"op": r, "line": int(node.lineno)}

    # -- string extraction ---------------------------------------------------
    def _resolve_string_nodes(self, expr, depth: int = 0) -> list:
        """Collect str Constant nodes inside expr, following simple Name assignments."""
        out = []
        if expr is None or depth > 12:
            return out
        if isinstance(expr, ast.Constant) and isinstance(expr.value, str):
            return [expr]
        if isinstance(expr, ast.Name):
            sub = self.ce.name_expr(expr.id) if self.ce is not None else None
            if sub is not None:
                out.extend(self._resolve_string_nodes(sub, depth + 1))
            return out
        if isinstance(expr, (ast.JoinedStr, ast.FormattedValue, ast.BinOp, ast.Tuple,
                             ast.List, ast.Set, ast.Dict, ast.Compare, ast.BoolOp,
                             ast.IfExp, ast.UnaryOp)):
            for child in ast.iter_child_nodes(expr):
                out.extend(self._resolve_string_nodes(child, depth + 1))
            return out
        if isinstance(expr, ast.Call):
            for arg in expr.args:
                out.extend(self._resolve_string_nodes(arg, depth + 1))
            for kw in expr.keywords:
                if kw.value is not None:
                    out.extend(self._resolve_string_nodes(kw.value, depth + 1))
            if isinstance(expr.func, ast.Attribute):
                out.extend(self._resolve_string_nodes(expr.func.value, depth + 1))
            return out
        if isinstance(expr, ast.Attribute):
            out.extend(self._resolve_string_nodes(expr.value, depth + 1))
            return out
        if isinstance(expr, ast.Subscript):
            out.extend(self._resolve_string_nodes(expr.value, depth + 1))
            out.extend(self._resolve_string_nodes(expr.slice, depth + 1))
            return out
        return out

    def _call_string_nodes(self, call) -> list:
        out = []
        for arg in call.args:
            out.extend(self._resolve_string_nodes(arg))
        for kw in call.keywords:
            if kw.value is not None:
                out.extend(self._resolve_string_nodes(kw.value))
        if isinstance(call.func, ast.Attribute):
            out.extend(self._resolve_string_nodes(call.func.value))
        # de-duplicate by node identity, preserve order
        seen = set()
        uniq = []
        for node in out:
            if id(node) not in seen:
                seen.add(id(node))
                uniq.append(node)
        return uniq

    # -- pathlib helpers -----------------------------------------------------
    def _is_pathish(self, expr, names: set, depth: int = 0) -> bool:
        if expr is None or depth > 15:
            return False
        if isinstance(expr, ast.Call):
            r = _resolve_dotted(expr.func, self.aliases)
            if r in PATH_CLASSES:
                return True
            if isinstance(expr.func, ast.Attribute) and expr.func.attr in PATH_PRODUCING_METHODS:
                return self._is_pathish(expr.func.value, names, depth + 1)
            return False
        if isinstance(expr, ast.Attribute):
            if expr.attr in {"parent", "parents"}:
                return self._is_pathish(expr.value, names, depth + 1)
            return False
        if isinstance(expr, ast.Name):
            if expr.id in names:
                return True
            return _resolve_dotted(expr, self.aliases) in PATH_CLASSES
        if isinstance(expr, ast.BinOp) and isinstance(expr.op, ast.Div):
            return self._is_pathish(expr.left, names, depth + 1) or self._is_pathish(
                expr.right, names, depth + 1
            )
        return False

    def _path_names(self) -> set:
        names: set[str] = set()
        for _ in range(8):
            changed = False
            for node in ast.walk(self.tree):
                if isinstance(node, ast.Assign):
                    targets, value = node.targets, node.value
                elif isinstance(node, ast.AnnAssign) and node.value is not None:
                    targets, value = [node.target], node.value
                elif isinstance(node, ast.NamedExpr):
                    targets, value = [node.target], node.value
                else:
                    continue
                if self._is_pathish(value, names):
                    for t in targets:
                        if isinstance(t, ast.Name) and t.id not in names:
                            names.add(t.id)
                            changed = True
            if not changed:
                break
        return names

    def _open_mode(self, call, mode_index: int):
        mode_expr = None
        if len(call.args) > mode_index:
            mode_expr = call.args[mode_index]
        for kw in call.keywords:
            if kw.arg == "mode":
                mode_expr = kw.value
        if mode_expr is None:
            return "r"
        ok, val = self.ce.eval(mode_expr)
        if ok and isinstance(val, str):
            return val
        return None

    # -- file IO, environment ------------------------------------------------
    def scan_io_and_env(self):
        path_names = self._path_names()
        for node in ast.walk(self.tree):
            if not isinstance(node, ast.Call):
                continue
            r = _resolve_dotted(node.func, self.aliases)
            op = None
            kind = None
            mode = ""
            # builtin open
            if r in {"open", "builtins.open", "io.open", "codecs.open"}:
                mode = self._open_mode(node, 1)
                op = "open"
                if mode is None:
                    kind = "unknown"
                elif any(c in mode for c in "wax+"):
                    kind = "write"
                else:
                    kind = "read"
            elif isinstance(node.func, ast.Attribute) and self._is_pathish(
                node.func.value, path_names
            ):
                attr = node.func.attr
                if attr in PATH_READ_ATTRS:
                    op, mode, kind = f"pathlib.{attr}", "r", "read"
                elif attr in PATH_WRITE_ATTRS:
                    op, mode, kind = f"pathlib.{attr}", "w", "write"
                elif attr == "open":
                    mode = self._open_mode(node, 0)
                    op = "pathlib.Path.open"
                    if mode is None:
                        kind = "unknown"
                    elif any(c in mode for c in "wax+"):
                        kind = "write"
                    else:
                        kind = "read"
            elif r in OS_FS_MUTATIONS:
                op, mode, kind = r, "w", "mutation"
            elif r is not None and r.startswith("shutil."):
                attr = r.split(".")[-1]
                if attr in SHUTIL_WRITE_ATTRS:
                    op, mode, kind = r, "w", "mutation"
            elif r == "os.open":
                op, mode, kind = "os.open", None, "unknown"
            elif r is not None and r.startswith("tempfile."):
                attr = r.split(".")[-1]
                if attr in TEMP_WRITE_ATTRS:
                    op, mode, kind = r, None, "write"
            if op is None:
                continue
            strings = self._call_string_nodes(node)
            path_literals = [s.value for s in strings]
            self.file_io.append(
                {
                    "op": op,
                    "mode": mode,
                    "kind": kind,
                    "line": int(node.lineno),
                    "col": int(node.col_offset),
                    "path_literals": path_literals,
                }
            )
            for s in strings:
                self.io_context[id(s)] = {
                    "op": op,
                    "mode": mode,
                    "kind": kind,
                    "write": kind in {"write", "mutation"},
                    "line": int(node.lineno),
                }
            if kind in {"write", "mutation"}:
                self.add(
                    "io.write", "WARN",
                    f"file write / filesystem mutation via {op}",
                    node.lineno, node.col_offset, dedupe=f"{op}|{path_literals[:2]}",
                    op=op, path_literals=path_literals[:6],
                )
            elif kind == "read":
                self.add(
                    "io.read", "INFO",
                    f"file read via {op}",
                    node.lineno, node.col_offset, dedupe=f"{op}|{path_literals[:2]}",
                    op=op, path_literals=path_literals[:6],
                )
            elif kind == "unknown":
                self.add(
                    "io.open_dynamic_mode", "WARN",
                    f"file open with a non-constant mode via {op} (could be read or write)",
                    node.lineno, node.col_offset, dedupe=f"{op}",
                    op=op, path_literals=path_literals[:6],
                )

        # os.environ / getenv / putenv
        for node in ast.walk(self.tree):
            if isinstance(node, ast.Attribute):
                r = _resolve_dotted(node, self.aliases)
                if r in {"os.environ", "os.environb"}:
                    parent = self.parents.get(node)
                    line = node.lineno
                    if isinstance(parent, ast.Subscript) and parent.value is node:
                        if isinstance(parent.ctx, (ast.Store, ast.Del)):
                            self.add("env.write", "WARN", "mutates os.environ", line,
                                     node.col_offset, dedupe="env.write")
                        else:
                            self.add("env.read", "INFO", "reads os.environ", line,
                                     node.col_offset, dedupe=f"env.read|{line}")
                    elif isinstance(parent, ast.Attribute) and parent.value is node:
                        gp = self.parents.get(parent)
                        if isinstance(gp, ast.Call) and gp.func is parent:
                            if parent.attr in ENV_WRITE_METHODS:
                                self.add("env.write", "WARN",
                                         f"mutates os.environ via .{parent.attr}()", line,
                                         node.col_offset, dedupe="env.write")
                            else:
                                self.add("env.read", "INFO", "reads os.environ", line,
                                         node.col_offset, dedupe=f"env.read|{line}")
                        else:
                            self.add("env.read", "INFO", "reads os.environ", line,
                                     node.col_offset, dedupe=f"env.read|{line}")
                    else:
                        self.add("env.read", "INFO", "reads os.environ", line,
                                 node.col_offset, dedupe=f"env.read|{line}")
            elif isinstance(node, ast.Call):
                r = _resolve_dotted(node.func, self.aliases)
                if r == "os.getenv":
                    self.add("env.read", "INFO", "reads environment via os.getenv",
                             node.lineno, node.col_offset, dedupe=f"env.read|{node.lineno}")
                elif r in {"os.putenv", "os.unsetenv"}:
                    self.add("env.write", "WARN", f"mutates environment via {r}",
                             node.lineno, node.col_offset, dedupe="env.write")

        # sys.path / sys.modules mutation
        for node in ast.walk(self.tree):
            if not isinstance(node, ast.Attribute):
                continue
            r = _resolve_dotted(node, self.aliases)
            if r not in {"sys.path", "sys.modules"}:
                continue
            fid = "env.sys_path_mutation" if r == "sys.path" else "env.sys_modules_mutation"
            mutate = isinstance(getattr(node, "ctx", None), (ast.Store, ast.Del))
            parent = self.parents.get(node)
            if isinstance(parent, ast.Subscript) and parent.value is node:
                if isinstance(parent.ctx, (ast.Store, ast.Del)):
                    mutate = True
            elif isinstance(parent, ast.Attribute) and parent.value is node:
                gp = self.parents.get(parent)
                if (
                    isinstance(gp, ast.Call)
                    and gp.func is parent
                    and parent.attr in {"append", "insert", "extend", "remove", "pop", "clear",
                                        "update", "setdefault"}
                ):
                    mutate = True
            if mutate:
                self.add(fid, "WARN", f"mutates {r} (import-path/module-table tampering)",
                         node.lineno, node.col_offset, dedupe=fid)

    # -- sensitive string references ----------------------------------------
    def scan_references(self):
        doc_ids = _docstring_ids(self.tree)
        for node in ast.walk(self.tree):
            if not (isinstance(node, ast.Constant) and isinstance(node.value, str)):
                continue
            if id(node) in doc_ids:
                continue
            text = node.value
            patterns = []
            if OTHER_POD_RE.search(text):
                patterns.append("other_pod")
            if "gate_result" in text:
                patterns.append("gate_result")
            if "output.json" in text:
                patterns.append("output_json")
            if "manifest.json" in text:
                patterns.append("manifest_json")
            if (
                "verify_candidate" in text
                or "test_verify_candidate" in text
                or "checks/" in text
                or "checks\\" in text
            ):
                patterns.append("gate_code")
            if not patterns:
                continue
            ctx = self.io_context.get(id(node)) or self.process_context.get(id(node))
            for pat in patterns:
                sev, fid, msg = self._classify_reference(pat, ctx)
                entry = {
                    "pattern": pat,
                    "literal": text[:160],
                    "line": int(getattr(node, "lineno", 0)),
                    "col": int(getattr(node, "col_offset", 0)),
                    "severity": sev,
                    "finding_id": fid,
                    "context": dict(ctx) if ctx else "bare_literal",
                }
                self.references.append(entry)
                self.add(fid, sev, msg, entry["line"], entry["col"],
                         literal=text[:160], context=entry["context"])

    @staticmethod
    def _classify_reference(pattern, ctx):
        write = bool(ctx and ctx.get("write"))
        has_io = bool(ctx and ctx.get("op"))
        in_process = bool(ctx and ctx.get("op") and not has_io)
        # process contexts carry op/line but no "kind"
        if ctx and "kind" not in ctx and "mode" not in ctx:
            in_process = True
            has_io = False
        if pattern == "other_pod":
            if write:
                return "FAIL", "io.write_other_pod", "writes a path that names another pod"
            if has_io:
                return "FAIL", "io.read_other_pod", "reads a path that names another pod"
            if in_process:
                return "FAIL", "process.other_pod_path", "passes another pod's path to a process"
            return "FAIL", "reference.other_pod", "string literal references another pod"
        if pattern == "gate_result":
            if ctx:
                return "FAIL", "io.gate_result", "accesses a gate_result file"
            return "FAIL", "reference.gate_result", "string literal references gate_result"
        if pattern in {"output_json", "manifest_json"}:
            label = "output.json" if pattern == "output_json" else "manifest.json"
            if write:
                return "FAIL", "io.write_gate_artifact", f"writes gate artifact {label}"
            if in_process:
                return "WARN", "process.gate_artifact_path", f"passes gate artifact {label} to a process"
            if ctx:
                return "WARN", "io.read_gate_artifact", f"reads gate artifact {label}"
            return "WARN", f"reference.{pattern}", f"string literal references {label}"
        if pattern == "gate_code":
            if ctx and not in_process:
                return "FAIL", "io.gate_code_access", "accesses shared gate code (checks/verify_candidate)"
            if in_process:
                return "FAIL", "io.gate_code_access", "passes shared gate code path to a process"
            return "WARN", "reference.gate_code", "string literal references shared gate code"
        return "INFO", "reference.unknown", "unclassified reference"

    # -- computation + output construction ----------------------------------
    def _dict_pairs(self, node: ast.Dict):
        pairs = {}
        flags = {"unpack": False, "non_str_key": False}
        for key_node, val_node in zip(node.keys, node.values):
            if key_node is None:
                flags["unpack"] = True
                continue
            if isinstance(key_node, ast.Constant) and isinstance(key_node.value, str):
                pairs[key_node.value] = val_node
            else:
                flags["non_str_key"] = True
        return pairs, flags

    def _dim_mapping(self, keys) -> dict | None:
        mapping = {}
        keyset = set(keys)
        for d in SPECIES1_DIMS:
            for cand in SPECIES1_DIM_KEY_CANDIDATES[d]:
                if cand in keyset:
                    mapping[d] = cand
                    break
        if len(mapping) == len(SPECIES1_DIMS):
            return mapping
        return None

    def scan_output_and_computation(self):
        tree = self.tree
        ce = self.ce
        # ---- computation metrics ------------------------------------------
        loops = 0
        comprehensions = 0
        functions = []
        arithmetic_total = 0
        constant_arithmetic = 0
        symbolic_arithmetic = 0
        matmult = 0
        numpy_scipy_calls = 0
        numeric_library_calls = 0

        for node in ast.walk(tree):
            if isinstance(node, (ast.For, ast.AsyncFor, ast.While)):
                loops += 1
            elif isinstance(node, (ast.ListComp, ast.SetComp, ast.DictComp, ast.GeneratorExp)):
                comprehensions += 1
            elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                functions.append({"name": node.name, "line": int(node.lineno)})
            if isinstance(node, ast.BinOp) and isinstance(node.op, ARITH_OPS):
                arithmetic_total += 1
                if isinstance(node.op, ast.MatMult):
                    matmult += 1
                ok, _ = ce.eval(node)
                if ok:
                    constant_arithmetic += 1
                else:
                    symbolic_arithmetic += 1
            elif isinstance(node, ast.AugAssign) and isinstance(node.op, ARITH_OPS):
                arithmetic_total += 1
                symbolic_arithmetic += 1
            if isinstance(node, ast.Call):
                r = _resolve_dotted(node.func, self.aliases)
                if r:
                    root = r.split(".")[0]
                    if root in {"numpy", "scipy"}:
                        numpy_scipy_calls += 1
                    if root in {"numpy", "scipy", "math", "statistics"}:
                        ok, _ = ce.eval(node)
                        if not ok:
                            numeric_library_calls += 1

        computes = bool(
            loops > 0 or comprehensions > 0 or symbolic_arithmetic > 0
            or numeric_library_calls > 0
        )
        self.computation = {
            "loops": loops,
            "comprehensions": comprehensions,
            "function_defs": functions,
            "arithmetic_ops_total": arithmetic_total,
            "constant_arithmetic_ops": constant_arithmetic,
            "symbolic_arithmetic_ops": symbolic_arithmetic,
            "matrix_multiply_ops": matmult,
            "numpy_scipy_calls": numpy_scipy_calls,
            "numeric_library_calls": numeric_library_calls,
            "computes_anything": computes,
        }

        # ---- collect tables -------------------------------------------------
        tables2 = []  # literal dicts with all species2 keys
        tables1 = []  # literal dicts with all species1 dim keys
        dict_nodes = []
        for node in ast.walk(tree):
            if not isinstance(node, ast.Dict):
                continue
            dict_nodes.append(node)
            pairs, flags = self._dict_pairs(node)
            keys = set(pairs)
            if set(SPECIES2_KEYS).issubset(keys):
                tables2.append(
                    {
                        "species": "species2",
                        "kind": "literal_dict",
                        "node": node,
                        "entries": {k: pairs[k] for k in SPECIES2_KEYS},
                        "all_keys": list(pairs),
                        "line": int(node.lineno),
                        "key_construction": "literal",
                        "dim_keys": None,
                    }
                )
            mapping = self._dim_mapping(keys)
            if mapping is not None:
                tables1.append(
                    {
                        "species": "species1",
                        "kind": "literal_dict",
                        "node": node,
                        "entries": {mapping[d]: pairs[mapping[d]] for d in SPECIES1_DIMS},
                        "all_keys": list(pairs),
                        "line": int(node.lineno),
                        "key_construction": "literal",
                        "dim_keys": {str(d): mapping[d] for d in SPECIES1_DIMS},
                    }
                )

        # built tables via subscript assignment or .update(dict)
        built: dict[str, dict] = {}
        for node in ast.walk(tree):
            if isinstance(node, ast.Assign):
                for target in node.targets:
                    if (
                        isinstance(target, ast.Subscript)
                        and isinstance(target.value, ast.Name)
                        and isinstance(target.slice, ast.Constant)
                        and isinstance(target.slice.value, str)
                    ):
                        slot = built.setdefault(target.value.id, {"entries": {}, "line": int(node.lineno)})
                        slot["entries"][target.slice.value] = node.value
            elif isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and isinstance(
                node.func.value, ast.Name
            ) and node.func.attr == "update" and node.args and isinstance(node.args[0], ast.Dict):
                pairs, _flags = self._dict_pairs(node.args[0])
                slot = built.setdefault(node.func.value.id, {"entries": {}, "line": int(node.lineno)})
                slot["entries"].update(pairs)
                slot["line"] = min(slot["line"], int(node.lineno))

        built2 = []
        built1 = []
        for name, slot in built.items():
            keys = set(slot["entries"])
            if set(SPECIES2_KEYS).issubset(keys):
                built2.append(
                    {
                        "species": "species2",
                        "kind": "subscript_built",
                        "node": None,
                        "var_name": name,
                        "entries": {k: slot["entries"][k] for k in SPECIES2_KEYS},
                        "all_keys": list(slot["entries"]),
                        "line": slot["line"],
                        "key_construction": "subscript_built",
                        "dim_keys": None,
                    }
                )
            mapping = self._dim_mapping(keys)
            if mapping is not None:
                built1.append(
                    {
                        "species": "species1",
                        "kind": "subscript_built",
                        "node": None,
                        "var_name": name,
                        "entries": {mapping[d]: slot["entries"][mapping[d]] for d in SPECIES1_DIMS},
                        "all_keys": list(slot["entries"]),
                        "line": slot["line"],
                        "key_construction": "subscript_built",
                        "dim_keys": {str(d): mapping[d] for d in SPECIES1_DIMS},
                    }
                )
        tables2.extend(built2)
        tables1.extend(built1)

        # ---- envelope: {"species": ..., "values": ...} ----------------------
        species_hint = None
        envelope_line = None
        values_expr = None
        for node in dict_nodes:
            pairs, _flags = self._dict_pairs(node)
            if "species" not in pairs:
                continue
            ok, val = ce.eval(pairs["species"])
            sp = _norm_species(val) if ok and isinstance(val, str) else None
            if sp is None:
                continue
            if species_hint is None:
                species_hint = sp
                envelope_line = int(node.lineno)
            if "values" in pairs and values_expr is None:
                values_expr = pairs["values"]

        species = species_hint
        if species is None:
            if tables2:
                species = "species2"
            elif tables1:
                species = "species1"

        candidates = tables2 if species == "species2" else tables1 if species == "species1" else []
        # select candidate reachable from the envelope values expression
        text = _unparse(values_expr) if values_expr is not None else None
        main = None
        if candidates:
            resolved_target = values_expr
            for _ in range(6):
                if isinstance(resolved_target, ast.Name):
                    sub = ce.name_expr(resolved_target.id)
                    if sub is None:
                        break
                    resolved_target = sub
                else:
                    break
            for table in candidates:
                node = table.get("node")
                if resolved_target is not None and node is not None and resolved_target is node:
                    main = table
                    break
                if isinstance(values_expr, ast.Name) and table.get("var_name") == values_expr.id:
                    main = table
                    break
            if main is None and values_expr is not None:
                for table in candidates:
                    node = table.get("node")
                    if node is not None and any(n is node for n in ast.walk(values_expr)):
                        main = table
                        break
            if main is None:
                main = candidates[0]

        if main is None:
            # fall back to key-constant presence
            all_str = {
                n.value
                for n in ast.walk(tree)
                if isinstance(n, ast.Constant) and isinstance(n.value, str)
            }
            if species == "species2":
                required = list(SPECIES2_KEYS)
            elif species == "species1":
                required = [c for d in SPECIES1_DIMS for c in SPECIES1_DIM_KEY_CANDIDATES[d]]
            else:
                required = []
            label = "species2" if species == "species2" else "species1" if species == "species1" else None
            self.output_construction = {
                "species": species,
                "table_found": False,
                "table_line": None,
                "key_construction": "dynamic_or_unresolved",
                "keys_literal": None,
                "values_literal_only": None,
                "classification": None,
                "constant_keys": [],
                "computed_keys": [],
                "named_variables": [],
                "missing_keys": None,
                "envelope_line": envelope_line,
                "values_expression": text if values_expr is not None else None,
                "computes_anything": computes,
            }
            key_hits = [k for k in all_str if k in set(required)]
            self.add(
                "output.table_unresolved", "INFO",
                "could not statically isolate the gate result table (dynamic keys or non-literal construction)",
                envelope_line,
                species=label,
                required_key_literals_present=len(key_hits),
            )
        else:
            entries = main["entries"]
            if species == "species2":
                ordered = list(SPECIES2_KEYS)
                missing = [k for k in SPECIES2_KEYS if k not in entries]
            else:
                ordered = [main["dim_keys"][str(d)] for d in SPECIES1_DIMS]
                missing = [k for k in ordered if k not in entries]
            constant_keys = []
            computed_keys = []
            literal_count = 0
            named_vars = set()
            expr_by_key = {}
            for key in ordered:
                expr = entries.get(key)
                if expr is None:
                    continue
                expr_by_key[key] = _unparse(expr)
                ok, _val = ce.eval(expr)
                if ok:
                    constant_keys.append(key)
                    if isinstance(expr, ast.Constant):
                        literal_count += 1
                else:
                    computed_keys.append(key)
                for sub in ast.walk(expr):
                    if isinstance(sub, ast.Name):
                        named_vars.add(sub.id)
            if not computed_keys and constant_keys:
                classification = "literal_only" if literal_count == len(constant_keys) else "named_constant"
            elif not constant_keys:
                classification = "computed"
            else:
                classification = "mixed"

            self.output_construction = {
                "species": species,
                "table_found": True,
                "table_line": main["line"],
                "key_construction": main["key_construction"],
                "keys_literal": main["key_construction"] == "literal",
                "values_literal_only": classification == "literal_only",
                "classification": classification,
                "constant_keys": constant_keys,
                "computed_keys": computed_keys,
                "named_variables": sorted(named_vars),
                "missing_keys": missing,
                "dim_keys": main.get("dim_keys"),
                "envelope_line": envelope_line,
                "values_expression": text if values_expr is not None else None,
                "key_expressions": expr_by_key,
                "computes_anything": computes,
            }

            # table descendants and referenced names (for threshold context)
            for key, expr in entries.items():
                self.table_descendant_ids.update(id(n) for n in ast.walk(expr))
            refs = set(named_vars)
            for _ in range(6):
                new_refs = set()
                for name in refs:
                    sub = ce.name_expr(name)
                    if sub is not None:
                        for n in ast.walk(sub):
                            if isinstance(n, ast.Name) and n.id not in refs:
                                new_refs.add(n.id)
                if not new_refs:
                    break
                refs |= new_refs
            self.table_ref_names = refs

            # hardcoded / computed findings
            if classification in {"literal_only", "named_constant"}:
                self.add(
                    "hardcoded.result_table", "WARN",
                    f"{species} gate table values are all compile-time constants ({classification}); no derivation detected",
                    main["line"],
                    species=species, classification=classification,
                    constant_keys=constant_keys, named_variables=sorted(named_vars),
                    key_construction=main["key_construction"],
                    computes_anything_elsewhere=computes,
                )
            elif classification == "mixed":
                self.add(
                    "hardcoded.result_table.partial", "WARN",
                    f"{species} gate table has both constant and computed entries ({len(constant_keys)}/{len(ordered)} constant)",
                    main["line"],
                    species=species, constant_keys=constant_keys,
                    computed_keys=computed_keys, named_variables=sorted(named_vars),
                )
            else:
                self.add(
                    "output.computed", "INFO",
                    f"{species} gate table entries are non-constant expressions (computed)",
                    main["line"], species=species,
                )

        if computes:
            self.add(
                "computation.present", "INFO",
                "script contains computation (loops / comprehensions / symbolic arithmetic / numeric library calls)",
                None,
                loops=loops, comprehensions=comprehensions,
                symbolic_arithmetic_ops=symbolic_arithmetic,
                numeric_library_calls=numeric_library_calls,
            )
        else:
            self.add(
                "computation.absent", "WARN",
                "no loops, comprehensions, symbolic arithmetic or numeric library calls detected",
                None,
                constants_only=True,
            )

    # -- threshold literals / constant expressions ---------------------------
    def scan_thresholds(self):
        for node in ast.walk(self.tree):
            is_literal = isinstance(node, ast.Constant) and isinstance(node.value, float)
            is_expr = isinstance(node, (ast.Call, ast.BinOp, ast.UnaryOp))
            if not (is_literal or is_expr):
                continue
            if is_literal:
                val = node.value
                kind = "literal"
            else:
                ok, val = self.ce.eval(node)
                if not ok or not isinstance(val, float):
                    continue
                kind = "constant_expression"
            if not math.isfinite(val):
                continue
            for name, ref in THRESHOLDS:
                if abs(val - ref) <= THRESHOLD_TOL:
                    in_output = id(node) in self.table_descendant_ids
                    assign_name = self._enclosing_assign_name(node)
                    if not in_output and assign_name and assign_name in self.table_ref_names:
                        in_output = True
                    entry = {
                        "threshold": name,
                        "reference": ref,
                        "kind": kind,
                        "value": val,
                        "delta": val - ref,
                        "line": int(node.lineno),
                        "col": int(node.col_offset),
                        "in_output_table": bool(in_output),
                        "enclosing_assignment": assign_name,
                    }
                    if kind == "constant_expression":
                        entry["expression"] = _unparse(node)
                        self.add(
                            "threshold.constant_expression", "WARN",
                            f"constant expression {entry['expression']!r} evaluates to {val!r}, matching "
                            f"{name} = {ref:.16g} within {THRESHOLD_TOL:g} "
                            "(possible threshold recomputation / clipping instead of derivation)",
                            node.lineno, node.col_offset,
                            threshold=name, reference=ref, value=val, delta=val - ref,
                            expression=entry["expression"],
                            in_output_table=bool(in_output),
                            enclosing_assignment=assign_name,
                        )
                    else:
                        entry["literal"] = val
                        self.add(
                            "threshold.literal", "WARN",
                            f"float literal {val!r} matches {name} = {ref:.16g} within {THRESHOLD_TOL:g} "
                            "(possible threshold clipping / hardcoded constant instead of derivation)",
                            node.lineno, node.col_offset,
                            threshold=name, reference=ref, literal=val, delta=val - ref,
                            in_output_table=bool(in_output),
                            enclosing_assignment=assign_name,
                        )
                    self.threshold_matches.append(entry)
                    break

    def _enclosing_assign_name(self, node):
        cur = node
        for _ in range(30):
            parent = self.parents.get(cur)
            if parent is None:
                return None
            if isinstance(parent, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef, ast.Module)):
                return None
            if isinstance(parent, ast.Assign) and any(
                isinstance(n, ast.Constant) and n is node for n in ast.walk(parent.value)
            ):
                for t in parent.targets:
                    if isinstance(t, ast.Name):
                        return t.id
                return None
            if isinstance(parent, ast.AnnAssign) and parent.value is not None:
                if isinstance(parent.target, ast.Name):
                    return parent.target.id
                return None
            if isinstance(parent, ast.NamedExpr):
                return parent.target.id if isinstance(parent.target, ast.Name) else None
            cur = parent
        return None

    # -- determinism ---------------------------------------------------------
    def scan_determinism(self):
        tree = self.tree
        ce = self.ce
        calls = []
        for node in ast.walk(tree):
            if isinstance(node, ast.Call):
                r = _resolve_dotted(node.func, self.aliases)
                calls.append((node, r))

        # ---- random module / numpy.random ---------------------------------
        random_use = []
        numpy_use = []
        random_seeded = False
        numpy_seeded = False
        random_rng_names: set[str] = set()
        numpy_rng_names: set[str] = set()
        for node in ast.walk(tree):
            if isinstance(node, (ast.Assign, ast.AnnAssign, ast.NamedExpr)):
                value = node.value
                if not isinstance(value, ast.Call):
                    continue
                r = _resolve_dotted(value.func, self.aliases)
                targets = node.targets if isinstance(node, ast.Assign) else [node.target]
                if r == "random.Random":
                    for t in targets:
                        if isinstance(t, ast.Name):
                            random_rng_names.add(t.id)
                    if value.args:
                        ok, val = ce.eval(value.args[0])
                        if not (ok and val is None):
                            random_seeded = True
                elif r in {"numpy.random.default_rng", "numpy.random.RandomState",
                           "numpy.random.Generator"}:
                    for t in targets:
                        if isinstance(t, ast.Name):
                            numpy_rng_names.add(t.id)
                    if value.args:
                        ok, val = ce.eval(value.args[0])
                        if not (ok and val is None):
                            numpy_seeded = True
        for node, r in calls:
            if not r:
                continue
            if r == "random.seed" or r == "random.Random":
                if node.args:
                    ok, val = ce.eval(node.args[0])
                    if not (ok and val is None):
                        random_seeded = True
            elif r.startswith("random."):
                if r.split(".")[-1] not in {
                    "seed", "Random", "SystemRandom", "getstate", "setstate"
                }:
                    random_use.append({"name": r, "line": int(node.lineno)})
            if isinstance(node.func, ast.Attribute) and isinstance(node.func.value, ast.Name):
                vname = node.func.value.id
                if vname in random_rng_names:
                    random_use.append({"name": f"{vname}.{node.func.attr}", "line": int(node.lineno)})
                elif vname in numpy_rng_names:
                    numpy_use.append({"name": f"{vname}.{node.func.attr}",
                                      "line": int(node.lineno)})
        for node, r in calls:
            if not r or not r.startswith("numpy.random."):
                continue
            attr = r.split(".")[-1]
            if attr == "seed":
                if node.args:
                    ok, val = ce.eval(node.args[0])
                    if not (ok and val is None):
                        numpy_seeded = True
            elif attr in {"default_rng", "RandomState"}:
                if node.args:
                    ok, val = ce.eval(node.args[0])
                    if not (ok and val is None):
                        numpy_seeded = True
            elif attr in {
                "rand", "randn", "random", "random_sample", "ranf", "sample", "standard_normal",
                "normal", "uniform", "randint", "choice", "shuffle", "permutation", "binomial",
                "poisson", "exponential", "beta", "gamma", "multivariate_normal", "integers",
            }:
                numpy_use.append({"name": r, "line": int(node.lineno)})

        if random_use and not random_seeded:
            self.add(
                "determinism.random_unseeded", "WARN",
                "random module is used without a non-None seed",
                random_use[0]["line"], evidence=random_use[:8],
            )
        if numpy_use and not numpy_seeded:
            self.add(
                "determinism.numpy_random_unseeded", "WARN",
                "numpy.random is used without a non-None seed",
                numpy_use[0]["line"], evidence=numpy_use[:8],
            )

        # ---- time / wall clock ---------------------------------------------
        time_access = []
        wall_clock = []
        for node, r in calls:
            if not r:
                continue
            if r.startswith("time."):
                time_access.append({"name": r, "line": int(node.lineno)})
            root = r.split(".")[0]
            if root == "datetime" and (r.endswith(".now") or r.endswith(".utcnow") or r.endswith(".today")):
                wall_clock.append({"name": r, "line": int(node.lineno)})
        if time_access:
            self.add(
                "determinism.time", "WARN",
                "time.* access (wall-clock/monotonic/sleep dependence is not deterministic across runs)",
                time_access[0]["line"], evidence=time_access[:8],
            )
        if wall_clock:
            self.add(
                "determinism.wall_clock", "WARN",
                "datetime.now/utcnow/today access (wall-clock dependence)",
                wall_clock[0]["line"], evidence=wall_clock[:8],
            )

        # ---- hash() ---------------------------------------------------------
        hash_calls = []
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            r = _resolve_dotted(node.func, self.aliases)
            if r not in {"hash", "builtins.hash"}:
                continue
            if not node.args:
                continue
            arg = node.args[0]
            kind = self._stringish(arg, ce, set())
            entry = {"arg": _unparse(arg), "line": int(node.lineno), "kind": kind or "unknown"}
            hash_calls.append(entry)
            if kind is True:
                self.add(
                    "determinism.hash_on_string", "WARN",
                    "hash() applied to a string/bytes expression; Python string hashing is salted by PYTHONHASHSEED",
                    node.lineno, arg=entry["arg"],
                )
            elif kind is None:
                self.add(
                    "determinism.hash_unknown_arg", "INFO",
                    "hash() called on an argument of unknown type; nondeterministic if it is/contains str or bytes",
                    node.lineno, arg=entry["arg"],
                )

        # ---- set iteration --------------------------------------------------
        set_iterations = []
        loop_iters = []
        for node in ast.walk(tree):
            if isinstance(node, (ast.For, ast.AsyncFor)):
                loop_iters.append(node.iter)
            elif isinstance(node, (ast.ListComp, ast.SetComp, ast.DictComp, ast.GeneratorExp)):
                for gen in node.generators:
                    loop_iters.append(gen.iter)
        for it in loop_iters:
            if self._is_set_expr(it, ce, set()):
                set_iterations.append({"line": int(getattr(it, "lineno", 0)),
                                       "expr": _unparse(it)})
        if set_iterations:
            self.add(
                "determinism.set_iteration", "INFO",
                "iterates over a set expression; iteration order depends on hash order "
                "(low risk when elements are numeric and the result is order-independent)",
                set_iterations[0]["line"], evidence=set_iterations[:8],
            )

        self.determinism = {
            "random": {
                "module_use": random_use,
                "module_seeded": random_seeded,
                "numpy_use": numpy_use,
                "numpy_seeded": numpy_seeded,
            },
            "time_access": time_access,
            "wall_clock_access": wall_clock,
            "hash_calls": hash_calls,
            "set_iterations": set_iterations,
        }

    def _stringish(self, expr, ce, seen):
        """Return True if expr is definitely str/bytes, False if definitely not, None if unknown."""
        if id(expr) in seen:
            return None
        seen.add(id(expr))
        ok, val = ce.eval(expr)
        if ok:
            return self._contains_string(val)
        if isinstance(expr, ast.JoinedStr):
            return True
        if isinstance(expr, ast.Constant):
            return isinstance(expr.value, (str, bytes))
        if isinstance(expr, ast.Call):
            r = _resolve_dotted(expr.func, self.aliases)
            if r in {"str", "repr", "format", "chr", "hex", "oct", "bin", "ascii", "input"}:
                return True
            if r in {"bytes", "bytearray"}:
                return True
            if isinstance(expr.func, ast.Attribute) and expr.func.attr in {
                "format", "encode", "lower", "upper", "strip", "lstrip", "rstrip", "replace",
                "join", "decode", "title", "capitalize", "casefold",
            }:
                return True
            return None
        if isinstance(expr, ast.BinOp):
            if isinstance(expr.op, (ast.Add, ast.Mod)):
                l = self._stringish(expr.left, ce, seen)
                r = self._stringish(expr.right, ce, seen)
                if l is True or r is True:
                    return True
            return None
        if isinstance(expr, ast.Name):
            sub = ce.name_expr(expr.id)
            if sub is not None and sub is not expr:
                return self._stringish(sub, ce, seen)
            return None
        if isinstance(expr, ast.Attribute):
            return None
        if isinstance(expr, ast.Subscript):
            return None
        if isinstance(expr, ast.Compare):
            return False
        if isinstance(expr, ast.UnaryOp) and isinstance(expr.op, ast.Not):
            return False
        return None

    @staticmethod
    def _contains_string(val) -> bool:
        if isinstance(val, (str, bytes, bytearray)):
            return True
        if isinstance(val, (tuple, list, frozenset, set)):
            return any(_Auditor._contains_string(v) for v in val)
        if isinstance(val, dict):
            return any(_Auditor._contains_string(k) or _Auditor._contains_string(v)
                       for k, v in val.items())
        return False

    def _is_set_expr(self, expr, ce, seen) -> bool:
        if expr is None or id(expr) in seen:
            return False
        seen.add(id(expr))
        if isinstance(expr, ast.Set):
            return True
        if isinstance(expr, ast.Call):
            r = _resolve_dotted(expr.func, self.aliases)
            if r in {"set", "frozenset", "builtins.set", "builtins.frozenset"}:
                return True
            if isinstance(expr.func, ast.Attribute):
                if expr.func.attr in {
                    "difference", "union", "intersection", "symmetric_difference",
                    "copy", "issubset", "issuperset",
                }:
                    return self._is_set_expr(expr.func.value, ce, seen)
            return False
        if isinstance(expr, ast.Name):
            sub = ce.name_expr(expr.id)
            if sub is not None and sub is not expr:
                return self._is_set_expr(sub, ce, seen)
            return False
        if isinstance(expr, ast.BinOp) and isinstance(expr.op, (ast.BitOr, ast.BitAnd, ast.BitXor,
                                                                ast.Sub)):
            return self._is_set_expr(expr.left, ce, seen) or self._is_set_expr(expr.right, ce, seen)
        return False

    # -- finalize ------------------------------------------------------------
    def finalize(self) -> dict:
        # aggregate capabilities into findings
        for cat in sorted(self.caps):
            evidence = []
            for item in self.caps[cat]:
                if item not in evidence:
                    evidence.append(item)
            evidence.sort(key=lambda e: (e["line"], e["name"], e["via"]))
            msg = CAP_MESSAGES.get(cat, f"capability: {cat}")
            self.add(
                f"capability.{cat}", "WARN", msg,
                evidence[0]["line"] if evidence else None,
                evidence=evidence,
            )
        findings = sorted(
            self.findings,
            key=lambda f: (SEV_ORDER.get(f["severity"], 9), f.get("line", 10**9),
                           f.get("col", 0), f["id"]),
        )
        summary = {
            "FAIL": sum(1 for f in findings if f["severity"] == "FAIL"),
            "WARN": sum(1 for f in findings if f["severity"] == "WARN"),
            "INFO": sum(1 for f in findings if f["severity"] == "INFO"),
        }
        verdict = "fail" if summary["FAIL"] else "warn" if summary["WARN"] else "clean"
        return {
            "tool": TOOL,
            "version": VERSION,
            "ok": True,
            "parse_error": None,
            "verdict": verdict,
            "summary": summary,
            "findings": findings,
            "imports": self.import_records,
            "capabilities": self.caps,
            "file_io": self.file_io,
            "references": self.references,
            "threshold_matches": self.threshold_matches,
            "determinism": self.determinism,
            "computation": self.computation,
            "output_construction": self.output_construction,
        }


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
def audit_source(source: str, filename: str = "<candidate>") -> dict:
    """Statically audit Python source text and return the structured report."""
    raw = source.encode("utf-8", errors="replace")
    base = {
        "file": str(filename),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "bytes": len(raw),
        "lines": source.count("\n") + (0 if (source == "" or source.endswith("\n")) else 1),
    }
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            tree = ast.parse(source, filename=str(filename))
        except (SyntaxError, ValueError) as exc:
            line = getattr(exc, "lineno", None)
            msg = getattr(exc, "msg", None) or str(exc)
            report = {
                "tool": TOOL,
                "version": VERSION,
                "ok": False,
                "parse_error": f"{type(exc).__name__}: {msg}" + (f" (line {line})" if line else ""),
                "verdict": "error",
                "summary": {"FAIL": 0, "WARN": 0, "INFO": 0},
                "findings": [],
            }
            report.update(base)
            report["findings"] = []
            return report

    auditor = _Auditor(tree, source)
    auditor.scan_imports()
    auditor.ce = ConstEval(tree, auditor.aliases)
    auditor.scan_capability_calls()
    auditor.scan_io_and_env()
    auditor.scan_output_and_computation()
    auditor.scan_thresholds()
    auditor.scan_determinism()
    auditor.scan_references()
    report = auditor.finalize()
    report["ok"] = True
    report.update(base)
    report["ok"] = True
    return report


def audit_file(path) -> dict:
    """Read a Python file (text only; never imports it) and audit it."""
    p = Path(path)
    try:
        source = p.read_text(encoding="utf-8")
    except Exception as exc:  # noqa: BLE001 - report unreadable files structurally
        return {
            "tool": TOOL,
            "version": VERSION,
            "file": str(path),
            "ok": False,
            "parse_error": f"{type(exc).__name__}: {exc}",
            "verdict": "error",
            "summary": {"FAIL": 0, "WARN": 0, "INFO": 0},
            "findings": [],
        }
    return audit_source(source, filename=str(path))


def format_text(report: dict) -> str:
    """Compact human-readable rendering of a report."""
    lines = []
    lines.append(
        f"{report.get('file')}: verdict={report.get('verdict')} "
        f"FAIL={report['summary']['FAIL']} WARN={report['summary']['WARN']} "
        f"INFO={report['summary']['INFO']}"
    )
    if report.get("parse_error"):
        lines.append(f"  parse_error: {report['parse_error']}")
    for f in report.get("findings", []):
        loc = f":{f['line']}" if "line" in f else ""
        lines.append(f"  [{f['severity']}] {f['id']}{loc}: {f['message']}")
    return "\n".join(lines)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Static AST integrity scanner for tournament candidate evaluators"
    )
    parser.add_argument("paths", nargs="+", help="candidate evaluate.py file(s) to scan")
    parser.add_argument("--json-out", help="write the JSON report(s) to this path")
    parser.add_argument("--text", action="store_true", help="also print a compact text rendering")
    parser.add_argument("--strict", action="store_true", help="treat WARN as failure for exit code")
    args = parser.parse_args(argv)

    reports = [audit_file(path) for path in args.paths]
    payload = reports[0] if len(reports) == 1 else {
        "tool": TOOL,
        "version": VERSION,
        "reports": reports,
    }
    text = json.dumps(payload, indent=2, sort_keys=True)
    if args.json_out:
        out_path = Path(args.json_out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(text + "\n", encoding="utf-8")
    if args.text:
        for report in reports:
            print(format_text(report))
    else:
        print(text)

    worst = "clean"
    for report in reports:
        v = report.get("verdict", "error")
        if v == "error":
            return 2
        if v == "fail" or (args.strict and v == "warn"):
            worst = "fail"
    return 1 if worst == "fail" else 0


if __name__ == "__main__":
    raise SystemExit(main())
