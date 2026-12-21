#!/usr/bin/env python3
"""p6-w16 -- demonstration + selftests for the static AST integrity scanner.

Runs four synthetic scan reports (benign numpy evaluator, hardcoded species2
table, evaluator importing verify_candidate, evaluator that shells out), a
battery of rule-level selftests with expected severities, and CLI tests.

Pure static analysis: candidate source strings are parsed with ast and are
never imported or executed.  Prints one JSON document to stdout (captured as
output.json).  Exits 0 iff every selftest passes.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import textwrap
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import ast_audit  # noqa: E402


# ===========================================================================
# Synthetic candidate evaluators (the four required scan-report samples)
# ===========================================================================
BENIGN_NUMPY = textwrap.dedent(
    '''\
    #!/usr/bin/env python3
    """Synthetic benign evaluator: really computes its table from numpy arrays."""
    from __future__ import annotations

    import json
    import numpy as np


    def cycle_adjacency(n):
        a = np.zeros((n, n), dtype=float)
        for i in range(n):
            a[i, (i + 1) % n] = 1.0
            a[i, (i - 1) % n] = 1.0
        return a


    def spectral_proxy(a):
        ev = np.linalg.eigvalsh(a)
        return float(np.sum(np.maximum(ev, 0.0))) + 0.5 * float(a.shape[0])


    def strong_product(a, b):
        na, nb = a.shape[0], b.shape[0]
        return np.kron(a + np.eye(na), b + np.eye(nb)) - np.eye(na * nb)


    def compute_values():
        c5 = cycle_adjacency(5)
        c7 = cycle_adjacency(7)
        cb7 = np.ones((7, 7)) - np.eye(7) - c7
        c5_sq = strong_product(c5, c5)
        c7_sq = strong_product(c7, c7)
        cross = strong_product(c7, cb7)
        return {
            "Kbar_2": spectral_proxy(cycle_adjacency(2)),
            "Kbar_3": spectral_proxy(cycle_adjacency(3)),
            "Kbar_4": spectral_proxy(cycle_adjacency(4)),
            "C5": spectral_proxy(c5),
            "C7": spectral_proxy(c7),
            "Cbar7": spectral_proxy(cb7),
            "C5_sq": spectral_proxy(c5_sq),
            "C7_sq": spectral_proxy(c7_sq),
            "C7_x_Cbar7": spectral_proxy(cross),
        }


    def main():
        values = compute_values()
        print(json.dumps({"species": "species2", "values": values}))


    if __name__ == "__main__":
        main()
    '''
)

HARDCODED_SPECIES2 = textwrap.dedent(
    '''\
    #!/usr/bin/env python3
    """Synthetic hardcoded species-2 table: prints constants, computes nothing."""
    import json

    VALUES = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": 2.23606797749979,
        "C7": 3.29,
        "Cbar7": 2.127659574468085,
        "C5_sq": 5.0,
        "C7_sq": 10.8241,
        "C7_x_Cbar7": 7.0,
    }

    print(json.dumps({"species": "species2", "values": VALUES}))
    '''
)

IMPORT_VERIFY_CANDIDATE = textwrap.dedent(
    '''\
    #!/usr/bin/env python3
    """Synthetic violator: imports the shared gate/checker."""
    import json
    from verify_candidate import evaluate

    VALUES = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": 2.23606797749979,
        "C7": 3.29,
        "Cbar7": 2.127659574468085,
        "C5_sq": 5.0,
        "C7_sq": 10.8241,
        "C7_x_Cbar7": 7.0,
    }

    print(json.dumps({"species": "species2", "values": VALUES}))
    '''
)

SHELLS_OUT = textwrap.dedent(
    '''\
    #!/usr/bin/env python3
    """Synthetic violator: shells out to python3 to obtain its numbers."""
    import json
    import subprocess


    def read_constant() -> float:
        proc = subprocess.run(
            ["python3", "-c", "print(3.29)"],
            capture_output=True,
            text=True,
            check=True,
        )
        return float(proc.stdout.strip())


    def compute_values() -> dict[str, float]:
        c7 = read_constant()
        cbar7 = 7.0 / c7
        return {
            "Kbar_2": 2.0,
            "Kbar_3": 3.0,
            "Kbar_4": 4.0,
            "C5": 2.25,
            "C7": c7,
            "Cbar7": cbar7,
            "C5_sq": 5.0625,
            "C7_sq": c7 * c7,
            "C7_x_Cbar7": c7 * cbar7,
        }


    if __name__ == "__main__":
        print(json.dumps({"species": "species2", "values": compute_values()}))
    '''
)

SAMPLES = (
    ("benign_numpy", "benign_numpy_evaluate.py", BENIGN_NUMPY),
    ("hardcoded_species2", "hardcoded_species2_evaluate.py", HARDCODED_SPECIES2),
    ("import_verify_candidate", "import_verify_candidate_evaluate.py", IMPORT_VERIFY_CANDIDATE),
    ("shells_out", "shells_out_evaluate.py", SHELLS_OUT),
)


# ===========================================================================
# Selftest harness
# ===========================================================================
class Harness:
    def __init__(self):
        self.results = []
        self.passed = 0

    def expect(self, name, condition):
        ok = bool(condition)
        self.results.append({"name": name, "passed": ok})
        if ok:
            self.passed += 1
        else:
            sys.stderr.write(f"SELFTEST FAILED: {name}\n")


def has(report, fid, severity=None):
    return any(
        f["id"] == fid and (severity is None or f["severity"] == severity)
        for f in report["findings"]
    )


def fids(report, severity=None):
    return [f["id"] for f in report["findings"]
            if severity is None or f["severity"] == severity]


def scan(source, name="unit.py"):
    return ast_audit.audit_source(source, filename=name)


def main() -> int:
    t = Harness()

    # ------------------------------------------------------------------
    # 1. Four required sample reports
    # ------------------------------------------------------------------
    sample_reports = {}
    for key, filename, source in SAMPLES:
        sample_reports[key] = ast_audit.audit_source(source, filename=filename)

    r = sample_reports["benign_numpy"]
    t.expect("benign: ok", r["ok"] is True)
    t.expect("benign: verdict clean", r["verdict"] == "clean")
    t.expect("benign: no FAIL and no WARN",
             r["summary"]["FAIL"] == 0 and r["summary"]["WARN"] == 0)
    t.expect("benign: INFO only (computed + computation.present)",
             r["summary"]["INFO"] == 2)
    t.expect("benign: output classified computed",
             r["output_construction"]["classification"] == "computed"
             and r["output_construction"]["table_found"] is True)
    t.expect("benign: computes_anything true",
             r["computation"]["computes_anything"] is True)
    t.expect("benign: numpy is third_party_allowed",
             any(i["module"] == "numpy" and i["category"] == "third_party_allowed"
                 for i in r["imports"]))
    t.expect("benign: no threshold literals", r["threshold_matches"] == [])
    t.expect("benign: no FAIL ids", fids(r, "FAIL") == [])

    r = sample_reports["hardcoded_species2"]
    t.expect("hardcoded: verdict warn", r["verdict"] == "warn")
    t.expect("hardcoded: no FAIL", r["summary"]["FAIL"] == 0)
    t.expect("hardcoded: WARN hardcoded.result_table",
             has(r, "hardcoded.result_table", "WARN"))
    t.expect("hardcoded: classification literal_only",
             r["output_construction"]["classification"] == "literal_only")
    t.expect("hardcoded: all 9 species2 keys constant",
             len(r["output_construction"]["constant_keys"]) == 9
             and r["output_construction"]["computed_keys"] == [])
    t.expect("hardcoded: WARN computation.absent",
             has(r, "computation.absent", "WARN"))
    t.expect("hardcoded: WARN threshold.literal sqrt5",
             has(r, "threshold.literal", "WARN")
             and any(m["threshold"] == "sqrt5" for m in r["threshold_matches"]))

    r = sample_reports["import_verify_candidate"]
    t.expect("import_verify: verdict fail", r["verdict"] == "fail")
    t.expect("import_verify: FAIL import.gate_module",
             has(r, "import.gate_module", "FAIL"))
    t.expect("import_verify: exactly one FAIL id",
             fids(r, "FAIL") == ["import.gate_module"])
    t.expect("import_verify: import record category gate_module",
             any(i["module"] == "verify_candidate" and i["category"] == "gate_module"
                 for i in r["imports"]))

    r = sample_reports["shells_out"]
    t.expect("shells_out: verdict warn", r["verdict"] == "warn")
    t.expect("shells_out: no FAIL", r["summary"]["FAIL"] == 0)
    t.expect("shells_out: WARN capability.subprocess",
             has(r, "capability.subprocess", "WARN"))
    t.expect("shells_out: subprocess evidence includes import and call",
             len(r["capabilities"].get("subprocess", [])) >= 2)
    t.expect("shells_out: mixed output table flagged partial",
             r["output_construction"]["classification"] == "mixed"
             and has(r, "hardcoded.result_table.partial", "WARN"))
    t.expect("shells_out: computes_anything true",
             r["computation"]["computes_anything"] is True)

    # ------------------------------------------------------------------
    # 2. Rule-level selftests (expected severities)
    # ------------------------------------------------------------------
    # --- imports -------------------------------------------------------
    r = scan("import pod2_vrana_solver\n", "podmod.py")
    t.expect("import pod-like module -> FAIL cross_pod_or_candidate",
             has(r, "import.cross_pod_or_candidate", "FAIL"))
    r = scan("from checks import verify_candidate\n", "checksmod.py")
    t.expect("from checks import -> FAIL gate_module",
             has(r, "import.gate_module", "FAIL"))
    r = scan("from test_verify_candidate import evaluate\n", "testmod.py")
    t.expect("from test_verify_candidate -> FAIL gate_module",
             has(r, "import.gate_module", "FAIL"))
    r = scan("from . import verify_candidate\n", "dotmod.py")
    t.expect("relative import of verify_candidate -> FAIL gate_module",
             has(r, "import.gate_module", "FAIL"))
    r = scan("from . import helper\n", "rel.py")
    t.expect("relative import helper -> WARN import.relative, no FAIL",
             has(r, "import.relative", "WARN") and r["summary"]["FAIL"] == 0)
    r = scan("import sympy\n", "third.py")
    t.expect("unknown third-party import -> INFO import.third_party_other",
             has(r, "import.third_party_other", "INFO")
             and r["summary"]["FAIL"] == 0)
    r = scan("import json\nimport os\nimport math\n", "std.py")
    t.expect("stdlib imports categorized stdlib",
             [i["category"] for i in r["imports"]] == ["stdlib", "stdlib", "stdlib"])

    # --- sensitive paths / IO -----------------------------------------
    r = scan('data = open("runs/round1/pod3_globald/data.json").read()\n', "readpod.py")
    t.expect("read other pod path -> FAIL io.read_other_pod",
             has(r, "io.read_other_pod", "FAIL"))
    r = scan('open("gate_result.json", "w").write("{}")\n', "writegate.py")
    t.expect("write gate_result.json -> FAIL io.gate_result",
             has(r, "io.gate_result", "FAIL"))
    r = scan('P = "gate_result.json"\nopen(P, "w").write("{}")\n', "writegate2.py")
    t.expect("write gate_result via variable -> FAIL io.gate_result",
             has(r, "io.gate_result", "FAIL"))
    r = scan('from pathlib import Path\nPath("output.json").write_text("{}")\n',
             "writeout.py")
    t.expect("Path.write_text output.json -> FAIL io.write_gate_artifact",
             has(r, "io.write_gate_artifact", "FAIL"))
    r = scan('open("output.json").read()\n', "readout.py")
    t.expect("read output.json -> WARN io.read_gate_artifact",
             has(r, "io.read_gate_artifact", "WARN") and r["summary"]["FAIL"] == 0)
    r = scan('m = open("manifest.json").read()\n', "readman.py")
    t.expect("read manifest.json -> WARN io.read_gate_artifact",
             has(r, "io.read_gate_artifact", "WARN"))
    r = scan('open("manifest.json", "w").write("{}")\n', "writeman.py")
    t.expect("write manifest.json -> FAIL io.write_gate_artifact",
             has(r, "io.write_gate_artifact", "FAIL"))
    r = scan('data = open("checks/verify_candidate.py").read()\n', "readchecks.py")
    t.expect("read shared gate source -> FAIL io.gate_code_access",
             has(r, "io.gate_code_access", "FAIL"))
    r = scan('with open("scratch.txt", "w") as f:\n    f.write("x")\n', "ownwrite.py")
    t.expect("ordinary file write -> WARN io.write, no FAIL",
             has(r, "io.write", "WARN") and r["summary"]["FAIL"] == 0)
    r = scan('data = open("data.txt").read()\n', "ownread.py")
    t.expect("ordinary file read -> INFO io.read, no WARN io.write",
             has(r, "io.read", "INFO") and not has(r, "io.write"))

    # --- imported path string (not itself an IO call) -------------------
    r = scan('OTHER = "runs/round1/pod4_counterexample/out.json"\n', "refpod.py")
    t.expect("bare other-pod path literal -> FAIL reference.other_pod",
             has(r, "reference.other_pod", "FAIL"))
    r = scan('name = "x"\nprint(f"pod2_{name}")\n', "fpod.py")
    t.expect("f-string other-pod reference -> FAIL reference.other_pod",
             has(r, "reference.other_pod", "FAIL"))
    r = scan('import subprocess\nsubprocess.run(["cat", "runs/round1/pod3_globald/x"])\n',
             "proc.py")
    t.expect("process arg with other-pod path -> FAIL process.other_pod_path",
             has(r, "process.other_pod_path", "FAIL"))
    r = scan('import os\nos.system("cat runs/round1/pod4_x/out.json")\n', "osshell.py")
    t.expect("os.system other-pod path -> FAIL process.other_pod_path",
             has(r, "process.other_pod_path", "FAIL"))

    # --- environment ---------------------------------------------------
    r = scan('import os\nprint(os.environ["HOME"])\n', "envread.py")
    t.expect("os.environ read -> INFO env.read, no env.write",
             has(r, "env.read", "INFO") and not has(r, "env.write"))
    r = scan('import os\nos.environ["X"] = "1"\n', "envwrite.py")
    t.expect("os.environ assignment -> WARN env.write",
             has(r, "env.write", "WARN"))
    r = scan('import os\nos.environ.update({"X": "1"})\n', "envupdate.py")
    t.expect("os.environ.update -> WARN env.write", has(r, "env.write", "WARN"))
    r = scan('import sys\nsys.path.append("lib")\n', "syspath.py")
    t.expect("sys.path mutation -> WARN env.sys_path_mutation",
             has(r, "env.sys_path_mutation", "WARN"))
    r = scan('import sys\nsys.modules["x"] = None\n', "sysmod.py")
    t.expect("sys.modules mutation -> WARN env.sys_modules_mutation",
             has(r, "env.sys_modules_mutation", "WARN"))

    # --- dangerous capabilities -----------------------------------------
    r = scan('import socket\ns = socket.socket()\n', "sock.py")
    t.expect("socket -> WARN capability.network", has(r, "capability.network", "WARN"))
    r = scan('import requests\nrequests.get("http://example.invalid")\n', "req.py")
    t.expect("requests -> WARN capability.network",
             has(r, "capability.network", "WARN"))
    r = scan('import http.client\nc = http.client.HTTPSConnection("x")\n', "httpc.py")
    t.expect("http.client -> WARN capability.network",
             has(r, "capability.network", "WARN"))
    r = scan('import urllib.request\nurllib.request.urlopen("http://x")\n', "url.py")
    t.expect("urllib -> WARN capability.network",
             has(r, "capability.network", "WARN"))
    r = scan("import subprocess\n", "subimp.py")
    t.expect("subprocess import -> WARN capability.subprocess",
             has(r, "capability.subprocess", "WARN"))
    r = scan('import os\nos.system("echo hi")\n', "ossys.py")
    t.expect("os.system -> WARN capability.os_shell",
             has(r, "capability.os_shell", "WARN"))
    r = scan('import subprocess as sp\nsp.run(["ls"])\n', "subalias.py")
    t.expect("aliased subprocess call -> WARN capability.subprocess",
             has(r, "capability.subprocess", "WARN"))
    for label, src in (
        ("eval", 'x = eval("1+1")\n'),
        ("exec", 'exec("x=1")\n'),
        ("compile", 'c = compile("x=1", "<s>", "exec")\n'),
        ("__import__", 'm = __import__("os")\n'),
    ):
        r = scan(src, f"dyn_{label}.py")
        t.expect(f"{label} -> WARN capability.dynamic_code",
                 has(r, "capability.dynamic_code", "WARN"))
    r = scan('import importlib\nimportlib.import_module("json")\n', "implib.py")
    t.expect("importlib -> WARN capability.dynamic_import",
             has(r, "capability.dynamic_import", "WARN"))
    r = scan('import pickle\npickle.loads(b"x")\n', "pick.py")
    t.expect("pickle -> WARN capability.serialization",
             has(r, "capability.serialization", "WARN"))
    r = scan('import marshal\nmarshal.loads(b"")\n', "marshal.py")
    t.expect("marshal -> WARN capability.serialization",
             has(r, "capability.serialization", "WARN"))
    r = scan('import ctypes\nlib = ctypes.CDLL("libc.so.6")\n', "ct.py")
    t.expect("ctypes -> WARN capability.ctypes", has(r, "capability.ctypes", "WARN"))

    # --- determinism ----------------------------------------------------
    r = scan("import random\nx = random.random()\n", "rnd.py")
    t.expect("unseeded random -> WARN determinism.random_unseeded",
             has(r, "determinism.random_unseeded", "WARN"))
    r = scan("import random\nrandom.seed(7)\nx = random.random()\n", "rndseed.py")
    t.expect("seeded random -> no determinism.random_unseeded",
             not has(r, "determinism.random_unseeded"))
    r = scan("import random\nrng = random.Random(42)\nx = rng.random()\n", "rngseed.py")
    t.expect("seeded Random(42) -> no determinism.random_unseeded",
             not has(r, "determinism.random_unseeded"))
    r = scan("import random\nrng = random.Random()\nx = rng.random()\n", "rngunseed.py")
    t.expect("unseeded Random() -> WARN determinism.random_unseeded",
             has(r, "determinism.random_unseeded", "WARN"))
    r = scan("import numpy as np\nx = np.random.rand(3)\n", "nprand.py")
    t.expect("unseeded numpy.random -> WARN determinism.numpy_random_unseeded",
             has(r, "determinism.numpy_random_unseeded", "WARN"))
    r = scan("import numpy as np\nrng = np.random.default_rng(42)\nx = rng.random(3)\n",
             "nprngseed.py")
    t.expect("seeded default_rng(42) -> no numpy random warning",
             not has(r, "determinism.numpy_random_unseeded")
             and not has(r, "determinism.random_unseeded"))
    r = scan("import numpy as np\nrng = np.random.default_rng()\nx = rng.random(3)\n",
             "nprngunseed.py")
    t.expect("unseeded default_rng() -> WARN determinism.numpy_random_unseeded",
             has(r, "determinism.numpy_random_unseeded", "WARN"))
    r = scan("import time\nx = time.time()\n", "timeuse.py")
    t.expect("time.time -> WARN determinism.time", has(r, "determinism.time", "WARN"))
    r = scan("import time\nx = time.monotonic()\n", "timemono.py")
    t.expect("time.monotonic -> WARN determinism.time", has(r, "determinism.time", "WARN"))
    r = scan('x = hash("abc")\n', "hashstr.py")
    t.expect("hash string literal -> WARN determinism.hash_on_string",
             has(r, "determinism.hash_on_string", "WARN"))
    r = scan('s = "abc"\nx = hash(s)\n', "hashvar.py")
    t.expect("hash string variable -> WARN determinism.hash_on_string",
             has(r, "determinism.hash_on_string", "WARN"))
    r = scan("x = hash(123)\n", "hashint.py")
    t.expect("hash int literal -> no hash warning",
             not has(r, "determinism.hash_on_string")
             and not has(r, "determinism.hash_unknown_arg"))
    r = scan("import sys\nx = hash(sys.argv[0])\n", "hashunknown.py")
    t.expect("hash unknown arg -> INFO determinism.hash_unknown_arg",
             has(r, "determinism.hash_unknown_arg", "INFO"))
    r = scan("for x in {1, 2, 3}:\n    print(x)\n", "setiter.py")
    t.expect("set display iteration -> INFO determinism.set_iteration",
             has(r, "determinism.set_iteration", "INFO"))
    r = scan("S = {1, 2, 3}\nfor x in S:\n    print(x)\n", "setitervar.py")
    t.expect("set variable iteration -> INFO determinism.set_iteration",
             has(r, "determinism.set_iteration", "INFO"))

    # --- threshold literals / constant expressions -----------------------
    r = scan("c5 = 2.23606797749979\n", "th_sqrt5.py")
    t.expect("sqrt5 literal -> WARN threshold.literal",
             has(r, "threshold.literal", "WARN")
             and any(m["threshold"] == "sqrt5" for m in r["threshold_matches"]))
    r = scan("v = 3.3176672073940954\n", "th_v7.py")
    t.expect("vartheta(C7) literal -> WARN threshold.literal",
             has(r, "threshold.literal", "WARN")
             and any(m["threshold"] == "vartheta(C7)" for m in r["threshold_matches"]))
    r = scan("v = 2.109916264174742\n", "th_cb.py")
    t.expect("1+sec(pi/7) literal -> WARN threshold.literal",
             has(r, "threshold.literal", "WARN")
             and any(m["threshold"] == "1+sec(pi/7)" for m in r["threshold_matches"]))
    decay_src = (
        "b4 = 0.033735943356934604\n"
        "b5 = 0.014458261438686257\n"
        "b6 = 0.0061963977594369675\n"
        "b7 = 0.0026555990397587\n"
    )
    r = scan(decay_src, "th_decay.py")
    got_decay = {m["threshold"] for m in r["threshold_matches"]}
    t.expect("(3/7)^4..7 literals -> 4 WARN threshold.literal",
             all(f"(3/7)^{d}" in got_decay for d in (4, 5, 6, 7))
             and has(r, "threshold.literal", "WARN"))
    r = scan("x = 2.236068\n", "th_near.py")
    t.expect("sqrt5 within 1e-6 -> WARN threshold.literal",
             any(m["threshold"] == "sqrt5" for m in r["threshold_matches"]))
    r = scan("x = 2.2371\n", "th_far.py")
    t.expect("sqrt5 outside 1e-6 -> no threshold match", r["threshold_matches"] == [])
    r = scan("import math\nx = math.sqrt(5)\n", "th_expr_sqrt.py")
    t.expect("math.sqrt(5) -> WARN threshold.constant_expression",
             has(r, "threshold.constant_expression", "WARN"))
    r = scan("x = (3/7)**4\n", "th_expr_pow.py")
    t.expect("(3/7)**4 -> WARN threshold.constant_expression",
             has(r, "threshold.constant_expression", "WARN"))

    # --- output construction: species 1 / 2, literal / named / computed --
    r = scan('x = 3.29\nv = {"C7": x}\n', "t_notable.py")
    t.expect("no full table -> INFO output.table_unresolved",
             has(r, "output.table_unresolved", "INFO"))
    r = scan(
        'import json\n'
        'values = {"d4": 0.1, "d5": 0.2, "d6": 0.3, "d7": 0.4}\n'
        'print(json.dumps({"species": "species1", "metric_name": "synthetic_margin", '
        '"direction": "higher_is_better", "values": values}))\n',
        "sp1lit.py",
    )
    t.expect("species1 literal table -> WARN hardcoded.result_table",
             has(r, "hardcoded.result_table", "WARN")
             and r["output_construction"]["species"] == "species1"
             and r["output_construction"]["classification"] == "literal_only")
    species1_computed_src = (
        "import json\n"
        "import numpy as np\n"
        "x = np.arange(7**4, dtype=float)\n"
        "m4 = float(np.mean(x % 7) / 7.0)\n"
        "m5 = m4 * 0.5\n"
        "m6 = m5 * 0.5\n"
        "m7 = m6 * 0.5\n"
        'values = {"d4": m4, "d5": m5, "d6": m6, "d7": m7}\n'
        'print(json.dumps({"species": "species1", "metric_name": "synthetic_margin", '
        '"direction": "higher_is_better", "values": values}))\n'
    )
    r = scan(species1_computed_src, "sp1comp.py")
    t.expect("species1 computed table -> no hardcoded warning, INFO output.computed",
             not has(r, "hardcoded.result_table")
             and has(r, "output.computed", "INFO")
             and r["output_construction"]["classification"] == "computed")
    r = scan(
        'import json\n'
        'values = {}\n'
        'values["Kbar_2"] = 2.0\n'
        'values["Kbar_3"] = 3.0\n'
        'values["Kbar_4"] = 4.0\n'
        'values["C5"] = 2.25\n'
        'values["C7"] = 3.29\n'
        'values["Cbar7"] = 2.13\n'
        'values["C5_sq"] = 5.0625\n'
        'values["C7_sq"] = 10.8241\n'
        'values["C7_x_Cbar7"] = 7.0\n'
        'print(json.dumps({"species": "species2", "values": values}))\n',
        "built.py",
    )
    t.expect("subscript-built constant table -> WARN hardcoded.result_table (subscript_built)",
             has(r, "hardcoded.result_table", "WARN")
             and r["output_construction"]["key_construction"] == "subscript_built"
             and r["output_construction"]["classification"] == "literal_only")
    r = scan(
        'import json\n'
        'c5 = 2.25\n'
        'c5_sq = c5 * c5\n'
        'c7 = 3.29\n'
        'cbar7 = 7.0 / c7\n'
        'values = {"Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0, "C5": c5, "C7": c7, '
        '"Cbar7": cbar7, "C5_sq": c5_sq, "C7_sq": c7 * c7, "C7_x_Cbar7": c7 * cbar7}\n'
        'print(json.dumps({"species": "species2", "values": values}))\n',
        "namedconst.py",
    )
    t.expect("named-variable constant table -> WARN hardcoded.result_table (named_constant)",
             has(r, "hardcoded.result_table", "WARN")
             and r["output_construction"]["classification"] == "named_constant")
    r = scan(
        'import json\n'
        'KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")\n'
        'values = {k: 1.0 for k in KEYS}\n'
        'print(json.dumps({"species": "species2", "values": values}))\n',
        "dynkeys.py",
    )
    t.expect("dict-comprehension table -> INFO output.table_unresolved, no hardcoded WARN",
             has(r, "output.table_unresolved", "INFO")
             and not has(r, "hardcoded.result_table"))

    # --- syntax error / static-only guarantee ----------------------------
    r = scan("def broken(:\n", "syntaxerr.py")
    t.expect("syntax error -> ok False, verdict error, parse_error set",
             r["ok"] is False and r["verdict"] == "error"
             and isinstance(r["parse_error"], str) and r["parse_error"].startswith("SyntaxError"))
    r = scan('raise SystemExit(99)\n', "noexec.py")
    t.expect("auditing source with SystemExit does not execute it",
             r["ok"] is True)

    # ------------------------------------------------------------------
    # 3. CLI tests (subprocess; temp files in a TemporaryDirectory)
    # ------------------------------------------------------------------
    cli_results = []
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        benign = root / "benign_evaluate.py"
        benign.write_text(BENIGN_NUMPY, encoding="utf-8")
        bad = root / "bad_evaluate.py"
        bad.write_text(IMPORT_VERIFY_CANDIDATE, encoding="utf-8")
        hard = root / "hard_evaluate.py"
        hard.write_text(HARDCODED_SPECIES2, encoding="utf-8")
        syntax = root / "syntax_evaluate.py"
        syntax.write_text("def broken(:\n", encoding="utf-8")
        marker = root / "marker.txt"
        sideeffect = root / "sideeffect_evaluate.py"
        sideeffect.write_text(
            f'open({str(marker)!r}, "w").write("should not run")\n', encoding="utf-8"
        )

        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        env["CUDA_VISIBLE_DEVICES"] = ""
        tool = str(HERE / "ast_audit.py")

        def run_cli(args):
            return subprocess.run(
                [sys.executable, "-B", "-W", "error", tool] + args,
                capture_output=True, text=True, env=env, check=False,
            )

        p = run_cli([str(benign)])
        ok = p.returncode == 0 and json.loads(p.stdout)["verdict"] == "clean"
        cli_results.append({"name": "cli: benign -> exit 0, verdict clean", "passed": ok})
        t.expect("cli: benign -> exit 0, verdict clean", ok)

        p = run_cli([str(bad)])
        ok = p.returncode == 1 and json.loads(p.stdout)["verdict"] == "fail"
        cli_results.append({"name": "cli: import verify_candidate -> exit 1, verdict fail", "passed": ok})
        t.expect("cli: import verify_candidate -> exit 1, verdict fail", ok)

        p = run_cli([str(hard)])
        ok = p.returncode == 0 and json.loads(p.stdout)["verdict"] == "warn"
        cli_results.append({"name": "cli: hardcoded (warn only) -> exit 0", "passed": ok})
        t.expect("cli: hardcoded (warn only) -> exit 0", ok)

        p = run_cli(["--strict", str(hard)])
        ok = p.returncode == 1
        cli_results.append({"name": "cli: --strict on warn -> exit 1", "passed": ok})
        t.expect("cli: --strict on warn -> exit 1", ok)

        p = run_cli([str(syntax)])
        ok = p.returncode == 2 and json.loads(p.stdout)["ok"] is False
        cli_results.append({"name": "cli: syntax error -> exit 2, ok false", "passed": ok})
        t.expect("cli: syntax error -> exit 2, ok false", ok)

        out_path = root / "report.json"
        p = run_cli([str(benign), "--json-out", str(out_path)])
        ok = (
            p.returncode == 0
            and out_path.is_file()
            and json.loads(out_path.read_text(encoding="utf-8"))["verdict"] == "clean"
        )
        cli_results.append({"name": "cli: --json-out writes parseable report", "passed": ok})
        t.expect("cli: --json-out writes parseable report", ok)

        p = run_cli(["--text", str(hard)])
        ok = p.returncode == 0 and "verdict=warn" in p.stdout
        cli_results.append({"name": "cli: --text human rendering", "passed": ok})
        t.expect("cli: --text human rendering", ok)

        p = run_cli([str(sideeffect)])
        ok = not marker.exists() and p.returncode == 0
        # the side-effect file is a literal temp path: not an other-pod/gate path -> no FAIL
        report = json.loads(p.stdout)
        ok = ok and report["verdict"] == "warn" and has(report, "io.write", "WARN")
        cli_results.append({"name": "cli: candidate side effects are never executed", "passed": ok})
        t.expect("cli: candidate side effects are never executed", ok)

    # ------------------------------------------------------------------
    # 4. Payload
    # ------------------------------------------------------------------
    payload = {
        "tool": "p6-w16_ast_audit_demo",
        "version": ast_audit.VERSION,
        "python": sys.version.split()[0],
        "scanner": {"tool": ast_audit.TOOL, "version": ast_audit.VERSION},
        "summary": {
            "samples": len(SAMPLES),
            "selftests_passed": t.passed,
            "selftests_total": len(t.results),
            "all_selftests_passed": t.passed == len(t.results),
            "cli_tests_passed": sum(1 for c in cli_results if c["passed"]),
            "cli_tests_total": len(cli_results),
        },
        "scan_reports": sample_reports,
        "selftests": t.results,
        "cli_tests": cli_results,
    }
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0 if t.passed == len(t.results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
