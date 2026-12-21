#!/usr/bin/env python3
"""Lead support contribution: independent P4 refutation + C7 tensor counterexample recheck."""
import json, subprocess, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
out = {}
for name, script, jsonfile in [
    ("p4_refutation", "verify_po1_p4.py", "verify_po1_p4.json"),
    ("c7_tensor_counterexample", "verify_po1_counterexample.py", "verify_po1_counterexample.json"),
]:
    p = subprocess.run([sys.executable, "-B", "-W", "error", str(HERE/script)],
                       cwd=str(HERE), capture_output=True, text=True, check=False)
    data = json.loads((HERE/jsonfile).read_text(encoding="utf-8"))
    out[name] = {"exit_code": p.returncode, "data": data}
print(json.dumps(out, indent=2, sort_keys=True))
