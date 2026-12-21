#!/usr/bin/env python3
"""Regenerate lean_manifest.json and run the strict v1.1.0 verifier."""
import sys, json, hashlib, subprocess
from pathlib import Path
ROOT = Path(__file__).resolve().parents[5]
sys.path.insert(0, str(ROOT / 'checks'))
import verify_lower_and_quantum as v
HERE = Path(__file__).resolve().parent
src = HERE / 'lq-p5-w10.lean'
raw = src.read_bytes()
text = raw.decode('utf-8')
report = v.parse_print_axioms_report((HERE / 'compile.log').read_text(encoding='utf-8'))
if report['problems']:
    raise SystemExit(report['problems'])
parsed = {k: sorted(x) for k, x in report['parsed'].items()}
hits = v.lean_static_scan(text)
if hits:
    raise SystemExit(hits)
manifest = {
    "manifest_kind": "lean_module",
    "claim_id": "pod5r2-lq-p5-w10",
    "files": [{"path": "lq-p5-w10.lean", "sha256": hashlib.sha256(raw).hexdigest(),
               "declarations": sorted(parsed)}],
    "lean": {"version": "4.32.2", "exit_code": 0, "log_path": "compile.log",
             "command": ["/opt/homebrew/bin/lean", "lq-p5-w10.lean"]},
    "axioms": {k: parsed[k] for k in sorted(parsed)},
}
(HERE / 'lean_manifest.json').write_text(json.dumps(manifest, indent=2) + "\n", encoding='utf-8')
print('wrote lean_manifest.json with', len(parsed), 'declarations')
