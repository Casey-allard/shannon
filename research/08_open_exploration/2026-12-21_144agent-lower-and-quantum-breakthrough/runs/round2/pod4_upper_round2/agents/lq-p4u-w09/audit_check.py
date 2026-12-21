#!/usr/bin/env python3
"""Lead-added runnable checker for seat 9 Round-2 audit outputs (read-only audit seat)."""
import json
from pathlib import Path
HERE = Path(__file__).resolve().parent
with open(HERE / "outputs" / "schema_checklist.json") as f:
    schema = json.load(f)
with open(HERE / "outputs" / "evidence_ledger.json") as f:
    ledger = json.load(f)
print("schema_checklist keys:", sorted(schema)[:20])
print("evidence_ledger keys:", sorted(ledger)[:20])
assert schema and ledger
print("OK: seat-9 audit outputs load and are non-empty")
