#!/usr/bin/env python3
"""Lightweight final rescan of peer output files for 30-column F7 matrices:
does not re-audit; reports distinct RREF keys and whether any key is neither
the audited baseline nor the audited lower candidate."""
import hashlib, importlib.util, json, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
spec = importlib.util.spec_from_file_location("poll", str(HERE / "02_poll_candidates.py"))
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
files, found = m.collect()
groups = {}
for it in found:
    R, piv = m.L.rref_mod7(it["K"])
    key = hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16]
    g = groups.setdefault(key, {"key": key, "rank": len(R), "pivots": piv, "provenance": []})
    g["provenance"].append({"who": it["who"], "file": it["file"], "locator": it["locator"]})
known = {"cb11ea9c1f510b2a", "d267cbd65cbf2497"}
out = {"generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
       "n_peer_files": len(files), "n_raw_matrix_occurrences": len(found),
       "distinct_rrefs": list(groups.values()),
       "only_known_keys": sorted(set(groups.keys()) - known) == [],
       "unknown_keys": sorted(set(groups.keys()) - known)}
(OUT / "ptc_phase94_final_rescan.json").write_text(json.dumps(out, indent=1))
print(f"final rescan: {len(files)} files, {len(found)} occurrences, "
      f"distinct={list(groups)}, unknown={out['unknown_keys']}")
