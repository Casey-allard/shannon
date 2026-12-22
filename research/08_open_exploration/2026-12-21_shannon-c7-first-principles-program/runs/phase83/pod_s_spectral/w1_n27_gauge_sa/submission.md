# Phase 83 submission — `c7-s-w1`: frozen partial structural/gauge SA n27 D84931 (no lower)

**Scope:** Phase 83, Pod S. Write scope only this directory.
**Verdict:** Seed full-kernel MITM split13+14 on full9×27 K27 gives D84931,Z14.101930717569086,Rphi safe1.2437452145072143 (p36 1.2437452145094783); exact full bitmask hitting all7^9=40,353,607 tuples gives bad_all_incl_zero1,bad_nonzero0. Frozen partial structural/gauge SA total4 proposals: main3, b1; 2 hitting-valid structural candidates with D changed and Rphi higher: D86735 Rphi1.3085107221326338 and D107291 Rphi1.290169643569202. NO lower than baseline1.2437452145094772; NO Rphi≤0. All hitting-valid candidates full-kernel MITM D; seed full verified; no D-slicing. States complete=false, no IMPROVED lines; partial chains only; no finite-only Theta.

## 1. Files

`scripts/{fast_stats_m3.py,n21_lib.py,n27_lib.py,n27_full_lib.py,hit_bitmask.py,01_seed_validation.py,02_gauge_sa.py}`; outputs `{01_seed_validation.json,02_state.json,02_state_b.json,summary.json}`; logs. No files outside scope; no __pycache__.
