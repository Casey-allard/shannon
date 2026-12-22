# Phase 82 submission — `c7-s-w1`: frozen partial random-gauge structural SA/ILS n24 D23163 (no lower)

**Scope:** Phase 82, Pod S. Write scope only this directory.
**Verdict:** Three random-gauge structural SA/ILS workers on full8×24 n24 rank8; every rank8 proposal full direct hitting all7^8=5,764,801 tuples + full-kernel MITM12+12 D rebuild. Frozen counts: main chain1 step18 props39 rank8=39 hit_reject18 hit_pass21 sec63.15; b chain2 step1 props42 rank8=39 hit_reject19 hit_pass20 sec63.62; c chain1 step18 props39 rank8=37 hit_reject16 hit_pass21 sec62.44; **totals proposals120, rank_reject5, rank8/full hitting checks115, hit_reject53, hit_pass/D builds/stats62**, full tuples checked 662,952,115. Best remains baseline Rphi1.0993884731213397 safe (p36 1.0993884731217918),D23163,rank8; NO lower Rphi and NO Rphi≤0. States complete=false, no IMPROVED lines; archive baseline. Seed direct hitting bad0 and D23163. No finite-only Theta.

## 1. Files

`scripts/{fast_stats_m3.py,n21_lib.py,n24_lib.py,01_gauge_sa.py}`; outputs `{01_state.json,01_state_b.json,01_state_c.json,summary.json}`; logs. No files outside scope; no __pycache__.
