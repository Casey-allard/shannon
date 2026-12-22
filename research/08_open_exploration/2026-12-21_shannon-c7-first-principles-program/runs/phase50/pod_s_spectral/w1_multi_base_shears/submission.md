# Phase 50 submission — `c7-s-w1`: broad n12 R_phi shear scan

**Scope:** Phase 50, Pod S, task-219. Write scope only this directory.
**Verdict:** screened2405 n9 hitting bases (known5+2400 random common-base shears over4 K6 bases;16.92s); known n9bestRphi still n9 min .429682791149; best random n9 .449338067. Scanned all343 s for11 bases (3773 evals,73.39s): best n12 R_phi remains known C1 s=[0,0,0] .582173454103 (D123); random-base min .601828730249; min R2 .191286344050. No n12 R_phi<.5692533082091198 and no R_phi≤0; prior five-base refs all above. No finite-only Θ claim.

## 1. Screen/top

Known validated; random common-base family K(φ) across lead/Kstar/R2min/Rphi-min K6 (600 φ each): best random n9 R_phi=.449338067,R2=.253206,D9=33; no beat known .429682791149. Top40 K rows in `01_screen_bases.json`.

## 2. All343 shear scan (11 bases)

Best n12 R_phi known C1 s=[0,0,0]: D123,R2 .342702698740,RJ .283880784226,Rfull .034106768568,Ea3.665535821365,target2.158496975282,Cfull.111625725111. Random base min R_phi .601828730249 (s0, all ten same value); min R2 .191286344050 at Rphi_min_r319 s=[3,6,5],R_phi .655872804562. Known C1 rescan matched Phase44 .582173454103. Phase44 refs: n9bestgap .609059909,n9bestR2 .616756646,orbit5 .625041983,orbit6 .625667455. All above .5692533082091198 record; no R_phi≤0.

## 3. Limits/files

11×343 scans +2405-base screening only; no L variations/local K9 edits×343 due wrap. `scripts/01_screen_bases.py`,`02_scan_shears_many.py`; outputs `01_screen_bases.json`,`02_scan_shears_many.json`,`summary.json`; `README.md`,`submission.md`,`submission.json`. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.
