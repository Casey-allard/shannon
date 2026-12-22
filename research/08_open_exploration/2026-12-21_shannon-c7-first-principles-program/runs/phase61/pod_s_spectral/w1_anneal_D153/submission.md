# Phase 61 submission — `c7-s-w1`: new n12 Rphi record `.5590882802896164` via D153-seeded diverse anneal

**Scope:** Phase 61, Pod S, task-243. Write scope only this directory.
**HEADLINE:** New n12 Rphi record **.5590882802896164** (D=153,R2=.3340663669789663,R_J=.25179456745262874,R_full=−.1444046802902026,Ea=4.029036883450887,target=2.372549157898806,Cfull=.10772813676838937), improving old D153 `.5650165430592486` by `.005928262769632` and D141 `.5692533082091198` by `.010165027919503`. rank4, hitting2400 bad0, direct full D12 D=153, exact12! order DP confirms identity order min Rphi; EC in JSON.

## 1. Best K12 rows (RREF, identity order)

`[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]`

## 2. Search/provenance

`02_anneal_diverse.py` complete in163.18s: 36 SA chains×1400 steps +20 random penalty-anneal trials;74446 proposals,22165 valid evals,21701 unique valid RREFs; 10 seeds incl old D153,9 random hitting subspaces; repair wall-climb; diversity archive cap3 per (D,Rphi). New record appeared chain12 step711 (step357 .56426450, step522 .55908908, step711 .55908828). Archive top50 all D153 family. No Rphi≤0.

## 3. Validation/files/caveats

`04_exact_order_best.json`: rank4,bad0,D153 direct,Rphi.5590882802896164,R2.3340663669789663,RJ.25179456745262874,Rfull−.1444046802902026,Ea4.029036883450887,target2.372549157898806,Cfull.10772813676838937; exact12! DP minRphi identity. Files: `scripts/{fast_stats_m3.py,01_anneal.py,02_anneal_diverse.py,03_validate_best.py,04_exact_order_best.py}`, outputs `{02_anneal_state.json,03_validate_best.json,04_exact_order_best.json,summary.json}`, logs. Stochastic not exhaustive; no finite-only `Theta(C7)` claim; no files outside scope; no `__pycache__`.
