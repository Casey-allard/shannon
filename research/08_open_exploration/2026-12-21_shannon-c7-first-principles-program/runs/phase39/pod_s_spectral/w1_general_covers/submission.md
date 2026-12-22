# Phase 39 submission — `c7-s-w1`: general 7D hitting K≤F7^21 found by greedy cover

**Scope:** Phase 39, Pod S, task-186. Write scope only this directory.
**Verdict:** constructed general n21 7D hitting K via systematic G=[I7|14 extra columns]; full 823542-nonzero check hitting_bad=0. D21 MITM size9533; R2=1.082317860029,Rphi=1.594580738673,RJ=.786685063193,Rfull=-.927891573025; H−L21=2.058242447593>0. No R2/Rphi drop or ≤0; no finite-only Θ claim.

## 1. Cover construction

Bad set A=B^7\{0}, |A|=78124. Pool 12000 (8000 random +4000 sparse). Greedy picks 14 columns maximizing uncovered hits; residual per step `[46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0]`, reaches 0. Chosen columns stored in `outputs/01_explore_greedy.json` (and G in `02_verify_hitting_eval.json`). ~69 s; one trial; no local moves needed.

## 2. Exact hitting & D21

G 7×21 [I7|C]; all823543 coefficient vectors enumerated: zero count1, nonzero823542, **hitting bad0**. D=K⊥∩{0,±1}^21 via MITM 10+11 (3^10+3^11): **|D|=9533**, max|G D^T mod7|=0. E[a]=8.334282935661; target=4.907747566648; C_full=.018688330383. D saved `n21_greedy_D.npz`.

## 3. Metrics

`R2=+1.082317860029`, `R_phi=+1.594580738673`, `R_J=+.786685063193`, `R_full=-.927891573025`. R2/Rphi huge positive, far above n9 .006290758767/.429682791149 and best direct .050201623218; no drop. Rfull negative allowed relaxation only; H−L21=2.058242447593 positive. Full EC levels in JSON.

## 4. Files

`scripts/01_explore_greedy.py`, `scripts/02_verify_hitting_eval.py`; outputs `01_explore_greedy.json`,`02_verify_hitting_eval.json`,`n21_greedy_D.npz`,`summary.json`; `README.md`,`submission.md`. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.
