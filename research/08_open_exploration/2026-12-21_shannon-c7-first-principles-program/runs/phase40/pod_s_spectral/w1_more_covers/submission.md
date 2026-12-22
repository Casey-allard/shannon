# Phase 40 submission — `c7-s-w1`: additional n21 general hitting covers + metrics

**Scope:** Phase 40, Pod S, task-189. Write scope only this directory.
**Verdict:** two new verified general n21 hitting Gs found by larger-pool greedy (Trial A D7151 R2=.931881780508,Rphi1.408874933921; Trial B D9143 R2=1.041647418551,Rphi1.517134308954). Both improve on Phase39 (D9533,1.0823/1.5946) and w4 reported D8609/R21.0353/1.5555; still huge positive, far above direct .050201623218/n9 .006290758767; no drop/counterexample. No finite-only Θ claim.

## 1. Greedy trials

Residual sequences both `[46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0]`.
- A seed20261240 pool20000 (16000 random+4000 sparse), max greedy, 130.89 s, hit.
- B seed20261241 pool30000 (24000+6000), max greedy, 131.64 s, hit.
- C top3 randomized seed20261242 pool20000 killed at wrap before finish; no saved result.

## 2. Verified metrics (`02_eval_new_covers.json`)

All: full823543 coefficient enumeration hitting_bad0, rank7; MITM10+11 D size, max|GDT mod7|=0, Z=7.832192218161, weights u1^wt; D-trie stats.

| cover | D | E[a] | target | C_full | R_J | R2 | R_phi | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Trial A | 7151 | 7.686570575840 | 4.526333978660 | .019205970070 | .700780356273 | .931881780508 | 1.408874933921 | −.573799871539 |
| Trial B | 9143 | 8.340031605354 | 4.911132743264 | .018880876488 | .767604327509 | 1.041647418551 | 1.517134308954 | −.941527048048 |
| Phase39 ref | 9533 | 8.334282935661 | 4.907747566648 | .018688330383 | .786685063193 | 1.082317860029 | 1.594580738673 | −.927891573025 |

Full G (7×21), extra columns, weight hist in JSON; D npz for A/B saved. H−L21=2.058242447593>0. Rfull negative allowed relaxation only; R2/Rphi positive/humongous. No local column-swap optimization due wrap; trial C incomplete; no R2/Rphi≤0/drop. No finite-only `Theta(C7)` claim.

## 3. Files

`scripts/01_multi_greedy.py`, `02_eval_new_covers.py`; outputs `01_multi_greedy.json`,`02_eval_new_covers.json`,`D_trialA_pool20000_max.npz`,`D_trialB_pool30000_max.npz`,`summary.json`; `README.md`,`submission.md`. No files outside scope; no `__pycache__`.
