# Phase 53 submission — `c7-s-w1`: n21 shears from n18 n9phi² (broad3354 scan)

**Scope:** Phase 53, Pod S, task-228. Write scope only this directory.
**Verdict:** factored n21 shear family built from n18 n9phi²; D21=1681+2 c(sA)c(sB). Broad structured/random parallel scan3354/117649 unique s in114.32s: best R_phi=1.011856245252067 at s0,D5043,R2=.604154186391844,RJ=.486510357364,Rfull=-.013037673952,Ea6.566823679619,target3.866956903558,Cfull.021196499484; no shear lower than s0/n21 best .998936099358/n18 .859365582278/n12 .569253308209; no R_phi≤0. Best R2 .539781145691 at s[0,0,0,1,4,5],D5945,Rphi1.098. K21 s0 rank7 hitting823542 nonzero bad0 validated. No finite-only Θ claim.

## 1. Setup/coverage

K18=diag(n9bestRphi,n9bestRphi),D18=1681. D9 syndrome map kernel41, preimage counts39–64; D21=1681+2 c(sA)c(sB), sampledD4723–9873. 3354 unique s: s0;30 coordinate dirs;all729 0±1^6; block families ~1372;1100 random+500 sparse. Parallel8 CPU; fast vectorized stats validated vs p36.stats. Best s0 D5043,Rphi1.011856245252,R2.604154186392,RJ.486510357364,Rfull−.013037673952,Ea6.566823679619,target3.866956903558,Cfull.021196499484. s0 matches lead baseline ~2e−11. Best R2 .539781145691 at s[0,0,0,1,4,5],D5945,Rphi1.098003548235,RJ.402254925119,Rfull−.175628283895,Ea6.902660643227,target4.064718733059,Cfull.020463950579. Top20 all ≥s0; no beat thresholds.

## 2. Witness/limits/files

Best K21 s0 rows in README/JSON; rank7; all823542 nonzero hit bad0. Coverage3354/117649 only; full not completed at wrap; no local orders/L rescans; L equivalence noted. `scripts/01_n21_broad_scan.py`; outputs `01_n21_broad_scan.json`,`02_validate_best_n21.json`,`summary.json`; `README.md`,`submission.md`,`submission.json`. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.
