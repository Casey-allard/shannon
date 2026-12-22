# Phase 54 submission — `c7-s-w1`: φ7 lower bounds and known-crystal margins

**Scope:** Phase 54, Pod S, task-231. Write scope only this directory.
**Verdict:** φ7 table/validity + 9 scalar bounds on22 known crystals. b0=−lnC valid analytic margin=R2 fails negative-R212 (min−.098153); 1−C,lnC,(1−C)², α-half valid but fail; C² invalid(1), quadfit invalid(.08182). chord2 valid grid/all22 positive min.222931(D171_minR2); chord_fine valid/all22 positive min.296452(n6), n9C1 .426883; approaches φ, no universal proof. Any b≤φ has M_b≤Rphi; w3 LP4 rho.416840955 positive11 known. No finite-only Θ claim.

## 1. Files/coverage

`scripts/01_phi_margins.py`; outputs `01_phi_margins.json`,`summary.json`; `README.md`,`submission.md`,`submission.json`. 3.15s. 22 known configs: n6/n9 C0,C1,bestgap; D141 identity/perm; D171/D149 identity/minRphi/minR2 negative; n15 split; n18/n21 products. Full margins/E_b/target in JSON; table README. φ≥−lnC≥1−C; φ≥lnC; φ≥(1−C)² on[1/3,1]; support≤3 relevant.

## 2. Bounds

b0 valid fails negativeR2; b1/lnC/(1−C)² all negative; alpha-half fails; C² invalid atC1; quadfit invalid; chord2 (two chords) valid grid and all22 positive min.222930568; chord_fine valid and all22 positive min.296452262; best tested scalar chord_fine; validity numerical not formal, finite-known only. No uniform Rphi lower bound; no Rphi≤0 counterexample; no finite-only Theta claim.
