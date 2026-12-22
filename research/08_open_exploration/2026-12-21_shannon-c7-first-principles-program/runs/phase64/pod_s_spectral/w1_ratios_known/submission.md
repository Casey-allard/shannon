# Phase 64 submission — `c7-s-w1`: I_q and I_q/R_phi ratios; D133 adversarial max ratio 21.6183

**Scope:** Phase 64, Pod S, task-252. Write scope only this directory.
**Verdict:** Formula I_q=logM−logZ−target=H(p)−H(Y|X) verified. **Max observed ratio =21.618258721112877 at independently validated D133 archive K12** (rank4,hitting2400 bad0,D133,Rphi=.5640953422540909,Iq=12.194759052223652,target=2.196383598737044,R2=.34586434164698,RJ=.28368175649036,Rfull=-.00564941245048,Z=3.2418318034649185), above D153new 21.496772364529 and D143 21.539456720127, below22. D133 is adversarial lower-target/higher-Iq, not lower-Rphi. n9 C1 Iq=9.084897059944522; n9 C0=9.143809173183712; n12 D141=12.146232673254032; D153new=12.018593493061891; n15 new=15.166342108796348; n18 new=18.171647432711964 (old n9phi²=18.169794119889044, old D141+n6=18.299286612904105); n21 new=21.103490553006413 (old n9phi²+L3=21.3175427356235, old D141+n9best=21.231129733198554). Products weighted average ≤max factor. Z discrepancy: n9 Z=2.4159773526158603 (not prompt3.2418318 which is n12). No ratio>D133; no counterexample Iq≤22Rphi; no proof universal constant; no Rphi≤0; no finite-only Θ claim.

## 1. Validation/witness

D133 K rows in `02_adversarial_ratio_candidate.json`; rank4, hitting2400 bad0, direct D12 enumeration D133, stats above. Archive197 unique K scanned from Phase61/62 top50; top ratios D133 21.61826, D143 21.53946, D153new21.49677. Detailed factor/product table in README and `01_iq_ratios.json` (`summary.json`).

## 2. Files

`scripts/01_iq_ratios.py`,`02_validate_ratio_candidate.py`; outputs `01_iq_ratios.json`,`02_adversarial_ratio_candidate.json`,`summary.json`; README/submission. No files outside scope; no __pycache__.
