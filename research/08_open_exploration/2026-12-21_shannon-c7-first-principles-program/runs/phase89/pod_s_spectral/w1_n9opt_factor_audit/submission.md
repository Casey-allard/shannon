# Phase 89 submission — `c7-s-w1`: audit n9 Kopt A/B/C + supporting n21/n18/n12

**Scope:** Phase 89, Pod S. Write scope only this directory.
**Verdict:** Headline Kopt A independently verified full MITM D47,rank3,hitting342 bad0,Rphi=.41896528721671067,R2=.1427565657923504,RJ=.08720945371309363,Rfull=−.1245232428356784,Ea3.0431395869292013,target1.7919911068556507,Cfull.18872433680952672,EC saved; matches advertised within3e−16. w1 order_optimized_K B also reproduces all advertised headline metrics/EC/D47 but is coordinate-INEQUIVALENT to A (all9!=362880 permutations tested, none); two inequivalent float ties. C (identity K_rref) is coordinate-equiv to B (swap cols1,2), gives Rphi.4246734368029619,R2.14209591345567207,RJ.09119397710387012, matching PHASE88 identity / w1 latest top-level metrics which thus describe K_rref C not order_optimized_K B; field/labeling caveat noted. Supporting factors verified: n21 D7721 rank7 hit823542 bad0 Rphi.9468978101681351,R2.6035790071966884; n18 D2069 rank6 hit117648 bad0 Rphi.8201487036600725,R2.5210083565050341; n12 D153 rank4 hit2400 bad0 Rphi.5590882802896218,R2.3340663669789743; all Rfull match advertised within rounding. Full rows/EC/D digests in 01_factor_audit.json; permutations in02_coordinate_equivalence.json. No Rphi≤0; no finite-only Theta.

## 1. Files

`scripts/{fast_stats_m3.py,n9_search_lib.py,n21_lib.py,n12_search_lib.py,n18_lib.py,01_factor_audit.py,02_coordinate_equivalence.py}`; outputs `{01_factor_audit.json,02_coordinate_equivalence.json,summary.json}`; README/submission. No files outside scope; no __pycache__.
