# c7-e-w3 submission (Phase100)

**Rigorous result:** for B∈{n21,n24new,n30new}, every linear functional a with a|_W≠0 (W=span(D_B)), satisfies P_B(a·Y≠0) ≥ c_proven(B), with c_proven=0.07 for n21,n24new and 0.02 for n30new. Exact c12=.06817573294040581425… is also directly certified for n21 (2450 nodes) and n24new (11683 nodes). Certificates are finite forced-zero branch-and-bound trees in W-coordinates with leaf enumeration of F^⊥ (scripts/06_dfs_coord.py; outputs/06_coord_*.json). Validator: 66/66 PASS (scripts/07_validator.py).

**Scope fix:** W⊊ker K_B always (n21 dim13/ker14; n24new dim14/ker16; n30new dim19/ker20). Literal H over a∉rowspace(K_B) is 1 for a∈W^⊥; all bounds restrict to a nonzero on W. rank(U|_W) must be split: if U(W)⊄span(t_A) (includes rank(U|_W)≥2) then P_bad ≥ P_B(a·Y≠0) ≥ c_proven(B); if U(W)⊆span(t_A) then only effective rank≤1 collinear maps remain (separate rank1 analysis). Ambient rank≥2 is insufficient.

**Thresholds:** c21=δ21/(δ21+loss21)=.0105403942765867886621…; Hthr21=.9894596057234132…. c12=δ12/(δ12+loss12)=.06817573294040581425…; Hthr12=.9318242670595941857… . Naive low-weight basis bound needs weight7 for all three B; q7(n21)=.004140, q7(n24)=.003085, q7(n30)=.001713, all < both thresholds, and finite MILP on n21 E={w≤7} gives only q7=.00414; E={w≤9} only .02073 → plain low-weight spanning-basis/cocircuit fails.

**Outer-pair status:** A=n21: all three B strictly excluded (c_proven>c21: gain upper bound negative; n30 gives −5.34e−4). A=n12: B=n21,n24new strictly excluded (c=.07>c12; upper bound −9.50e−5); **B=n30new remains a gap** (only c=.02 proved, need >.0681757; c=.07 DFS did not complete in 120s; no counterexample found; leaf minima stayed .09091898). Full details in README.md and submission.json.
