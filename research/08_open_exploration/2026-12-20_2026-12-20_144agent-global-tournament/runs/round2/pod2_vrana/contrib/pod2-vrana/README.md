# Pod 2 lead Round-2 support checks

Independent lead checks for the refutations of both Round-1 provisional tables:
- `verify_po1_p4.py/.json`: independent LP recomputation of W04's φ values on Kbar2,P3,C4,P6,C7 and the P4 monotonicity violations (P3=2.436977360452>2, C4=2.068510089292>2, P6=3.373720863911>3 and >φ(C7)=3.278602262107).
- `verify_po1_counterexample.py/.json`: independent exact recheck of p2-w11's C7 tensor-closure counterexample (w>1, w<6/5 via big ints; J independent size10; weight=1+4(w−1)^2>1).
- `script.py` runs both and emits combined exact JSON (captured in `output.json`).
- Cross-ref: full gate-v7 reruns and hom checks are in `runs/round2/refutation_audit/contrib/pod2-vrana/`.
