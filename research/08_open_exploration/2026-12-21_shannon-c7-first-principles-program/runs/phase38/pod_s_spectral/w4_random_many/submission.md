# Submission — c7-pod-s/c7-s-w4, Phase 38 (task-183)

**Scope:** `runs/phase38/pod_s_spectral/w4_random_many/` only. Prior dirs read-only.

## Results

- Common-base shear family K(s) fixed K6 v1=(4,5,0,2,5,1),v2=(5,3,4,5,5,6), s∈F7², line h3; H=K6⊥×0 dim4, H-coset evaluator validated pure s=(1,6) R2=.006290758767103943,Rphi=.5164315747890067,RJ=−.0208225700997338,Rfull=.0031757848687954 exactly.
- All49 pure s evaluated: min R2 baseline .006290758767 at (1,6)/(6,1); min Rphi .477095115039 at (1,2)/(6,5), above n9 global .429682791149.
- Mixtures common-base: m3 10 samples support133 best R2 .308651380494/bestRphi .555618999402; m5 5 samples support217 best R2 .591009827087/Rphi .899525093412; m10 1 sample support427 R2 1.544622369874/Rphi1.904050637067. Same-K K0 coset random q m10 3 samples R2 2.004–2.447/Rphi2.422–2.824; m20 2 samples R2 2.846–2.959/Rphi3.227–3.314.
- Total70 new evaluations (49 pure+16 common-base mix+5 many-coset); **no R2 below .006290758767, no Rphi below .429682791, no R2/Rphi≤0.** m20 common-base not evaluated due cost; different n6-base mixtures not covered; no counterexample; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_common_mix.py`, `scripts/02_multi_search.py`; `outputs/02_multi_search.json`.
