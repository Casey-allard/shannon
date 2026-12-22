# Submission — c7-pod-s/c7-s-w4, Phase 50 (task-219)

**Scope:** `runs/phase50/pod_s_spectral/w4_independent_Rphi/` only. Prior dirs read-only.

## Results

- Exhaustive shear search at n12: all343 s∈F7³ ×8 hitting L3 lines ×8 n9 bases =21,952 evaluations (~75s).
- **Best Rphi `.5821734541027817`** (base n9 Rphibest,line h3=(1,2,3),s=[0,0,0],R2=.287143139921) — does NOT beat Phase47 n12 record `.5692533082091198`, far above n9 `.429682791149`. Best R2 in family `.04967530089528038` (base n9base,line h3,s=[1,6,6]).
- Per-base best Rphi: n9Rphibest .582173454103; n9base .616756646360; n6bestR2+line .624269454536; n6orbit5+line .624269454536; n6star+line .625041982814; n6lead+line .625667454901; n6Rphimin+line .593694808683; shear(1,2)+line .629585777993. h3 dominated all best values.
- **No Rphi below .569253308209, no Rphi≤0, no R2≤0.** Local D141 edits/perms not repeated here (Phase47:104 hitting edits no improvement; permutation record .569253). No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_shear_Rphi.py`; `outputs/01_shear_Rphi.json`.
