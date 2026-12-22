# Submission — c7-pod-s/c7-s-w4, solve-phase98

**Scope:** `runs/phase98/pod_s_spectral/w4_independent_rate_search/` only. Prior dirs read-only.

## Results

- Independent recurrence fixed-point audit: n21 p*=.5260475418008435, rate=.04507545880914502 (target .04507545880914533 rounding); n12 p*=.5260475418008437, rate=.046434984543479746 > n21. Recurrence-only; no Θ overclaim.
- Alternative A ideal lower bounds Rmin/n: n3 .0508302,n6 .0494746,n9 .0465517,n12 .0462947,n15 .0458323,n18 .0455638 all >target; only n21 ideal .946302473908208/21=.045062022567 <target. Thus known non-n21 A factors excluded even ideal; n21 remains only candidate.
- Multi-coset n21 required gain >.000313175176, equivalent q_eff >p*=.52604754; only ±t* cosets below R0; other cosets add loss. Independent exhaustive rank>=2/multi-column U search not completed; Phase96 w2 hyperplane excluded rank>=2 original-eight, Phase97 w2 rank1 multi-column all best coordinate basis no lower; coverage honest, no impossibility claim for arbitrary rank>=2.
- Improved A n24..n60 all baseline R0/n >target; required coset gains .000331(n42new)..0174(n45new); their coset spectra not computed—open coverage; no lower found in completed checks. Mixed A towers of known factors cannot beat n21 min rate.
- No Rphi≤0/counterexample; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_rate_bounds.py`; `outputs/01_rate_bounds.json`.
