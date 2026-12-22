# W3 Phase-101 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase101). Scope `runs/phase101/pod_s_spectral/w3_counterexample_p1/` only. Pinned Python; no git/installs/pycache/outside writes.

## Core finding
**No P1>p* counterexample and no full coset-cost<gamma found.** Correct p_y=U^wt/Z full Z (n21 7.832192218161073; n24new 10.509473441956604; n30new 18.92239902041133). Full cost `Σ_c π_c R21(c t*)`, gamma threshold 21gamma=.946584634992052; P1>p*=.5260475418008436 necessary but not sufficient due π2/π3 penalties.

## Best functionals per B (known/cross-checked)
- **n21:** P1=**.4968534945908336**, gap −.029194047210; π=[.5031465054,.2484267473,0,0,0,0,.2484267473]; full cost .946602015266923; rate **.045076286441282046>gamma** by8.276e−7; false. SA84,314 evals.
- **n24new:** P1=**.4984566348240828**, gap −.027590906977; π=[.43825682,.2492283174,.0316432726,0,0,.0316432726,.2492283174]; full cost .951597682026201; rate **.045314175334581>gamma** by2.387e−4; false. SA61,368 evals.
- **n30new:** known global best P1=**.5101904411334428** at ambient coordinate **col22** (w2/w4/Phase100; our ambient scan confirms); π=[.4898095589,.2550952206,0,0,0,0,.2550952206]; full cost .946594075299050; rate **.045075908347574>gamma** by4.495e−7; false. Gap −.015857100667. **Our RREF-coordinate SA found .49916469578 (under-searched; wrong coordinate seed mapping missed ambient col22); report known global best .51019044, not our lower SA.** Ambient seed attempt .499283 also below known.
- No P1>p*: gaps n21−.02919,n24−.02759,n30−.015857. n24 P1 .49846 full cost .9516 much worse due π2=π5=.03164 → full distribution check essential.

## Coverage/limits
n21: coordinate+180 random starts+hillclimb84,314 evals; n24: coordinate+180 random+hillclimb61,368 evals; n30: RREF-coordinate random35 starts+hillclimb3,545 evals (+ambient attempt), under-sampled vs known best; exhaustive F7^19 impossible. No P1 upper proof/branch-and-bound completed; Phase100 hyperplane outside-mass certificate suffices for rank≥2 no-go but does not directly bound P1. Honest empirical no-counterexample only.

## Conclusion
Best known P1 n21 .496853494591,n24 .498456634824,n30 .510190441133, all<p*; full rates .04507628644,.04531417533,.04507590835 all>gamma. No candidate full cost beats gamma; no new record. Recurrence-only; no Θ overclaim/no finite-only Θ; corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.

## Files
README.md,submission.md/json,scripts/01_p1_search.py,02_ambient_seeds.py;outputs/01_p1_search.json/log,02_ambient_seeds.json/log,03_known_best.json.
