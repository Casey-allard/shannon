# Phase 99 / Pod S / worker `c7-s-w1` — general rank≥2 / multi-coset F2 maps A=n21: gain-budget + search, no lower found

**Write scope:** only `runs/phase99/pod_s_spectral/w1_general_rank2/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes. Exact coset/Decimal audit; recurrence-only; no Θ overclaim.

## Bottom line

- **Exact gain-budget theorem.** Full n21 spectrum: only ±t* below R21(0); R0=.9468978101681192 (token; FFT array .9468978101681138), Rmin=.9463024739082154, delta=.0005953362599038, all other nonzero cosets R≥Rhigh=1.0027838771917956, c=Rhigh−R0=.0558860670, penalty ratio c/delta=93.873. For ANY distribution q on F7^7, let A=q(±t*), B=q(other nonzero), q0=1−A−B. Then
  **E[q] ≥ R0 − delta·A + c·B.**
  To beat gamma Eff*=R0−delta·p* (p*=.5260475418008436) need delta(A−p*)>cB; since A≤1−B, **necessarily B < Bmax = delta(1−p*)/(delta+c) = .00499564577779**. (Equivalently bad mass must be <~0.5%.)
- **Arbitrary distributions / nonlinear maps:** only as a bound: setting A=1,B=0 gives ideal Rmin=.946302473908 with rate Rmin/21=**.0450620225670579** (task `.0450610701859` arithmetic discrepancy9.5238e−7; correct quotient .0450620225670579). A nonlinear constant map to t* would attain this but is **not a linear F2 code construction**; not a candidate. Linear maps need structural restriction.
- **Rank≥2 linear maps:** If image W contains ±t*, choose nonzero functional β on W vanishing on t*; then H=ker(β∘U) is a hyperplane on span(D_B). Rows outside H map outside line span(t*) → all are bad (B mass at least outside-H mass). Since U rank≥2, β∘U nonzero on span(D_B). If outside-H mass >Bmax, no rank≥2 map can beat gamma.
- **Computational hyperplane search** on exact B=n24new (D22755, span rank14) and B=n21 (D7721, span rank13): coordinate/weight-2 exhaustive +200 random dense +4×500 SA each; **max Pr(β·y=0)=.9090810199735** (max outside mass **.0909189800265**), far above Bmax .00499565. (Initial bug: weight2 scan included annihilator β=0 on span(D_B) giving h=1; fixed by excluding β vanishing on span; final 01 output excludes annihilators.)
- **Rank2 pair search** for (α,β) on F7²: coordinate pairs exhaustive + seed/SA over pairs, enforcing α,β independent on span(D_B). Objective lower-bound F=delta·A−c·B, where A=Pr(β=0,α=±1), B=1−Pr(β=0,α∈{0,±1}); beat target **Ftarget=delta·p*=.0003131751761**.
  * **B=n24new:** best lower F=**−0.0049172605928** (A=.275212,B=.090919) from 7,156 evals; <target. Best coordinate pair F=−.0140165.
  * **B=n21:** best lower F=**−0.0062944005368** (A=.281491,B=.115628) from 7,772 evals; <target. Best coord pair F=−.0140201.
  * No rank2 pair approaches Ftarget positive; max A ~.28–.41 <p*, B≥.09. **No rank2 candidate; no verified rate lower; no full D/Decimal candidate triggered.**
  * Rank≥3: any rank≥3 image containing t* has a rank2 quotient containing t*; its pair (α,β) obeys same A/B lower bound; if image does not contain t*, A=0 → E≥R0 > single. Thus rank≥3 cannot beat if no rank2 pair does.
- **Partial rigorous certificate attempted (`02_hyperplane_certificate.py`):** force β zero on rows whose individual mass >Bmax: for n24new weights0,3,4,5 forced (span rank8), weight6 forced after checking all≤1-row removals keep rank12; at weight7 robustness FAILS (some ≤2-row removal lowers rank), so **certificate INCOMPLETE**; no rigorous all-β bound proven; only computational max hyperplane outside .090919. Save `02_hyperplane_certificate.json` records partial forced steps and failure honestly.
- **Conclusion:** no rank≥2/multi-coset linear map found beating single-column gamma; exact gain-budget necessary condition B<.00499565; search strongly negative (best rank2 F −.0049/−.0063 vs target +.000313); rigorous certificate open at weight7. Best rate remains gamma=.04507545880914533 (single-col j13). No new record; recurrence-only; corridor unchanged; no Θ overclaim.

## 1. Exact formula / units

- R'=R_B+E(U), E=Σ_y p_B(y) R21(−Uy); at fixed pmax p*, incremental rate=E/21. Single column j: E=R0−p_j delta. For B=n24new j13 pmax_B=.4968534945908336, E=.946602015266923 rate .04507628644128205 (B not at p*); at p* E*=.9465846349920519 rate .045075458809145328 (exact tokens).
- Exact tokens: R0=.946897810168119208484…, Rmin=.946302473908215369…, delta=.000595336259903839…; float spectrum rounding differences ~5e−12; gain/budget computations use float spectrum; rate target matches exact tokens.
- `01_rank2_bounds.json` includes all counts, best pairs, F/A/B, search coverage; `02_hyperplane_certificate.json` includes partial certificate steps and failure.

## 2. Bugs/limits documented

- Bug fixed before final 01 save: weight-2 annihilator functionals gave h=1; now excluded by checking β nonzero on span(D_B). Rank2 search already enforced independence via rank2_mod on span(D_B).
- Hyperplane certificate incomplete (weight7 robustness fails); no proof all functionals; report search-only hyperplane bound. Rank2 search not exhaustive over all pairs; no rank2 lower candidate; no full D/Decimal validation triggered.
- No global Θ proof; no finite-only `Theta(C7)` claim.

## Files/reproduce

- `scripts/01_rank2_bounds.py`, `02_hyperplane_certificate.py`.
- `outputs/01_rank2_bounds.json`, `02_hyperplane_certificate.json`, `certificate.log`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
