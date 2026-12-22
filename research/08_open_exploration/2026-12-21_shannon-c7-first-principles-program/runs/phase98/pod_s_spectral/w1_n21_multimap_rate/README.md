# Phase 98 / Pod S / worker `c7-s-w1` — multi-coset F2 maps A=n21 vs single-column recurrence rate: no better map found

**Write scope:** only `runs/98/...`→`runs/phase98/pod_s_spectral/w1_n21_multimap_rate/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes. Recurrence-only; no Θ overclaim.

## Bottom line

- Full n21 exact coset spectrum (823,543 targets) confirms **only two cosets below R21(0)** are ±t*, t*=[0,0,3,0,0,6,0]: R21(t*)=**.946302473908208**, R21(0)=.9468978101681138 (tokens .9468978101681192), delta=.0005953362599; **every other nonzero coset has R≥Rhigh=1.0027838771917956**.
- Modeled exact current nested source **B=n24new** (n45 source; D=22,755 rows24, exact weights), computed p_B and all coordinate pmax. Best single-column: **j=13**, pmax_B=.4968534945908336, Eff=**0.946602015266923**, rate/21=**.04507628644128205**. At fixed p*=.5260475418008436, exact-Decimal single-column Eff*=R21(0)−delta·p*=**.9465846349920519**, rate*=**.045075458809145328**, matching assigned target `.04507545880914533` within rounding.
- **No multi-coset/multi-column linear map found with lower Eff.** Coverage:
  * single columns j0..23 exhaustive: j13 best.
  * **rank1 dense linear functionals a∈F7^24**: 21 unit seeds +100 random +6×1200 SA = **7,324 evals**; best remains a=e13 (j13); no improvement.
  * **rank1 pair functionals a=e_j+s e_k** all j<k,s∈1..6 (**1,656** exact evaluations): best Eff=.94674614866 (worse than single).
  * random rank2/3/4/7 maps (160 samples total): best sampled Eff1.43–1.66 with mass on high cosets .72–.90, far worse.
  * Analytic high-coset penalty: for any linear map with mass a on ±t*, b on cosets outside{0,±t*}, Eff ≥ R21(0)−a·delta+b(Rhigh−R0). Beat single requires a>pmax_B and **b < (a−pmax_B)·delta/(Rhigh−R0) ≤ (1−pmax_B)/93.873**; for B n24new allowed b<.00536 (at p*, b<.00505). Random rank≥2 maps put b~.90; no map found close.
- **Ideal lower bound:** R21min/21 = **.045062022567057875** (note assigned `.0450610701859` is 9.5238e−7 lower arithmetic: .0450610701859×21=.946282473904 vs Rmin .946302473908; correct quotient .045062022567057875). Correct room single-star−ideal = **1.34362e−5** (not1.43886e−5). This ideal is only approached by a hypothetical nonlinear constant map to ±t*; not a valid linear F2 hitting construction (constant/set map not linear and cannot preserve code structure), so not a candidate.
- **No lower recurrence map found; best remains single-column A=n21 coordinate13**; no new n33/n45/n54… record; no Θ overclaim; corridor unchanged.

## 1. Formula / exact audit

- Eff(U)=Σ_y p_B(y) R21(−U y); nested R'=R_B+Eff(U) (source B first, A last). At fixed pmax p*, incremental rate=Eff/21.
- Single-column U[:,j]=−t*: Eff=(1−p_j)R21(0)+p_j R21(t*)=R21(0)−p_j·delta.
- Exact Decimal tokens (Phase95 coset tokens): R21(0)=`0.9468978101681192…`, R21(t*)=`0.9463024739082154…`, delta=`0.0005953362599038…`; computed exact single-star Eff .9465846349920519 and rate .045075458809145328; summary.json stores full Decimal strings and compares ideal. Float spectrum vs tokens difference ~5e−12 (spectrum FFT rounding); rates consistent.
- No candidate lower; full D/hitting/Decimal validation not triggered for new map; single-col map is existing audited Phase96 n45 construction.

## Files/reproduce

- `scripts/01_search_Bmaps.py`, `02_bounds_samples.py`.
- `outputs/01_Bmaps.json`, `02_bounds_samples.json`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
