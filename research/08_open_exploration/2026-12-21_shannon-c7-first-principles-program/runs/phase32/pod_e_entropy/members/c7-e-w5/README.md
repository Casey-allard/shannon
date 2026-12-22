# c7-e-w5 — Phase 32: per-level Y_i moments; base G(ln3) short .000944; support-class envelope valid closes n9 (RJ+Σ=.006288146>0)

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-164`. **Harness PASS 2/2** (`outputs/ptc_phase32_report.json/.txt`).

## n9 baseline independent per-level recomputation
`Y_i=−ln C_i`, `g_i=EY_i+ln E e^{−Yi}=μ_i+ln EC_i`; `R_J=−.020822570099733`, `R2=.006290758767103`, `R_J+Σg_i=R2`, actual gap **Σg=.027113328866836**.

| i | μ=E Y | Var Y | g_actual | G(L=ln3) | G_det_mass | G_support_class | max supp | det mass |
| :-: | ---: | ---: | ---: | ---: | ---: | ---: | :-: | ---: |
| 1 | .430449407 | 0 | 0 | 0 | 0 | 0 | 3 | 0 |
| 2 | .201015804 | .004798711 | .002319437 | .001819287 | .001819287 | .002319437 | 3 | 0 |
| 3 | .510114941 | .029922283 | .017281464 | .012555849 | .017220745 | .017281464 | 3 | .100206040 |
| 4 | .200706920 | .001457489 | .000726528 | .000552130 | .000552130 | .000723916 | 3 | 0 |
| 5 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 1 |
| 6 | .313551502 | .012613254 | .006785900 | .004951196 | .006639783 | .006785900 | 3 | .100206040 |
| 7–9 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 1 |

Node counts 1,3,7,11,23,23,39,39,39; support hist: level2 {3:.793,2:.207}; level3 {3:.729,2:.171,1:.100}; level4 {3:.536,2:.464}; level6 {3:.754,2:.146,1:.100}; levels5,7–9 support1.

**Base envelope L=ln3:** ΣG=**.019878462865947**; shortfall vs `−R_J=.020822570099733` is **.000944107233786**; `R_J+ΣG=−.000944107234<0`. L=ln7 gives ΣG=.015618537452. **Per-level L_i=ln(max support):** non-det levels all max support3, deterministic levels G=0 ⇒ same **.019878462866**, no improvement. Formula `G=ln[(d²e^{v/d}+v e^{−d})/(d²+v)]`, `d=L−μ`, independently verified: two-point {a=μ−v/d, L} with p=v/(d²+v) attains `g=G` exactly each level; actual `g_i≥G_i`.

## Support-aware refinements (valid, close n9)
- **Deterministic-mass split:** extract mass p1 at support1 (Y=0); remaining conditional μ'=μ/(1−p1), v'=(v+μ²)/(1−p1)−μ'²; lower bound `μ+ln[p1+(1−p1)exp(G(μ',v')−μ')]`. Σ=**.026231946593**; `R_J+Σ=.005409376493>0`; ≤ actual gap.
- **Support-class conditional envelope:** partition prefixes by conditional support s=1,2,3; within class s, `Y∈[0,ln s]`; class conditional moments μ_s,v_s; `Gcond=μ+ln Σ_s mass_s exp(G(μ_s,v_s;ln s)−μ_s)`. **Validity:** `G_s≤μ_s+ln Z_s` ⇒ `exp(G_s−μ_s)≤Z_s=E_s[e^{−Y}]` ⇒ `Gcond≤μ+lnΣ_s mass_s Z_s=g`. n9 **ΣGcond=.027110716433** ≤ actual gap .027113328867 (remaining gap 2.612e−6); **`R_J+ΣGcond=.006288146333>0`** ⇒ certifies R2>0 at n9 baseline. Level-wise Gcond [0,.002319437,.017281464,.000723916,0,.006785900,0,0,0].
- This is support-aware closure **at n9 baseline**, not a universal all-n proof.

## Phase-32 audit
- **w1 `envelope_n9.json`:** base ΣG, gap, R_J, EC/EL per level match ours; per-level smax same; **w1 `sumG_class`=1.72e−5** (RJ+sumGclass=−.020805) is very weak and does not use class-conditional moments; does not close gap.
- **w2 `01_moment_envelope.json`:** baseline matches; `formula_numeric_tests` show `best_2pt`/`best3` > G; that is an optimizer boundary miss, **not** evidence against G: our explicit two-point extremal attains G exactly. **w2 `02_support_envelope.json`:** det_mass ΣG=.026232050823 and third ΣG=.027085124697 lie below actual gap and above −R_J (numerically close n9; our det .026231946593 agrees). **FLAG:** w2 `sum_G_stratified=.036474842212` **exceeds actual gap .027113328867** (level2 .002918058>g .002319437; level4 .004157917>g .000726528), so it is **not a valid lower bound**; w2 `safe_bounds.stratified=True` is **wrong**. w2 `05_support_conditioned.json` present; not separately audited here. `03_lp_refine.json` present.
- **w3 `01_envelope_support.json`:** class-conditional envelope independently reproduced: `sumG_support=.027110716433 ≤ gap .027113328867`, `RJ+sumG_support=.006288146333>0`; valid; `support_shortfall=2.6124e−6`. w3 `shortfall=.007234866` is gap−sumG (base remaining), not vs −R_J (.000944107); label ambiguous; RJ+sumG_support correct.
- **w4 `envelope_all.json`:** 13 crystals (n9best,n9 K6+line,n9 K*+line,n6 K,n6 K*,n9 3lines,n12 K*+K*,n12 K6+K6,n12 K6+K*,n15 K*+n9best,n15 K6+n9best,n15 K*+K*+line,H n3). Base G certifies `R_J+ΣG>0` for all except **n9best** (negative −.000944107; `negative_RJ_plus_sumG=['n9best']`). **Support-conditioned Gcond:** `any_Gcond_gt_g` all False, `negative_RJ_plus_sumGcond=[]`, all 13 have `R_J+sumGcond>0`, min **n9best .006288146333**; also worst base shortfall n9best .000944107. w4 `sumG_support` is per-level ln(max support) (for n9 same as base), distinct from w3/w4 Gcond. No counterexample to R2 positivity among 13.
- No all-n proof; support-class bound tested/valid at n9 and w4 13 crystals numerically; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase32_harness.py` (uses only stdlib).
