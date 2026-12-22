# c7-e-w5 — Phase 54: φ/g two-basis audit; candidate g≤φ holds on dense grid with interior margin 1.24e−5; all crystal G<Rφ; no G>Rφ; LP refinements only marginal

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-230`. **Harness PASS 4/4** (`outputs/ptc_phase54_report.json/.txt`).

## Definitions / correction
`g(C)=α(−ln C)+β(1−C)`, `φ(C)=min H collision C` (two-level m=2..7 formula). For a crystal `G=αΣE[−ln C_i]+βΣ(1−EC_i)−target`. **Correct Elog = ΣE[−ln C_i] = R2+target**, NOT `−ln(E[C_i])`; n9 C1 `Elog=1.969911415927=R2 .261451487651+target1.708459928276`. Wrong `−ln(EC)` sum=1.911089501414 (gives spurious G .45703) must not be used.

## Candidate α=−.8025, β=2.4934 pointwise
- Dense C grid [1/7,1] (40,001 points in this audit; w1 300,029; w3 refined): **no violation** `g>φ`; max violation 0. **Minimum interior margin 1.2435e−5 at C=.550621** (w3 β_max at same C; β=2.4934 below β_max≈2.493428 by 2.77e−5). Margin is zero at C=1 boundary; near C=1 `g≈(α+β)(1−C)` while `φ(1−ε)≈(ε/2)ln(1/ε)` so inequality holds with large positive interior margin. Breakpoint margins: 1→0, 1/2→.002697793, 1/3→.317981984, 1/4→.628745586, 1/5→.906291837, 1/6→1.15181311, 1/7→1.370303044. **Evidence is high-precision dense grid/refinement, not a rigorous interval/all-C proof.**

## Crystal evaluations (candidate α=−.8025,β=2.4934)
| crystal | Elog=R2+target | Σ(1−EC) | G | Rφ | Rφ−G |
| :--- | ---: | ---: | ---: | ---: | ---: |
| n3 line | .531288258 | .412152817 | **.151265960** | .152490663 | .001224703 |
| n6 Rφ-min | 1.214472176 | .926652107 | **.293383056** | .296847404 | .003464348 |
| n9 C1 | 1.969911416 | 1.483572543 | **.409825940** | .429682791 | .019856851 |
| n9best | 1.655838574 | 1.364521558 | .423939782 | .5164315748 | .092491793 |
| n12 D141opt | 2.586499213 | 1.946185426 | .532043144 | .569253308 | .037210164 |
| n15 current | 3.117787471 | 2.358338243 | .683309104 | .721743971 | .038434867 |
| n18 n9C1² | 3.939822832 | 2.967145087 | .819651880 | .859365582 | .039713702 |
| n21 old n9C1²+line | 4.471111090 | 3.379297904 | .970917840 | 1.011856245 | .040938405 |
| n21 new n12opt⊕n9 | 4.556410629 | 3.429757969 | .941869084 | .998936099 | .057067015 |

All crystal G>0; **all G≤Rφ**; minimum margin `.001224703` at n3 line; n9 margin `.019856851`. **A richer-basis attempt cannot give G>Rφ while g≤φ pointwise**, since `G=E[g(C)]−target≤ΣEφ−target=Rφ` termwise.

## LP αβ / audit
- Unconstrained linear objectives on `{α,β: g≤φ}` are unbounded (feasible cone extends α→−∞ with β→+∞): max/min α,β,α+β, G_n9C1 unbounded. Need normalization/box.
- Bounded box α∈[−1,0],β∈[0,3] maximizing G_n9C1: optimum **α=−.803463679,β=2.494707273, G=.409867012541** (<Rφ .429682791149; margin .019815779). Candidate `.409825940` is close but not exact box optimum; .409867 in lead note is this LP optimum (or α≈−.803,β≈2.494), still below Rφ.
- **w1:** candidate grid300029 no violations; interior refined margin1.75e−7 at C≈.999999978; 15 crystals; min G `.151265960332`; all_G_positive True, any_G_ge_Rphi False. LP two-basis max_minG α=−.96184016,β=2.70177010,t=`.152490725766` exceeds n3 Rφ `.152490662954` by **6.28e−8**; our dense check shows this pair violates g≤φ by **6.43e−8** at C=.58789 (max_sumG α=−.933705,β2.665418 violates 3.59e−8) — tiny grid/LP feasibility overshoot, **not a genuine G>Rφ**; deg3 t exceeds n3 by1.5e−10 similarly; deg2 unbounded. No valid G>Rφ.
- **w2:** candidate feasible dense; 14 crystals; min candidate G `.151265960332`, min margin `.001224703`, no violation; LP `max_min_G` α=1,β=0 degenerates to G=R2 (unhelpful/min R2 negative); separate feasible opt α≈−.960272,β2.699742 has minG `.152488241` below n3 Rφ by2.4e−6; no G>Rφ.
- **w3:** correct Elog/n9 G `.409825940` and wrong `−lnEC` flagged; min interior margin `1.2435e−5` at C=.550621; β_max≈2.49342767; LP max-minG over5 crystals α=−.8029159,β2.49398,t≈.40986710; dense-grid evidence only, no rigorous proof/overclaim.
- **w4:** candidate grid valid; `lp_aggregate` α=−1.0524925,β2.817792 **violates g≤φ by 4.54e−8 at C=.60614** (our dense check), so not pointwise feasible; `lp_minimax` α=1,β=0 degenerates to G=R2; rows omit Rφ/margins; partial/flawed LP, no valid G>Rφ.
- **Conclusion:** candidate g≤φ feasible on dense grid; G positive and strictly below Rφ for all tested crystals; no valid richer-basis G>Rφ; LP apparent exceedances are tiny infeasibility/grid artifacts; no rigorous all-C proof, no Θ bound moved; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase54_harness.py`.
