# Phase 99 / Pod E / worker `c7-e-w1` (p99-w1) — actual structured n63 coset spectrum and general-map/p\* search

**Scope:** only `runs/phase99/pod_e_entropy/members/c7-e-w1/`. Recurrence-only; **no Θ(C₇) claim**; corridor unchanged. Pinned Python (`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`).

## Bottom line

1. **The actual n63new record uses coupling coordinate `j=34` (x-block coordinate 13 of n42), not j=13.** Phase96 receipt `06_nested_candidates.json` gives `n=63, A_outer=n21, B_source=n42_A21_B21_j10, best_j=34, x_block_k=13`. My first script (`00_SUPERSEDED_wrong_j13.py`) misread the Phase97 `top ['f2','n21',42,13]` argmax field as the B coordinate; it produced R63(0)=2.84011995339 and is superseded/withdrawn.
2. **Corrected structured n63 exact coset spectrum:** only two cosets below R63(0), at `(tA,tC,tD)=(0,0,±t*)` (in syndrome coordinates t=(tA,tC,tD)∈F7^7×F7^7×F7^7). **R63(0)=2.8400864301790019131509299025945620108826344324050824450144390853989307398615…** (matches established exact closure to 146 digits), **R63_min=2.8394910939190980739566800158587950549163938050943385945690998956889266365750…**, **δ63=δ21=0.0005953362599038391942498867357669559662406273107438504453… exactly** (to our 150-digit precision). The optimistic `R42_min+R21_min=2.839206963…` linear bound is **not attained**.
3. **Rate:** p\*63 = p\*21 = 0.526047541800843515323827385989659804076866996857… (fixed point of H63; active coordinate still k=13 in the y/n21 block). **γ63=(R63(0)−δ63 p\*63)/63 = 0.0450757659524275331819548285398497764905022865… > γ21=0.0450754588091453278950621047272676807100671097… by 3.0714328220528689e−7.** Ideal R63_min/63 = 0.045071287205065048792963… < γ21, but it would require effective p ≥ **0.5585502265559407** > p\*. Hence **n63 as outer A does not lower the recurrence rate**, and H63(p\*)=p\*: it does not raise the effective probability above p\*.
4. **Multi-coset/general maps:** exact gain-budget necessary condition for any distribution over n21 cosets is E ≥ R0 − δ A + c B (A=q(±t\*), B=q(other nonzero)); beating baseline requires B < Bmax21 = 0.00499564578 (Bmax63 = 0.00504780925 for n63's low direction). Any rank≥2 linear image W: if it misses t\*, A=0; if it contains t\*, choose β on W with β(t\*)=0, then bad mass ≥ Pr(β·y≠0). Exhaustive-support≤4 + random/hill hyperplane search on B=n21 gives max Pr(β·y=0)=**0.90908101997354**, i.e. min outside mass **0.0909189800265 ≫ Bmax**, independently matching PodS w1. **No rank≥2/multi-coset map can beat baseline.** For rank1 collinear maps `U=a⊗t*` on B=n21 zero coset: exhaustive all `a` supported on ≤4 ambient coordinates (FFT over F7^k; 10,080+454,860+14,364,000 evaluations), plus 8,000 random dense and hill climbs on the 13-dim span: best benefit **equals coordinate j=10**, no improvement; best output coordinate probability pmax21 = **0.5250160329** (support≤4) / **0.5251337126** (hill), best pmax63 = **0.5256725653** (baseline j=10); **all below p\*=0.5260475418**. So no searched linear map raises p beyond p\*.

## 1. Derivation (syndrome convention `K_new v^T = t`, y=B block first, x=A block last)

For `K_new=[[U,K_A],[K_B,0]]`, a coset target `(t_A,t_B)` obeys `K_B y=t_B`, `K_A x=t_A−Uy`. With `U[:,j]=−t*` (so `Uy=−y_j t*`):
`R_new(t_A,t_B)=R_B(t_B)+Σ_v P_{t_B}(y_j=v) R_A(t_A+v t*)`. We verified the sign against exact zero-coset equality.

n42 (`A0=n21`, `B0=n21`, `U42[:,10]=−t*`): coordinates `y` (first 21) and `x` (last 21); coset `(t_C,t_D)` where `K21 y=t_D`, `K21 x=t_C+y_10 t*`. Then
`R42(t_C,t_D)=R21(t_D)+Σ_c μ10_{t_D}(c) R21(t_C+c t*)`,
`P_{t_C,t_D}(x13=v)=Σ_c μ10_{t_D}(c) μ13_{t_C+c t*}(v)`.
Here μ is the exact conditional coordinate distribution in an n21 coset, computed by Fourier pushforward (`mu_fft`, max row-sum error 6.7e−16); support is `{0,±1}` (values outside ≤4.8e−17, numerical zero).

n63 (`A=n21`, `B=n42`, `j=34` = x-block coordinate13 of n42):
`R63(t_A,t_C,t_D)=R21(t_D)+Σ_c μ10_{t_D}(c)R21(t_C+c t*)+Σ_v[Σ_c μ10_{t_D}(c)μ13_{t_C+c t*}(v)]R21(t_A+v t*)`.

Optimization: for fixed (t_C,t_D), R21(t_A+v t*) is a convex combination of the 7 scalar values when t_A∈span(t*), and ≥R0+loss_min outside; value at t_A=0 ≤R0, so **optimal t_A∈span(t*)**. Likewise any t_C outside span gives R63 ≥ R21min+(R0+loss_min)+R21min = 2.895388825 > R63(0); **optimal t_C∈span(t*)**. We enumerated all 7^7 t_D∈F7^7 (823543) with the full n21 spectrum and exact μ arrays. Exact Decimal grid evaluation over the remaining 3×49 candidates (t_D∈{0,±t*}, s_A,s_C∈F7) certifies the minimum with 150-digit arithmetic.

## 2. Exact values / rates (150-digit Decimal, `outputs/04_exact_decimal.json`)

- n21 scalar cosets `R21(c t*)`: c=0 `0.946897810168119208484…`; c=±1 `0.946302473908215369289…`; c=±2 `1.025850155424490620319…`; c=±3 `1.070974171844176945926…`; loss outside ±1 ≥0.05588606702368.
- Exact n63 scalar table along direction d=(0,0,t*): R63(0)=2.84008643017900191315092990259…; R63(±d)=2.83949109391909807395668001585…; R63(±2d)=2.91903878…; R63(±3d)=2.96416279… (scalar losses 0.07895234526 / 0.12407636).
- R42(0,0)=1.893499825435048557702879896159…; R42_min=1.892904489175144718508630009423… at (t_C=0,t_D=±t*).
- Exact δ63 = R63(0)−R63_min = δ21 = `0.000595336259903839194249886735766955966240627310743850445339…`.
- Exact p\*63 = `0.5260475418008435153238273859896598040768669968576175172599212397134607949558…`, active argmax k=13 (y-block), q0[k]=0.466429201295237302180802793341…, qlow[k]=0.579761810552400483074174347624…; p\*63−p\*21 <2e−149.
- **γ63 exact = `0.0450757659524275331819548285398497764905022865084551765074…`**; γ21 exact = `0.0450754588091453278950621047272676807100671097336130334417…`; difference `3.0714328220528689272381258209578043517677484214306573188915e−7` (exact Decimal).
- Ideal R63_min/63 = `0.0450712872050650487929631748549015088081967270649895015011…`; optimistic sum bound (R42_min+R21_min)/63 = `0.0450667771917993664729914289927653227625584329077353810664…` (not achieved linearly).
- Required p for γ63=γ21: `(R63(0)−63γ21)/δ63 = 0.5585502265559406743591131895052457706559727736078028500697…` > p\*.
- Sanity: R63(0) matched the established closure string to 146 decimal digits; direct exact trie and formula agree within 1.8e−146. Phase96 receipt's `exact.R_phi` string agrees only to ~117 digits (its mixture-formula Decimal cancellation); our direct exact trie is the more accurate check.

## 3. Multi-coset/general-map search (`outputs/05_general_search.json`, `06_budget_summary.json`)

- **Rank1 collinear U=a⊗t\*** (only such maps can land on ±t\* from B=n21; non-collinear direction lands every nonzero value on a high coset). B=n21 zero coset D size 7721, span rank d_eff=13. Benefit `g(a)=Σ_c π_a(c)(R_A(0)−R_A(c t*))`, π_a(c)=Pr(a·y=c).
  * Exhaustive over all a supported on k=2,3,4 ambient coordinates: subsets 210/1330/5985, nonzero a 10,080/454,860/14,364,000. Best benefit21=benefit63=0.00029579490119084–0.00029579490119087, equal to baseline coordinate j=10 (0.00029579490119083706); no functional improves.
  * Best exact output pmax21 (outer A=n21 from B=n21): 0.523884 (k2), 0.524321 (k3), **0.5250160329224328 (k4)**; best pmax63: 0.5256725652747656 (baseline, all k ≤4). 8,000 random dense vectors on z=D[:,0:13] and coordinate/random-start hill climbs: best benefit both benefits = baseline; best pmax21=**0.5251337126058179**, best pmax63=**0.5256725652748**. All < p\*=0.5260475418008435. Q-upper-bound `Σπ_c max_k q_A(c)[k]` can exceed p\* (up to .633) but is loose across coordinates/cosets; exact-coordinate mixtures never do.
  * Annihilator caveat: functionals vanishing on span(D_B) are excluded (they give trivial Pr=1 for hyperplanes and zero benefit); earlier version `00_SUPERSEDED_general_search_annihilator_bug.py` is retained only as a bug record.
- **Gain-budget and rank≥2:** For any coset distribution q (including pushforward of any U): E≥R0−δA+cB. To beat baseline p\*, δ(A−p\*)>cB; since A≤1−B, necessary B < δ(1−p\*)/(δ+c) = **0.004995645777776** (n21) / **0.005047809246255** (n63). For rank≥2 linear U, if image W contains t\*, pick β on W vanishing on t\*; rows outside H=ker(β∘U) map outside line span(t\*) and are bad; outside mass ≥Pr(β·y≠0). Exhaustive functionals supported≤4 (all a with nonzero restriction to span(D_B)) find max Pr(β·y=0)=**0.90908101997354**, min outside mass **0.09091898002646**; random dense + hill reproduce 0.90908102 (hill in span basis). This is >18× Bmax21, so no rank≥2 map can beat baseline. **Conclusion: no multi-coset/general linear map found or (by the budget + exhaustive hyperplane gap) any rank≥2 map can raise the rate; no rank1 searched map raises p beyond p\*.** Nonlinear/constant maps are not linear F2 constructions (ideal bound only).
- **No new first-level candidate** (no rank/D/hit/Decimal candidate triggered). Existing n63 record: rank 21, D size 443581757513 = 20253313·7721+38207520·7517 (Phase96 receipt), hitting inherited; our work changes no record.

## 4. Verification / correctness notes

- Baseline closure: our exact R63(0) = 2.840086430179001913150929902594… matches brief exact string to 146 digits; R42(0,0) matches Phase98 exact to 140+ digits; float arrays agree at <2e−14.
- Independent parity with PodS Phase99 w2 corrected message: R63_0=2.8400864301789843, R63_min=2.8394910939190785, δ=.000595336259905821, ideal/effective rates same; our exhaustive t_D proof additionally excludes non-scalar t_D and t_C outside span.
- Scripts run under pinned Python; no writes outside member directory; no `__pycache__`. `outputs/mu10_n21.npy`, `mu13_n21.npy` are float64 caches (46 MB each) regenerated by `02_n63_corrected.py`/`03_q_and_rate.py`.

## 5. Files

- `scripts/lib99.py` (path/helpers, read-only reuse of Phase95/97/98 libs/spectra)
- `scripts/00_SUPERSEDED_wrong_j13.py` (withdrawn misidentified j=13 computation)
- `scripts/02_n63_corrected.py` → `outputs/02_n63_corrected.json` (float exhaustive t_D + corrected formula)
- `scripts/03_q_and_rate.py` → `outputs/03_q_and_rate.json` (q63/p\*/γ floats)
- `scripts/04_exact_decimal.py` → `outputs/04_exact_decimal.json` (150-digit exact Decimal certification)
- `scripts/05_general_search.py` → `outputs/05_general_search.json` (rank1 exhaustive/random/hill + hyperplane)
- `scripts/06_budget.py` → `outputs/06_budget_summary.json` (budgets, p thresholds, consolidated numbers)
- `outputs/00_SUPERSEDED_*.log` (withdrawn preliminary logs)
- `submission.json`, `submission.md`, `README.md`

## 6. Caveats

Recurrence-only; no global Θ(C₇) bound, no finite-only Θ, no exact rational certificate for all n. Structured minimization is exhaustive in t_A,t_C analytically and t_D over all 7^7 with exact Decimal on the 3 scalar candidates; full exact check of all 823543 t_D rows was float (gap of next candidates ≥0.055 in R21). Rank1 general search exhaustive only for coordinate support ≤4 plus 8,000 random dense + hill climbs on the 13-dim span (not all 7^13 functionals); hyperplane max is search-based (not a formal all-β certificate; PodS w1's partial certificate also incomplete at weight7). Existence of some unsearched nonlinear map is not excluded, only all linear rank≥2 maps by the budget/hyperplane bound and searched rank1 maps. Ideal linear bound unachievable; p\* fixed.
