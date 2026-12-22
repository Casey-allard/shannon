# Phase 99 submission — `c7-e-w1` (p99-w1): actual structured n63 coset minimum/spectrum and general-map/p\* search

**Status:** final. **Recurrence-only; no Θ(C₇) overclaim; corridor unchanged.**

## 1. Corrected construction (critical fix)
The actual Phase96/97 n63new record is `F2 outer A=n21, B=n42new (A0=n21,B0=n21,j=10)` with **coupling coordinate j=34** (x-block coordinate 13 of n42; receipt: `best_j=34, x_block_k=13`), **not j=13**. My preliminary j=13 computation (`00_SUPERSEDED_wrong_j13.py`, R63(0)=2.84011995339) was wrong and is withdrawn; R63(0) now reproduces the exact established value to 146 digits.

## 2. n63 structured coset minimum / spectrum (exact)
With `R42(tC,tD)=R21(tD)+Σ_c μ10_{tD}(c) R21(tC+c t*)` and
`R63(tA,tC,tD)=R42(tC,tD)+Σ_v[Σ_c μ10_{tD}(c) μ13_{tC+c t*}(v)] R21(tA+v t*)`,
optimal tA and tC lie in span(t*) (outside gives R63≥2.8953888>R63(0)), tD enumerated over all 7^7=823543; exact Decimal check over the remaining 3×49 scalar candidates.

- **R63(0)=2.84008643017900191315092990259456201088263443240508244501443908539893073986153220120184895406094399012855166976605785479331744838658421026710420827950…** (matches closure).
- **R63_min=2.83949109391909807395668001585879505491639380509433859456909989568892663657503286733344523874448781652616468405840865959762681268022667639320221380409…**, attained at **(tA,tC,tD)=(0,0,±t\*) only** (two cosets below R0).
- **δ63=δ21=0.000595336259903839194249886735766955966240627310743850445339… exactly**; the linear ideal lower bound `R42_min+R21_min=2.839206963…` is **not attained**.
- Next scalar losses: 0.07895234526 at ±2d, 0.12407636 at ±3d; all other cosets excluded by bounds.

## 3. Effective vs ideal rate
- **p\*63=p\*21** = 0.526047541800843515323827385989659804076866996857… (to 149 digits); active coordinate k=13 (y/n21 block); q0=.4664292012952373, qlow=.5797618105524005; H63(p\*)=p\*. So n63 as outer A does **not** raise p above p\*.
- **γ63=(R63(0)−δ63 p\*63)/63 = 0.0450757659524275331819548285398497764905022865…**, **above γ21=0.0450754588091453278950621047272676807100671097… by 3.0714328220528689e−7**.
- Ideal R63_min/63 = 0.045071287205065048792963… < γ21, but requires effective p ≥ **0.5585502265559407** > p\* (impossible in this recurrence). The optimistic 2.839206963 bound would give 0.04506677719 but is unattainable linearly.
- **No rate improvement; no new first-level candidate.** Existing n63: rank21, D=443581757513=20253313·7721+38207520·7517, hitting inherited.

## 4. Multi-coset / general maps raising p beyond p\*
- **Gain budget:** E≥R0−δA+cB (`A=q(±t*)`, `B=q(other nonzero)`); beat baseline requires B<**0.00499564578** (n21) / **0.00504780925** (n63).
- **Rank≥2:** choose β on image vanishing on t\*; bad mass ≥Pr(β·y≠0). Exhaustive support≤4 hyperplane search + 8000 random dense + hill on d_eff=13 gives max Pr(β·y=0)=**0.90908101997354**, min outside mass **0.09091898002646 ≫ Bmax** → no rank≥2 map can beat baseline (independently matches PodS w1).
- **Rank1 collinear U=a⊗t\* on B=n21:** exhaustive all a with support≤4 (10,080+454,860+14,364,000 evaluations via FFT over F7^k) plus random dense/hill: best benefit = baseline coordinate j=10 (0.00029579490119084), no improvement; best exact pmax21=**0.5250160329224** (support4)/**0.5251337126058** (hill), best pmax63=**0.5256725652748** (baseline); **all < p\*=0.5260475418008435**. Annihilator functionals excluded (preliminary buggy version retained only as `00_SUPERSEDED_*`).
- Nonlinear/constant maps could force ideal coset values but are not linear F2 constructions; no linear candidate raises p beyond p\*.

## 5. Files
`README.md`, `submission.md`, `submission.json`, `scripts/{lib99,00_SUPERSEDED_wrong_j13,02_n63_corrected,03_q_and_rate,04_exact_decimal,05_general_search,06_budget}.py`, `outputs/{00_SUPERSEDED_*,02_n63_corrected,03_q_and_rate,04_exact_decimal,05_general_search,06_budget_summary}.{json,log}` and `mu10_n21.npy`,`mu13_n21.npy` caches.
