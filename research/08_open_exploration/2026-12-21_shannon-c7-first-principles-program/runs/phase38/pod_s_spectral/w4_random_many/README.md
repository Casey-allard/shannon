# Phase 38 / W4 — random multi-crystal and many-coset mixtures at n9

**Worker:** `c7-pod-s/c7-s-w4` (task-183, tree-6be26c8968d658d3)
**Write scope:** `runs/phase38/pod_s_spectral/w4_random_many/` only.

## 0. Bottom line

- Built common-base shear family: fixed n6 base `v1=(4,5,0,2,5,1)`,
  `v2=(5,3,4,5,5,6)`, `K(s)` rows `(v1,s1,0,0),(v2,s2,0,0),(0,…,0,1,2,3)`,
  s∈F7² (49 crystals), common kernel H=K6⊥×{0} dim4, quotient F7^5.
  Implemented H-coset coset-simplex evaluator for arbitrary mixtures of
  K(s) crystals. Pure s=(1,6) reproduces n9 baseline exactly
  R2 `.006290758767103943`, Rphi `.5164315747890067`, RJ
  `−.0208225700997338`, Rfull `.0031757848687954`.
- Evaluated all49 pure s crystals: **min R2 remains baseline**
  `.006290758767` at s=(1,6),(6,1); min Rphi `.477095115039` at
  s=(1,2),(6,5) — above n9 global Rphi min `.429682791149`.
- Multi-crystal mixtures (common-base family): m=3 (10 random Dirichlet
  weights/subsets, support133), m=5 (5, support217), m=10 (1, support427);
  all much worse. Best mixture R2 `.308651380494` (m3), best mixture Rphi
  `.555618999402` (m3) — **no drop below baseline, no R2/Rphi≤0**.
- Same-K coset-simplex random q with support m=10 (3 samples) and m=20
  (2 samples): R2 2.00–2.96, Rphi 2.42–3.31; no improvement.
- Total new Phase38 evaluations: 49 pure +16 common-base mixtures +5 K0
  many-coset mixtures = **70**. No R2 below `.006290758767`, no Rphi below
  `.429682791`, no negative. Covered common-base shear family all49 pure,
  mixtures m3/5/10; m20 common-base not evaluated due cost (~support817,
  cubic cost), same-K m20 evaluated. Different n6-base families not mixed;
  no finite-only Θ(C7) claim.

## 1. Common-base family / evaluator

`K(s)` hitting (first6 projection K6 hitting; zero first6 part is line
(1,2,3) hitting). H=K6⊥×{0} dim4, |H|=2401; quotient G/H≅F7^5 labels
`Bx=(K6x, x6,x7,x8)`. For p uniform mixtures `p(x)=Σ_i w_i 1_{K(s_i)⊥}/|K(s_i)⊥|`,
p is constant on H-cosets with support `∪_i L_{s_i}` (each L_s is 2D subspace
of F7^5, 49 cosets, overlap at coset0), total support ≤49m (observed
133/217/427 for m3/5/10). Conditional row for X coset a:
`P(d)∝q_{a+Bd}u1^{a(d)}`, d∈D9, syndrome groups by Bd (1323 nonzero groups
in F7^5); sequential recursion over9 coordinates gives R2/Rphi/RJ/Rfull.
Pure crystal evaluation ~0.034s; m3 eval ~1s, m5~2s, m10~7s.

## 2. Results

### Pure 49 common-base crystals

| candidate | s | R2 | R_phi |
|---|---:|---:|---:|
| baseline | (1,6),(6,1) | **.006290758767** | .516431574789 |
| next R2 | (6,4),(1,3) | .077958686464 | .498438180266 |
| best Rphi | (1,2),(6,5) | .194811174010 | **.477095115039** |
| others | — | ≥.09613 | ≥.48265 |

### Mixtures (all worse)

| family | samples | support | best R2 | best R_phi | best mixture details |
|---|---:|---:|---:|---:|---|
| common-base m3 | 10 | 133 | .308651380494 | .555618999402 | random Dirichlet; all >baseline |
| common-base m5 | 5 | 217 | .591009827087 | .899525093412 | worse |
| common-base m10 | 1 | 427 | 1.544622369874 | 1.904050637067 | worse |
| K0 coset q m10 | 3 | ~ | 2.004341148093 | 2.422020104303 | worse |
| K0 coset q m20 | 2 | ~ | 2.845660851353 | 3.227312275131 | worse |

Best common mixture had m=3; weights/crystals in `outputs/02_multi_search.json`
(`common_mix`, `K0_coset_random`). All R2/Rphi far above baseline; no
negative, no drop below `.006290758767`.

## 3. Assessment / coverage

Pure common-base shear family has unique R2 min at baseline and Rphi min .477
above global; random Dirichlet mixtures blow up R2 (mixing distinct crystals
appears strongly adverse for R2). Same-K many-coset mixtures also blow up.
Not covered: common-base m20, mixtures across different n6-base families,
structured near-δ0 mixtures with tiny weights (Phase37 single-coset scan found
all increase; small-weight multi-coset directions still possible). No
counterexample; no finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_common_mix.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase38/pod_s_spectral/w4_random_many/scripts/01_common_mix.py>)
- [scripts/02_multi_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase38/pod_s_spectral/w4_random_many/scripts/02_multi_search.py>)
- [outputs/02_multi_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase38/pod_s_spectral/w4_random_many/outputs/02_multi_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase38/pod_s_spectral/w4_random_many/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
