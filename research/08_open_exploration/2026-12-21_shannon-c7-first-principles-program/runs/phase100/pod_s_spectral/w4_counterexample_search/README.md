# Phase 100 / W4 — independent rank≥2 counterexample search & weight7 hyperplane certificate gap audit

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase100, tree-6be26c8968d658d3)
**Write scope:** `runs/phase100/pod_s_spectral/w4_counterexample_search/` only.
Exact coset/linear algebra; no D slicing; no prior buggy exact_dp; recurrence-only, no Θ overclaim.

## 0. Bottom line — no counterexample; n21 hyperplane gap RESOLVED exactly

- Phase99 w1 gave gain-budget necessary condition for any rank≥2 map with
  outer A=n21: bad non-±t* mass B < Bmax = δ(1−p*)/(δ+c) =
  **`.004995645777792601`**, with δ=.000595336259905821,
  c=.05588606702368182, p*=.5260475418008436.
- Independently audited their hyperplane certificate gap at weight7 on
  **B=n21 D7721**:
  - Forced rows weight≤6 (weights0,3,4,5,6) span rank **11** of full span
    rank **13** (w1's weight≤6 forcing checks documented valid: individual
    masses of weight≤5 rows>Bmax; weight6 rows mass .0037297<Bmax allows
    missing at most1, and w1 checked all≤1-row removals keep forced span
    rank11).
  - I independently computed the dual quotient: after forcing those rows,
    the space of nonzero functionals on span(D21) has dimension **13−11=2**
    → **8 projective functionals**; enumerated all 8 exactly over F7.
  - **Every one has outside mass ≥ `.09091898002647507`**, far above
    Bmax `.00499565`; **0/8** have outside mass≤Bmax; **0/8** vanish on all
    weight7 rows. Thus even though the naive "force all weight7 rows zero"
    robustness check fails, **exact enumeration of the residual quotient
    functionals proves no nonzero linear functional on span(D21) has
    outside mass≤Bmax**. This closes the w1 weight7 certificate gap for
    B=n21 (n24new/n30new not independently completed here).
  - Equivalent max hyperplane zero mass for n21 = `.9090810199735249`
    (outside `.0909189800264751`), matching w1 computational max.
- **Consequence for B=n21, outer A=n21:** any rank≥2 linear map image
  containing ±t* admits nonzero dual quotient β whose kernel hyperplane
  has outside mass >Bmax; rows outside map outside span(t*) all bad, so
  B>C... cannot meet gain budget; rank≥3 reduces to rank2 quotient same
  bound. Therefore no rank≥2 map over B=n21 can beat gamma21 under exact
  gain-budget theorem. Rank1/multi-column maps in Phase98/99 found best
  coordinate-basis only (no lower).
- **B=n24new/n30new:** our independent hyperplane certificate enumeration
  not completed for these matrices in this window; Phase99 w1 computed
  max outside .09091898 for n24new and n21 with best rank2 lower F
  −.004917/−.006294 vs target +.000313; no candidate. No counterexample
  found; no explicit rank2/n63 map validated as lower rate.
- A42/n42 outer n63 results Phase99 w2: actual structured minima effective
  rate .04507573469/.04507576595 >gamma; only ideal sum-min below gamma
  with required p .55855/.54064>p*; no feasible rate lower.


## 0b. n30new exact certificate also independently CLOSED (agrees w1)

- Independently ran exact branch certificate for **B=n30new D355543** from
  read-only Dnew/wt data: forced weights≤5 (0,3,4,5) robust; forced span rank9,
  weights≤6 span rank16 of full span rank19; weight6 group30 rows mass
  .00154378, budget allows missing ≤3 rows.
- Rank-drop branch enumeration: **146 branches** (base forced all weight6 +
  5 size2 +140 size3 drops; no larger drops); enumerated all projective
  residual functionals: **58,057 projective =348,342 nonzero funcs**
  (w1 count348342 agrees). After weight7 budget filter 8 projective (48 nonzero)
  candidates checked full outside.
- **min outside mass = `.09091898002647508`**, exactly matching w1/n21/n24new
  value; far >Bmax `.00499564578`; **rigorous min>Bmax TRUE**. Thus no
  nonzero linear functional on span(D30new) has outside≤Bmax.
- **All three B exact hyperplane bounds now closed:** B=n21 (our residual
  quotient), B=n24new (w1 exact, residual dim2 48 funcs min outside .09091898),
  B=n30new (our branch enumeration + w1 agreement). Rank≥2 maps over these
  sources containing ±t* imply a quotient hyperplane with bad mass>Bmax
  (preimage of line ±t* contained in kernel hyperplane; rows outside map to
  bad cosets), violating necessary gain budget; rank≥3 reduces to rank2
  quotient. Therefore no rank≥2 linear F2 map over B∈{n21,n24new,n30new}
  can beat gamma21; no counterexample found.

## 1. Coverage / honest limits

- Completed independently: exact n21 quotient enumeration after low-weight
  forcing, all8 functionals outside masses, gap verification; gain-budget
  inequality audit; comparison with Phase99 w1 certificate and peer
  rank2/n63 results.
- Completed n21 and n30new exact certificates independently; n24new exact cited from w1 (residual dim2,48 funcs,min outside.09091898); all three B closed. Not addressed: arbitrary nonlinear maps; recurrence-only finite analysis, no Θ overclaim.
- No claimed map/K/rank/hitting/D/Decimal new candidate; no rate below
  gamma found; recurrence-only, finite analysis not global proof;
  no Rphi≤0/counterexample; no finite-only Θ(C7) claim.

## 2. Files

- [scripts/01_hyperplane_gap.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase100/pod_s_spectral/w4_counterexample_search/scripts/01_hyperplane_gap.py>)
- [outputs/01_hyperplane_gap.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase100/pod_s_spectral/w4_counterexample_search/outputs/01_hyperplane_gap.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase100/pod_s_spectral/w4_counterexample_search/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase100/pod_s_spectral/w4_counterexample_search/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths; no binary.
