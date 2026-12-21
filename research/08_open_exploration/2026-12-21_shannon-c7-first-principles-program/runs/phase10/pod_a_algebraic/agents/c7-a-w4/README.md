# c7-a-w4 — Phase 10: independent counterexample search for entropy-gap / weak-TRMI

**Agent:** `c7-a-w4` (Pod A), task-98. **Date:** 2026-12-21 (Phase 10).
**Scope:** nonconvex global-optimization / counterexample search for the
entropy-gap / weak-TRMI problem on `C7`: n=1..5, `s∈[u1,0.6]`.
**Write scope:** this directory only.
**Verdict: no counterexample found in n=1..5, s∈[u1,0.6]; all searched
candidates (including non-product/correlated seeds) satisfy
`H≥(17/16)L_n`, `c=(H−L_n)/n>0`, `q_x≤m_n^{1/16}`, `‖p‖²≤m_n^{17/16}` with
positive margins. Numerical only (float64 projected-gradient candidates).**

Definitions used (from Phase 9/10 status): `W_s=I+sA(C7)`,
`m_n(s)=min_{p∈Δ_n} p^T W_s^{⊗n}p`, `L_n=−ln m_n(s)`,
`H(p)=−Σp log p`, `q_{xy}=p_xp_y W^{⊗n}_{xy}/m_n`, `a=#adjacent coordinate
pairs under q`, `E_a=E_q[a]`, `Λ_n=E_a/n`, `I_q=L_n−nΛ_n ln(1/s)`,
`q_x=‖p‖²/m_n`, `H2=−ln‖p‖²`, `c=(H−L_n)/n`, `u1=1/(2cos(π/7))=.554958132…`.
Targets checked: entropy gap `H≥(17/16)L_n`, collision `q_x≤m_n^{1/16}`
(= `‖p‖²≤m_n^{17/16}`), `c>0`, and `H≥(2/3)n ln7` (reported for info).

---

## 1. Method

Matrix-free tensor library `scripts/fast_entropy.py`:
`W_s^{⊗n}p` applied by n mode contractions (`n·7^{n+1}` flops); `E_q[a]`
computed as `s ∂_s m/m = (s/m)Σ_i p^T(…A_i…)p`; all features validated against
the dense Phase-9 `entropy_lib.features` for n=1,2,3:
energy/`m`/`H`/`q_x`/`E`/`I_q` agree to `0–2×10^{-16}`
(`scripts/check_fast.py`).

`scripts/phase10_search.py`: for each (n,s), multi-start monotone FISTA
(projected gradient with restart, exact simplex projection, analytic gradient
`2W_s^{⊗n}p`, step `1/(2(1+2s)^n·1.01)`) on the **nonconvex** quadratic
`p^T W_s^{⊗n}p` over the simplex. Seeds:
- uniform;
- known structured candidates: n=1 `p1(u1)` (formula from phase8) and shift;
  n=2 `p2(u1)`, `p2(.6)` (phase8 minimizer arrays), `p1⊗p1`;
  n=3 uniform-hyperplane `pH=1_{x0+2x1+3x2=0}/49`, `pstar` (87-point exact
  phase9 vector), `S62`, `S65` support KKT solutions at s=.6,
  `p1⊗p2`,`p2⊗p1`,`p1^3`;
  n=4 `p2(.6)⊗p2(.6)`, `p2(u1)⊗p2(u1)`, `pH⊗p1`,`p1⊗pH`,`p1^4`;
  n=5 `p2(.6)⊗pH`, `pH⊗p2(.6)`, `p2(u1)⊗pH`,`p1^5`;
- plus random Dirichlet starts (α∈{0.05,0.2,0.5,1,3}), 6–18 per (n,s).
Grid: n=1,2,3 all `s∈{u1,.56,.57,.58,.59,.6}`; n=4 at `u1,.56,.58,.60`;
n=5 at `u1,.57,.60`.
For every converged candidate we compute `m` (energy), `L`, `H`, `H2`, `q_x`,
`E_a`, `Λ_n`, `I_q`, `c`, `gap17=H−17/16 L`, `gap23=H−(2/3)n ln7`,
`q_x/m^{1/16}`, `‖p‖²/m^{17/16}` and flag any violation of
`H<17/16 L`, `q_x>m^{1/16}`, or `c≤0` (using the candidate's own `m`, which
is conservative for a global minimizer: `m_cand≥m_global` makes these tests
harder to violate — see below).  Output: `outputs/phase10_search.json`.

**Conservativeness of candidate-own-m violation tests.** If a candidate has
`m_cand≥m_global`, then `L_cand≤L_global`; so `c_cand≤0` or
`gap17_cand<0` implies the same with `L_global`; and
`q_x_cand=‖p‖²/m_cand < ‖p‖²/m_global=q_x_glob` while
`m_global^{1/16}≤m_cand^{1/16}`, so a collision violation with candidate `m`
persists with global `m`.  Thus a flagged candidate would be a genuine
counterexample even if not globally optimal; none was flagged.

---

## 2. Results (no violations)

`scripts/phase10_search.py` → `outputs/phase10_search.json`; 25 (n,s) runs,
`any_violation=false`, `overall_violations=[]`. Selected best-energy rows
(`m_best`, candidate `c`, `gap17`, `q_x/m^{1/16}`):
| n | s | m_best | c | gap17 | q_x/m^{1/16} | best seed |
|---|---:|---:|---:|---:|---:|---|
|1|u1|0.3014166092|0.459306|0.384352|0.75296|random|
|1|.60|0.3069306931|0.330531|0.256710|0.82904|random/uniform basin|
|2|u1|0.0908519723|0.746648|1.343389|0.26096|uniform/p2u1|
|2|.56|0.0911629981|0.215676|0.281657|0.82120|p2u1|
|2|.60|0.0932570702|0.181535|0.214796|0.87370|p2u1/p2s6|
|3|u1|0.0273842934|0.328376 (min c .098012 at pH)|0.760266 (min gap .069173 at pH)|0.56254|p1^3/pH|
|3|.56|0.0275362449|0.253388|0.535647|0.67809|p1⊗p2|
|3|.57|0.0278096152|0.210961|0.408985|0.78902|pstar|
|3|.60|0.0284379907|0.162790|0.265869|0.88144|pstar|
|4|u1|0.0082540809|0.328376|1.013688|0.46437|p1^4|
|4|.56|0.0083106922|0.215680|0.563333|0.67436|p2s6⊗p2s6|
|4|.60|0.0086968811|0.181535|0.429591|0.76336|p2s6⊗p2s6|
|5|u1|0.0024879171|0.197360|0.612032|0.72144|pH⊗p2s6|
|5|.57|0.0025653786|0.144259|0.348442|0.76539|p2u1⊗pH|
|5|.60|0.0027190803|0.214143|0.701497|0.59707|random|

Additional exact/near-exact matches: n=3 s=u1 best `m=0.02738429342` equals
`θ^{-3}` (known exact `m_3(u1)=θ^{-3}=.0273842934…`); n=1/2 s=u1 values match
the known global minima `0.3014166092`, `0.0908519723`; n=3 s=.6 best
`0.0284379907` matches the known `pstar` global candidate. All candidates keep
`c>0`; smallest observed `c` over all seeds at u1 is `.098012` (n=3 pH),
matching Phase 9; smallest `gap17` `.069173` (n=3 pH at u1); all `q_x` and
norm ratios <1 (`q_x/m^{1/16}` max observed ~.88; `‖p‖²/m^{17/16}` max ~.78
in candidates). `H≥(2/3)n ln7` (gap23) recorded in JSON; min gap23 positive
(>=.53 in rows shown; tightest known pH u1 equality `H=ln49`).
No basin-hopping/DE run was needed beyond this multistart; results agree with
all known global minimizers from Phases 8–9.

### Non-product / correlated measures vs product minimizers
The search includes many tensor-product seeds and non-product/correlated seeds
(hyperplane `pH`, `pstar`, `S62/S65`, random Dirichlet). Energy comparisons
(`correlated_beats_product` in JSON compares best overall `m` to the best
`p1^⊗n`-type product seed after optimization):
- s=u1: product minimizers attain the global minima (`pH`, `p1^3`,
  `p2u1⊗p2u1`, etc. tie at `θ^{-n}`-type values; at u1 `m_3=θ^{-3}` and
  `m_4=0.00825408`; correlated `pH` is degenerate with same energy).
- s>u1: **non-product seeds lower the energy than pure `p1^⊗n` products**
  (`correlated_beats_product=True` for n=2,3,4,5 rows at s>.u1, e.g. n=2:
  m=.091163 vs .091237 at .56; n=3: pstar lowers m at .57–.60; n=4/n=5
  p2-minimizer tensor products lower m). This reproduces the known
  non-product global minimizer structure (presence of p2, pstar, etc.);
  no entropy/collision violation occurs for these correlated minima (all
  margins positive).

### Global status
- n=1, and n=2 at u1/.6 (known prior exact/global results), multistart agrees
  with prior; n=3 `pH` at u1 and `pstar` at .6 match prior candidates.
- For general n=3..5, s>.u1 the listed minima are numerical multi-start local
  minima (not certified global); `m_n(s)` is only upper-approximated by the
  best found value. No violation was found on any candidate even using its own
  (smaller) `L`, so the counterexample search is negative; no exact/certified
  counterexample exists in our runs.

---

## 3. Artifacts / reproduce
Run under this directory with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

| script | output | purpose |
|---|---|---|
| `scripts/fast_entropy.py` | — | matrix-free W_s^{⊗n} energy/gradient/E[a]/features for n≤5 |
| `scripts/check_fast.py` | — | validates fast features against dense Phase-9 entropy_lib (agreement ~1e-16) |
| `scripts/check_seeds.py` | — | seed energies sanity (p1u1, p2u1, uniform) |
| `scripts/phase10_search.py` | `outputs/phase10_search.json` | n=1..5, s∈[u1,.6] multi-start projected-gradient search + entropy/collision tests |
| `scripts/validate_deliverables.py` | — | submission/artifact validation |
