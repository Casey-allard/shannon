# Pod S — PHASE 11 RESULTS (task-101, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase11/pod_s_spectral/`. **Status:** Phase-11 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..10 inputs read-only.

**Task:** continue u1-face collision `||p||²≤7^{-2n/3}` / entropy floor
`H≥(2/3)nln7`; exploit Gibbs coupling/conditional entropy (CE) at u1; seek
proof/counterexample. **Result:** no proof and no counterexample; **the
diagonal-atom CE bound is proved insufficient** (negative at uniform n≥2,
below targets at p_H and negative at several n=3 vertices/coset mixtures).
Gibbs identities and t-parametrization verified; no new entropy inequality
obtained. Targets remain OPEN.

---

## 1. Setup and exact identities (w1,w4,w5 verified)

At u1: `m=θ^{-n}`, `L_n=nlnθ`, `p∈P_n=ker R_n∩Δ`, `p_x≤m`; define
`t_x=p_x/m=p_x θ^n∈[0,1]`; then `W^{⊗n}t=1` (W=W_u1^{⊗n}), `Σt=θ^n`,
`p=m t`. Equivalently `t=(θ/7)^n 1+z`, `z∈ker W^{⊗n}` (zero modes).
Gibbs coupling `q(x,y)=p_xp_yW_xy/m` has both marginals p; `K(x,y)=t_y W_xy`
is a row-stochastic kernel with stationary distribution t (`Wt=1`).

**Exact identities:**
- `H(p)−L_n = m(−Σ_x t_x ln t_x) = m H_normal(t)` (normal entropy of
  unnormalized t; verified at hyperplane: `.29403463537`; uniform: `.746648n`).
- `H(Y|X)=H(p)−I_q=H−L+nΛ ln(1/u1)`, `Λ=E_q[a]/n`.
- Hence `H−L = H(Y|X)−nΛ ln(1/u1)` (Gibbs/CE identity).
- Diagonal-atom conditional-entropy bound (CE):
  `H−L ≥ CE(p) := m Σ_x t_x h_bin(t_x) − nΛ ln(1/u1)`, where
  `h_bin(t)=−t ln t−(1−t)ln(1−t)` (since Y|X=x has atom t_x).

**Targets:** strong `H−L≥[(2/3)ln7−lnθ]n=.0980115451n` (⇔ collision
`||p||²≤7^{-2n/3}` via H≥H2); weak entropy gap `H−L≥(1/16)L_n=.074953868n`
(17/16 L). Note `(17/16)·2lnθ=2.54843151`, not 2.3985238 (w3 arithmetic
warning). t-space collision target `||t||²≤θ^{2n}7^{-2n/3}`; n=2
`||t||²≤9.04761046` (sampled max 7.65356644).

## 2. MAIN NEW RESULT: CE bound is insufficient (uniform and others)

All quantities natural logs. w1/w4/w5 independently verified.

| point | n | H−L actual | mΣt h(t) | nΛln(1/u1) | CE RHS | weak target | strong target |
|---|---:|---:|---:|---:|---:|---:|---:|
| uniform 1/7^n, n=1 | 1 | .746648 | .691790 | .309770 | **+.382020** | .074954 | .098012 |
| uniform n=2 | 2 | 1.493297 | .532707 | .619539 | **−.086832** | .149908 | .196023 |
| uniform n=3 | 3 | 2.239945 | .339059 | .929309 | **−.590250** | .224862 | .294035 |
| uniform n=4 | 4 | 2.986593 | — | 1.239079 | **−1.039214** | .299815 | .392046 |
| uniform n=5 | 5 | 3.733241 | — | 1.548849 | **−1.435941** | .374769 | .490058 |
| p_H hyperplane n=3 | 3 | .294035 | .567493 | .450037 | **+.117456** | .224862 | .294035 |
| p1 vertex n=1 | 1 | .328376 | .380801 | .137860 | +.242940 | .074954 | .098012 |
| p2 prior n=2 | 2 | .448010 | .492252 | .228519 | +.263733 | .149908 | .196023 |
| n3 max-atom vertex | 3 | .91124? (H4.509−L3.598) | — | — | **−.011131** | — | — |
| n3 random LP vertex | 3 | .93112? | — | — | **−.042115** | — | — |

- **Uniform full-support p=1/7^n is in P_n for every n.** Then
  `t_x=(θ/7)^n`, `Λ=2u1/(1+2u1)=.52604754180084`,
  `nΛln(1/u1)=.30976972621937 n`, and `CE(uniform)=h((θ/7)^n)−.30976973n`.
  n=1 positive `.38202`; **n≥2 negative**; asymptotically `h(t)→0` while
  `nΛln(1/u1)→∞`, so **CE(uniform)→−∞**. Actual gap `H−L=nln(7/θ)=
  .7466482615n>0`. Thus the CE lower bound cannot even prove positivity of
  the gap, let alone the target.
- **Hyperplane p_H n=3:** CE RHS `+.1174558617` is below weak target
  `.2248616` and strong target `.2940346`; actual gap equals strong target.
  So CE misses both at the tightest known point.
- **n3 max-atom vertex** (support125, H=4.5090215, collision `.01282238`):
  CE RHS `−.0111313` negative although H/collision pass. w2: 15 random n3
  LP vertices all negative CE (min `−.061648`, max `−.003139`) with actual
  gaps ≥`.873427`.
- **Coset mixtures n3 (w5):** 8 Dirichlet coset mixtures all negative CE RHS
  (min `−.555359714`, explicit weights in witness JSON), actual H−L positive
  min `2.15743`.
- **n2 random vertices (w1):** 100 random LP vertices CE min `.136838`, max
  `.257588`; two below weak target `.149908`; all actual gaps pass.
  w5: 30 random n2 CE ∈[.150213,.239772] positive, min just above weak target.
- **n3 sparse lead vertex:** CE `+.00113664` (barely positive) actual gap
  `.85464056`.
- w5 records CE-positivity discrepancy: CE positivity is FALSE at uniform
  n≥2 and n3 vertices/mixtures; all H−L≥CE still holds. CE bound alone cannot
  prove entropy floor/collision; need full conditional entropy or another
  inequality.

## 3. Gibbs kernel / spectral and other attempts (w4,w1)

- Uniform Gibbs kernel `K=(θ/7)^n W^{⊗n}` eigenvalues
  `1, .801938×2, .356896×2, 0×2`; spectral gap `.1980622642`. A simple
  spectral-gap/entropy-decay argument did not yield a quantitative lower
  bound reaching target; at uniform n=3 actual H(Y|X)=3.1694 vs diagonal atom
  bound `.3391` — off-diagonal conditional mass carries almost all entropy.
- Attempted bounds: concavity of h gives no lower bound on mΣt h(t) from
  t∈[0,1]; even Λ≤Λ0=.5260 gives nΛln≤.3098n, cannot beat term→0 at uniform.
  Actual H(Y|X) needs full conditional distribution K(x,·) support/weights,
  entropy contraction/log-Sobolev valid for all P_n, or another inequality.
- No new t-kernel inequality beyond Wt=1, 0≤t≤1 found (w1,w4).

## 4. Exact n=2 and t-space searches (w3,w2)

- **w3 exact analytic n=2:** `t_x≤1` since `t_x=1−Σ_{y≠x}W_xy t_y` and W
  has diagonal1, nonnegative entries ⇒ `p_x≤θ^{-2}=.09085197228222658`
  exact algebraic, attained; matches Phase10 max-atom LP `.0908519722822264`
  to 1.8e-16. Entropy filler bound for max atom m=θ^{-2}: k=11,
  r=.0006283048955, `H(p)≥−11m ln m−r ln r=2.4016489393520914 > L2=
  2.398523775160116` by `.0031251642` — **exact analytic proof of the weaker
  entropy-gap target H≥2lnθ for n=2** (but NOT `(17/16)L2=2.5484315111`,
  short `.14678257`). Sampled min H=2.8465342631 exceeds both. If t_x=1,
  t-equation forces t_y=0 on 8 W-neighbors; best sampled max weight
  `.08443<.09085` doesn't saturate. Top1/top2 LP masses saturate at
  `M2=2θ^{-2}`; pair majorization cannot improve filler bound.
- **w2 t-space random LP:** n=3 80 vertices min H4.46765307, max collision
  `.01371947`; all support125; all pass floor/collision; p_H remains equality
  `.020408`, H=3.891820. n=4 one vertex completed (sparse W LP ~18s):
  H=6.1359, collision `.002577`, support625, tmax .7723 — passes floor5.1891
  and target .00557706. No counterexample n≤4.
- n2 collision target `||p||²≤7^{-4/3}=.0746797084` (||t||²≤9.04761) still
  open; sampled max ||p||²=.06317315631 (||t||²=7.65356644), ≥1500 vertices
  min H2.846534; no global cert, Qhull incomplete (Phase9/10).
- n3 hyperplane exact equality remains H=ln49=2ln7, collision1/49; isolated
  under single swaps; 8 allowed lines/0 planes from Phase10.

## 5. Verdict and open problems

- **PROVED/VERIFIED:** t/Gibbs identities and kernel stationarity; CE
  inequality; **CE positivity false at uniform n≥2** (CE→−∞), and CE below
  targets at p_H, negative at n3 vertices/mixtures; n2 exact p_x≤θ^{-2} and
  filler entropy H≥2.40164894>L2 (exact weaker target for n=2, not 17/16);
  Gibbs kernel eigenvalues/spectral gap at uniform; no counterexample n≤4.
- **OPEN:** all positive-gap targets: `||p||²≤7^{-2n/3}`, `H≥(2/3)nln7`,
  weak `H≥(17/16)L_n`; n=2 global cert; n3 support classification; any new
  entropy inequality using full conditional/spectral structure; s>u1.
- **No proof and no counterexample.** Corridor unchanged; no finite-only Θ
  claim.

## 6. Files

`PHASE11_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/` (notes/constant script/output),
`w1_ce_u1/`, `w2_counterexample_search/`, `w3_n2_global/`,
`w4_gibbs_theory/`, `w5_phase11_audit/`. Each worker dir: README/submission/
scripts/outputs.
