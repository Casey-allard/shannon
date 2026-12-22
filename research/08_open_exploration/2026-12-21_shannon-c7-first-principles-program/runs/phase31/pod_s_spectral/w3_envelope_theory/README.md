# Pod S / W3 Phase 31 — sharp bounded Jensen-gap envelope and marginal R2 certification

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-162, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase31/pod_s_spectral/w3_envelope_theory/` only |
| status | phase-31 complete; **sharp G(μ,v) derived; at baseline ΣG=.015618537 gives R_J+ΣG=−.005204033 (negative), so marginal variance cannot certify positive R2 or c0=.000698973; higher-moment/skewness loss .011494791** |

## 0. Definitions / exact identity

\(C_i\in[1/7,1]\), \(Y_i=-\ln C_i\in[0,L]\), \(L=\ln7=1.945910149\), \(g_i=E[Y_i]+\ln E[e^{-Y_i}]=E[-\ln C_i]+\ln E[C_i]\ge0\) (Jensen gap). Since \(R_J=\sum_i(-\ln E C_i)-\)target and \(R_2=\sum_i E[-\ln C_i]-\)target,
\[
\boxed{R_2=R_J+\sum_{i=1}^9 g_i}.
\]
For any lower bound \(G(\mu_i,v_i)\le g_i\) at fixed mean μ_i and variance v_i:
\[
R_2\ge R_J+\sum_iG(\mu_i,v_i).
\]

## 1. Sharp moment envelope: extremal two-point distribution

\[
G(\mu,v)=\mu+\ln\min\{E e^{-Y}:Y\in[0,L],\ EY=\mu,\ \mathrm{Var}Y=v\},\quad 0\le v\le \mu(L-\mu).
\]
Let \(d=L-\mu>0\). The minimizer is the **two-point distribution** on \(\{a,L\}\):
\[
a=\mu-\frac{v}{L-\mu},\qquad P(Y=L)=\frac{v}{(L-\mu)^2+v},\qquad P(Y=a)=\frac{(L-\mu)^2}{(L-\mu)^2+v},
\]
with \(a\ge0\) exactly when \(v\le\mu(L-\mu)\). Thus
\[
E_{\min}e^{-Y}=e^{-a}\frac{d^2}{d^2+v}+e^{-L}\frac{v}{d^2+v},
\]
and
\[
\boxed{G(\mu,v)=\ln\!\left(\frac{d^2e^{v/d}+v\,e^{-d}}{d^2+v}\right)},\qquad G(\mu,0)=0.
\]
Equivalently \(G=\ln[\dots]\), independent of μ outside d and \(e^{-d}\).

**Why sharp / T-system:** \(f(y)=e^{-y}\), \(f'''>0\)? here \(f''>0,f'''=-e^{-y}<0\); \(\{1,y,y^2,e^{-y}\}\) has Wronskian \(-2e^{-y}\ne0\) on [0,L], so it is an extended Chebyshev system; the lower principal representation for two moments has contact at an interior point \(a\) (double) and the upper endpoint \(L\) (simple). The dual quadratic \(q(y)=α+βy+γy²\le e^{-y}\) on [0,L] satisfies q(a)=f(a), q'(a)=f'(a), q(L)=f(L), with equality only at a,L. **Equality in G≤g_actual iff** the conditional distribution of \(Y_i\) is exactly this two-point law: \(C_i\) can take only the two values \(1/7=e^{-L}\) and \(e^{-a}\).

## 2. Convexity of G

G is **not jointly convex** in (μ,v). Its Hessian at baseline levels is indefinite (one negative, one positive eigenvalue):
level2 eig −.058322,+.097288; level3 −.062189,+.124535; level4 −.058202,+.097058; level6 −.059693,+.105677. Random midpoint test: **332/1000 convexity violations** on the feasible (μ,v) domain. (G is convex in v at fixed μ, but not jointly/convex in μ; no Jensen over marginals shortcut.)

## 3. Actual baseline Y_i distributions / moments (computed from K9 D9∩K⊥ trie DP)

Baseline K rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]; \(\sum μ=1.655838574\), target=1.649547815, \(R_2=.006290758767\), \(R_J=-.020822570100\).

| i | μ=E[Y] | v=Var(Y) | E[C] | g actual | G(μ,v) | loss g−G | C-support (probability) |
|---:|---:|---:|---:|---:|---:|---:|---|
|1|.430449407|0|.650216817|0|0|0|{.650217:1}|
|2|.201015804|.004798711|.819798773|.002319437|.001449771|.000869666|{.714206:.207041,.847369:.792959}|
|3|.510114941|.029922283|.610892988|.017281464|.009806298|.007475166|{.530629:.171278,.576242:.728516,1:.100206}|
|4|.200706920|.001457489|.818746807|.000726528|.000440203|.000286325|{.780327:.299345,.795573:.164649,.847322:.536006}|
|5|0|0|1|0|0|0|{1:1}|
|6|.313551502|.012613254|.735823056|.006785900|.003922265|.002863635|{.639961:.145621,.719232:.754173,1:.100206}|
|7–9|0|0|1|0|0|0|{1:1}|

Totals: \(\sum g_i=\) **.027113328867**; \(\sum G_i=\) **.015618537452**; total loss \(\sum(g_i-G_i)=\) **.011494791415** (42.40% of actual gap; envelope captures57.60%). Envelope extremizers: level2 a=.198266, P(L)=.001574; level3 a=.489275,P(L)=.014307; level4 a=.199872,P(L)=.000478; level6 a=.305824,P(L)=.004711; i.e. tiny mass at \(Y=L=1.9459\) (C=1/7) plus most mass at interior a.

**Key certification result:**
\[
R_J+\sum_i G(\mu_i,v_i)=-.020822570100+.015618537452=\mathbf{-.005204032648<0}.
\]
So at the baseline crystal the sharp two-moment bound gives a **negative** lower bound on R2 (actual R2=.006290759); it certifies **no positive c** — not even c=0, let alone c0=R2/9=.000698973. The loss \(R_2-(R_J+\sum G)=.0114947914\) equals total moment-envelope slack.

## 4. Why marginal variance loses information

* The variance-only extremizer exploits a tiny mass at the extreme upper endpoint Y=L (C=1/7≈.142857). The actual baseline conditional C_i supports are much higher: C∈[.5306,.8474] at levels2–4/6 (plus deterministic 1), with no mass at1/7; actual distributions have 2–3 atoms at specific interior values. Two moments cannot see this **skewness/support/kurtosis**; lower third/fourth moments or support constraints would raise the envelope toward actual g.
* Equality condition of G is violated at every nondegenerate baseline level: actual C_i takes interior values not of the form {1/7,e^{-a}}. Levels1,5,7–9 are degenerate v=0 and have equality g=G=0, but contribute nothing to gap; all gap loss is at levels2,3,4,6 (largest losses level3 .007475, level6 .002864).
* R_J is already negative (−.02082257); marginal variance must offset that plus supply slack. Envelope sumG .01562 is too small; actual sumg .02711 offsets RJ and leaves +.006291. Higher-moment information is therefore essential at this minimizer. Flattening actual C distributions toward the two-point extremizer (more mass at low C=1/7) would lower g toward G and could make R2 cross zero if RJ stayed negative; conversely uniform/all-n positivity requires bounding variance/skewness away from this extremal flattening, not just means/variances.

## 5. All-n obstruction / status

* No universal lower bound on \(\sum_i G(\mu_i,v_i)\) in terms of \(R_J\) or n is proved; baseline gives R_J+ΣG<0. Thus marginal variance envelope cannot certify R2≥c n for positive c (and c0=R2/n is only empirical at one crystal, not a bound).
* R2≤R_phi; if R2 were nonpositive, R_phi≤0 would follow, so any all-n R2 proof also controls R_phi; currently baseline R_phi=.516432 positive.
* Need additional structure: higher moments of Y_i (skewness/kurtosis), support lower bounds on C_i, conditional/trie relations across levels, or R_phi/R_J interplay. No finite-only Θ claim; corridor unchanged.

## 6. Files

* `scripts/01_envelope.py` → `outputs/01_envelope.json` — G formula, baseline per-level distributions/moments, g/G/loss, sum lower bound, convexity/Hessian checks.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Proved:** sharp G(μ,v) two-point envelope; equality iff Y∈{a,L}; R2=RJ+Σg; tests show G not jointly convex. **Computed at baseline:** ΣG=.015618537; R_J+ΣG=−.005204033<0; actual R2=.006290759; loss .011494791; marginals cannot certify positive R2/c0 here. **Open:** higher-moment/support bounds, all-n certification, convex/concave relaxation; no finite-only Θ claim.
