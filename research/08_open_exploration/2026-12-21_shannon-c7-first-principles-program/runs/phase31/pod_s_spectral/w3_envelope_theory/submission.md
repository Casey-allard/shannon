# W3 Phase-31 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-162, tree-6be26c8968d658d3). **Scope:** only `runs/phase31/pod_s_spectral/w3_envelope_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Sharp two-moment Jensen-gap envelope

Y=−ln C∈[0,L=ln7=1.945910149]; g=EY+ln E e^{-Y}=E[−lnC]+lnEC≥0; R2=RJ+Σg.
For μ=E Y, v=Var Y, d=L−μ, 0≤v≤μd:
\[
G(\mu,v)=\mu+\ln\min\{E e^{-Y}:EY=\mu,Var=v\}=\ln\frac{d^2e^{v/d}+v e^{-d}}{d^2+v}.
\]
Extremizer two-point at a=μ−v/d and L: P(Y=L)=v/(d²+v), P(Y=a)=d²/(d²+v); E_min=e^{-a}d²/(d²+v)+e^{-L}v/(d²+v). The family {1,y,y²,e^{-y}} is an extended Chebyshev system (Wronskian −2e^{-y}≠0); dual quadratic touches at a (double) and L (simple). **Equality G=g_actual iff Y conditional is exactly this two-point law** (C only {1/7,e^{-a}}).

## 2. Convexity

G is **not jointly convex** in (μ,v): Hessian indefinite at baseline levels (negative eigen ~−.058/−.062, positive ~+.097/+ .125); 332/1000 random midpoints violate convexity. G convex in v at fixed μ but no joint convexity shortcut.

## 3. Baseline Y_i distributions/moments and certification result

Baseline rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]; Σμ=1.655838574,target1.649547815,RJ=−.020822570100,R2=.006290758767.

| i | μ | v | EC | g actual | G | g−G | C-support |
|---:|---:|---:|---:|---:|---:|---:|---|
|1|.430449407|0|.650216817|0|0|0|{.650217:1}|
|2|.201015804|.004798711|.819798773|.002319437|.001449771|.000869666|{.714206:.207,.847369:.793}|
|3|.510114941|.029922283|.610892988|.017281464|.009806298|.007475166|{.530629:.171,.576242:.729,1:.100}|
|4|.200706920|.001457489|.818746807|.000726528|.000440203|.000286325|{.780327:.299,.795573:.165,.847322:.536}|
|5|0|0|1|0|0|0|{1:1}|
|6|.313551502|.012613254|.735823056|.006785900|.003922265|.002863635|{.639961:.146,.719232:.754,1:.100}|
|7–9|0|0|1|0|0|0|{1:1}|

Totals: Σg=**.027113328867**; ΣG=**.015618537452**; loss=**.011494791415** (42.40% of actual gap; envelope captures57.60%).

**Key:** \(R_J+\sum G= -.020822570100+.015618537452=\mathbf{-.005204032648<0}\). Actual R2=.006290759. Thus the sharp marginal-variance bound certifies **no positive c**, not even c=0, and certainly not c0=R2/9=.000698973. Loss R2−bound=.0114947914 equals total slack.

## 4. Why marginals lose info

Extremizer places tiny mass at extreme Y=L (C=1/7=.142857): level2 P(L)=.001574,a=.198266; level3 P(L)=.014307,a=.489275; level4 P(L)=.000478,a=.199872; level6 P(L)=.004711,a=.305824. Actual C_i supports are interior: [.5306,.8474] at contributing levels2–4/6 (plus deterministic1), no mass at1/7; actual laws have 2–3 atoms at specific interior values. Two moments see no skewness/support/kurtosis. Equality of G violated at every nondegenerate level; envelope gap largest level3 .007475, level6 .002864. Degenerate levels1,5,7–9 have equality g=G=0 and contribute nothing. RJ negative requires enough variance/gap; envelope too small; higher moments or support lower bounds on C_i needed.

## 5. Status / gaps

No universal lower bound on ΣG vs RJ/n proved; baseline gives negative bound, so marginal-variance envelope cannot certify R2≥c n for positive c. R2≤Rphi; any R2 proof controls Rphi; baseline Rphi=.516432 positive. Need higher moments/support/conditional trie structure. No finite-only Θ claim; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.

## Files

- `scripts/01_envelope.py` → `outputs/01_envelope.json`
- `README.md`, `submission.md`
