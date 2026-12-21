# c7-v-w5 (Phase 10) — audit of entropy-gap proof attempts/counterexamples, derivative correction, n2 fragment, copositive SDP, alpha carried

| Field | Value |
| :--- | :--- |
| Agent | `c7-v-w5`, direct worker of Pod V (`c7-pod-v`) |
| Tree / shared task | `tree-6be26c8968d658d3` / `task-99` |
| Write scope ONLY | `runs/phase10/pod_v_verify/c7-v-w5/` (phase0–9 read-only) |
| Status | FINAL (16:27 ET); phase10 dirs Pod E/S/A/V present; **no Pod T or Pod L phase10 dir at final poll**; Pod E root PHASE10_RESULTS16:24, Pod S root16:22; Pod A root results docs absent at poll (workers/STATUS present) |

Deliverables: `README.md`, `submission.json`/`submission.md` (7 candidates),
`scripts/{common.py,prior_art_phase10.py,build_submission.py}`,
`outputs/{prior_art_phase10.txt,phase10_key_exact_checks.txt}`. Pinned env;
only in-scope writes; no git/installs/pycache; no background jobs left.

## 0. Bottom line

- **No complete proof of Θ(C7); corridor unchanged** `3.258840745 ≤ Θ(C7) ≤
  3.317667207`; Theta(C7) open.
- **Entropy-gap / weak-TRMI / PZ remains unproved; no certified-global
  counterexample.** Pod E/S/A phases10 all report no proof of any uniform
  `β>0`, `H≥L_n+c n` (c>0), PZ `E2≤E2max=(nΛ)²/(1−m^{1/16})`, or
  `H≥(17/16)L_n`. All 28 known window candidates pass PZ/LP; outside n2
  crystals fail; no search violation.
- **Major Phase-10 correction (exact):** the brief identity
  `E2 = s m'/m + s²m''/m` using the **total envelope** `m=m_n(s)` is FALSE
  when `p(s)` varies. Only `E[a]=s m_n'/m` survives. Fixed-p
  `m_p=Σc_a s^a` identity is valid. My independent Fraction verification
  (`outputs/phase10_key_exact_checks.txt`) matches Pod E w5 exact n1 BranchA
  counterexample and w1 exact log-shape: at s=3/5, `m=31/101`,
  `m'=1200/10201`, `m''=−221500/1030301`, `E=s m'/m=720/3131=.22995848`;
  actual `E2=E=720/3131`; total formula `=−7020/316231=−.02219896` negative
  impossible, diff `−79740/316231`. `D_t² ln m₁=−736020/9803161=−.07507986<0`
  exact; numerically negative along n2/n3/p* branches. Coefficient positivity
  gives only lower bounds `Var≥0, E2≥E², E2≥E`; no upper E2; log-convexity
  fails numerically. Any proof using total `m''` as `E2−E²` would be error.
- **Pod S w3 n2 finite fragment:** max-atom LP `M1=θ^{-2}=.0908519722822264`
  ⇒ fill bound `H≥2.4016489394 > L2=2.3985237752`, margin `.00312516` for all
  P2. Only `H≥L_n` at n=2, **LP-numeric (no rational dual certificate)**;
  does NOT reach `(17/16)L2=2.548431511`, does NOT prove collision/Rényi2,
  no uniform n/β. Valid finite fragment, not solution.
- **Copositive S+N SDP:** Pod S lead/w1 direct `unbounded` at target is a
  formulation artifact (literal max c unbounded; missing normalization). w5
  corrected audit: feasibility at target/.09 infeasible; meaningful MINIMAL c
  SCS `.0908519722814`, CLARABEL `.0908519729058` ≈ `θ^{-2}=.0908519722822`
  >> target `.0746797084`; no certificate below target; no proof/
  counterexample.
- **Pod A new valid lower bound:** `H(p)−L_n=H(Y|X)−nΛ_n ln(1/s) ≥
  Σ_x p_x h2(p_x/m_n)−nΛ_n ln(1/s)`; positive `+.11745586` at tightest u1 H
  n3; uniform positivity unproved; max-atom cap alone insufficient; valid
  fragment only, no proof/counterexample.
- **α(Q_H²)=21 carried exact finite**, no Pod L phase10 dir/new claim; my
  Phase9 independent validation: normalized binary MILP own rerun
  `kInfeasible`204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a
  `kOptimal` a3; fixedW a1–3 all `kInfeasible`; α(G′)=20, no22-set. Finite
  only: Θ(Q)≥√21=4.582575695, lift1029 rate3.1773805237, α(Q³)≥84,
  α(Q⁴)≥441, δ₂=.2283533875; θ(Q)=5.216754752740535 open; no asymptotic
  Θ(C7) bound.
- **No Pod T phase10 dir**; carried tensor status unchanged. No new 22-set/
  alpha claim. No overclaim from Pods E/S/A accepted; corrections noted.

## 1. Entropy-gap proof attempts — all open/no counterexample

Pod E PHASE10_RESULTS (16:24): no uniform β>0, no H≥L_n+c n (c>0), no PZ
second-moment condition, no H≥17/16L, no certified-global counterexample. All28
window candidates pass PZ/two-moment LP; trivial qx≤1−Λ fails11/28; tightest PZ
margin +.042234 at n3 S62; tightest E2 deficit +.160019 at p*; outside n2
crystals s=.70–.95 fail PZ/LP (s=.70 margin −.058321). Pod S root: no proof/no
counterexample for strong collision or weak floor; n1 collision bound carried
`||p||²≤(1+2u1²)/7=.2308510081<7^{-2/3}=.2732758833`; n3 H equality
`||p||²=1/49,H=ln49`; n2 relaxations .0908520/.09085197/.09079528 all >target.
Pod A: w4 search no violations; w1 sparse reweighted L1 n2 H3.008/norm².05463,
n3 H4.5646/norm².01220 no violation; w2 exact n1 support enumeration and n2 KKT
candidates c positive min .098 at u1 H; DNN bracket numeric not global cert;
w3 hyperplane exact; no proof/counterexample. Pod E w4 targeted n3 FISTA s=.6
best m .0287346774 support73 > global p* .0284379907, c=.1831, gaps positive;
Pod S w2 single-swap p_H isolation all14406 infeasible; LSI/SDPI: equilibrium K
eigenvalue1 multiplicity 2/3/2/3/6 (n1/n2/p*/S62/S65) ⇒ spectral gap0;
standard LSI/SDPI unavailable; smallest nonzero K_T .0011–.0014, weak; no
positive gap. All no proof.

## 2. Derivative identity correction (exact)

Fixed p: `m_p(s)=Σ c_a s^a`, c_a≥0; `E[a]=s m_p'/m_p`,
`E2=E[a]+s²m_p''/m_p=E²+Var`; w3 residuals≤1.4e−17. Total envelope
`m_n=min_p m_p`: only first derivative `s m_n'/m_n=E[a]`. Second total
derivative includes p′(s) response; not `E2−E²`. Exact n1 BranchA s=3/5:
m=31/101, m′=1200/10201, m″=−221500/1030301; E=720/3131; actual E2=720/3131
(a∈{0,1}); brief formula s m′/m+s²m″/m=−7020/316231 negative, diff
−79740/316231. Fixed-p pH s=3/5: m=179/6125,m′=54/1225,m″=36/245;
E=162/179,E2=486/179 exact. w1 log-shape D_t²lnm negative numerically:
n1 exact −736020/9803161=−.0750798645; n2 −1.602,−.788,−1.007,−.738,−1.749,
−.390,−.024 at .56,.58,.60,.625,.65,.70,.80; n3 −3.003,−1.725,−2.662,−.891
at .58,.60,.62,.625; p* .6025–.6175 −1.702..−2.015,−3.886. Slopes E decrease.
w5 also notes fixed-p at S62 E=.504709427,E2=1.056109804 matches FD; Var_p=.801378
>0 but envelope D_t²lnm at p*≈−1.725. Numerical log-concavity is observation
not theorem; gives no upper E2 even if proved. My independent exact
verification `outputs/phase10_key_exact_checks.txt` matches all w5 numbers.

## 3. Pod S n2 max-atom entropy bound (finite LP-numeric fragment)

HiGHS LP max atom over P2: M1=θ^{−2}=.0908519722822264 optimal (no rational
dual certificate extracted). With weights≤M1, entropy minimized by 11 atoms
at M1 plus remainder r=1−11M1=.0006283048955: H≥−11M1 ln M1−r ln r=
2.4016489393521017 > L2=2lnθ=2.398523775160116 by .0031251642. My independent
recompute matches. Proves only `H≥L_n` at n=2 u1 (already true from atom cap
p_x≤θ^{−n}: H≥nlnθ), small n2 refinement; does NOT reach (17/16)L2=
2.5484315111, does NOT prove collision target ‖p‖²≤.0746797084 or Rényi2; no
uniform n/β; LP-numeric not exact rational certificate. Valid finite fragment.

## 4. Copositive S+N SDP (Pod S lead/w1/w5)

Setup A rows ones+cos/sin for B² nonzero, N49,m25,rank25,b=e0; Ap=b; logic
S⪰0,N≥0,S+N=−I−AᵀMA,bᵀMb=−c ⇒ ‖p‖²≤c valid. Lead/w1 literal direct formulation
unbounded at target/.09; w5 audit: literal max c unbounded trivial (M=−λbbᵀ,
S=0,N=−I+λ11ᵀ gives c=λ); meaningful MINIMAL feasible c: target .0746797084
and .09 infeasible (SCS; CLARABEL error low c), c=.0908519722814 SCS optimal
(bMb residual9.5e−15,S min eig−1.9e−10,N min entry−1.6e−10), CLARABEL
.0908519729058; both≈θ^{−2}=.0908519722822 >target gap .0161723. No valid
copositive certificate below target; relaxation no stronger than weak
θ^{−2}/level1/autocorrelation. Lead 'infeasible' vs w1 'unbounded' resolved as
formulation artifacts; w5 min-c conclusion correct. No proof/counterexample.

## 5. Pod A new lower bound (valid fragment; uniform positivity open)

KKT q marginals=p; q_xy=p_xp_y M_xy/m; M_xx=1 ⇒ atom q(x|x)=p_x/m=t_x. Any
distribution with one atom mass t has entropy ≥h2(t), so
H(Y|X)≥Σ p_x h2(p_x/m). Identity H(Y|X)=H(p)−L_n+nΛ_n ln(1/s) gives
H(p)−L_n ≥ Σ p_x h2(p_x/m)−nΛ_n ln(1/s). At u1 H n3: t=.745250679,
h2(t)=.567492909, nΛln(1/s)=.450037047, RHS=.117455862>0; actual gap=.294034635.
Valid for global minimizers/KKT with q marginals p; uniform positivity of RHS
over all window global minimizers unproved; max-atom cap alone insufficient
(concentrating at p_x=m makes sum p_x h small). No all-n proof/counterexample.

## 6. Carried α(Q_H²)=21, theta-tightness, Pod T

No Pod L phase10; carried exact finite α(Q_H²)=21 (α(G′)=20), independently
validated Phase9: my own binary a=0 MILP `kInfeasible`204.55s/nodes18038, w3
402.92s/17697, w1 247.42s/18038; max-a kOptimal a3 50.55s; fixedW a1–3 all
kInfeasible. Finite consequences Θ(Q)≥√21=4.582575695, lift1029
rate3.1773805237, α(Q³)≥84, α(Q⁴)≥441, δ₂=.2283533875; θ(Q)=
5.216754752740535 open; no all-n theta-rate; no Θ(C7) bound. No new22-set.
No Pod T phase10 dir; carried tensor E77_0,10,11,24 sealed, remaining5
numeric; no Q=3/Q~<θ.

## 7. Prior art, hygiene, bottom line

Prior: entropy-gap/PZ/LSI/copositive programme internal Pod E/S phases5–10;
Alon–Füredi/Jamison–Brouwer–Schrijver classical; information-theoretic
decomposition standard; fixed-p derivative identity standard; no new external
prior hit found. Hygiene: Pod E w5 correctly flags brief derivative identity
false with exact rational counterexample; w1 logm_shape confirms envelope
concavity; Pod S root/w5 correct lead unbounded copositive formulation to
meaningful min c=θ^{−2}; Pod S w3 n2 fragment explicitly LP-numeric/no rational
dual cert; Pod A w3 new inequality explicitly uniform positivity open; Pod E
root docs16:24, Pod S root16:22; Pod A root results docs absent at final poll
(workers/STATUS present); no Pod T/L phase10 dirs; no pycache from me.
**No complete proof of Θ(C7); no uniform beta; no strict Θ bound; corridor
unchanged.**

## 8. Late root cross-check (16:28 ET)

Pod A `PHASE10_RESULTS.md` appeared 16:25 and matches my audit: no proof of any
positive uniform beta/c>0 and no certified counterexample; new valid nonlinear
identity/lower bound (★) RHS +.11745586 at u1 H n3, uniform positivity open;
n=1 exact global minimizer support {0,1,2,3,5} formula and exact rational
values; n=2 nonproduct KKT candidates m(.56)=.091162998<m1²=.09123726,
m(.58)=.092265388<.09274170, m(.60)=.093257070<.09420645, c positive, global
optimality not certified; DNN lower bounds ~.09085 gap ~3e−4; u1 face no
proof/counterexample; F7² 8 lines none avoids B²\{0}; F7³ 57 lines exactly8
avoid B³\{0}, hyperplanes size49 H=ln49=2ln7; Delsarte LP bounds only cap
θ^{-n}; nonlinear p2 passes; searches n=1..5 no violation; max qx ratio .9332;
w5 exact Fraction interval proof for n=1 Branch-A all four floors positive
(H−(17/16)L lower .11134,H2−(17/16)L lower .070474,(2/3)nln7 floors positive);
definition checks consistent; local minima with higher m not counterexamples.
Pod A root no Theta(C7) bound; corridor unchanged. Pod E/S roots also match.
No Pod T/L phase10 dirs. Bottom line unchanged: no complete proof, no uniform
beta, no certified-global entropy/collision counterexample; Θ(C7) open.
