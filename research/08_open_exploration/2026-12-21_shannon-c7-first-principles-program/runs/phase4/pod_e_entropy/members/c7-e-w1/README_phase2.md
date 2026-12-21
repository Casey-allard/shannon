# c7-e-w1 — Phase 2: spectral / log-Sobolev / HGR / correlation attack on TRMI(1/8)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 2 (`task-60`) |
| Target | **TRMI(1/8):** `Delta_n(s;p) >= (1/8) I_q(X;Y)/n` for all `n>=1`, `s in [u1,3/5]`, all **GLOBAL** minimisers `p` of `m_n(s)` |
| Status | **candidate, still unproved all-n**; new spectral/Rényi/correlation tests and sharp obstructions; no inside-window global counterexample; all-KKT strengthening plausible |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; **no finite-only Theta bound** |

Definitions and earlier calibration are in [README_phase1.md](README_phase1.md) and
[README_phase0.md](README_phase0.md) (read-only references copied into this
directory). All logs are natural. Key objects: `W_s=I+sA(C7)`,
`m_n(s)=min_p p^T W_s^{tensor n}p`, `q(x,y)=p_xp_y(W_s^{tensor n})_{xy}/m_n(s)`,
`K_xy=p_y(W_s^{tensor n})_{xy}/m_n(s)` (reversible Gibbs kernel, `K1=1` on support),
`a=#{i:x_i~y_i}`, `H(p)=-sum p ln p`,
`Delta_n=(H(p)+ln m_n)/n`, `Lambda_n=E_q[a]/n`,
`I_q(X;Y)=2H(p)-H(q)=H(p)-H(Y|X)=n Lambda_n ln s - ln m_n(s)`,
`u1=0.5549581320873712`, `vartheta=3.3176672073940954`.
TRMI(1/8) is equivalent to `H(p)+ln m_n >= (1/8)(2H(p)-H(q))`, or
`7H(p)+H(Y|X)+8 ln m_n >=0`.

---

## 0. Outcome in one screen

1. **No all-`n` proof of TRMI(1/8) was obtained; the single missing lemma is
   unchanged** (TRMI(1/8) plus non-crystallinity on the window). No certified-global
   counterexample inside `[u1,3/5]` at `n=3` or `n=4` was found. No finite number
   below is a `Theta(C7)` bound.
2. **Spectral structure of the reversible Gibbs kernel.** At any KKT/global
   minimiser, `K_xx=p_x/m_n(s)`, `trace K=1/m_n`, `sum_{j>=1} lambda_j=1/m_n-1`.
   The eigenvalue `lambda=1` has multiplicity equal to the number of connected
   components of the compatibility graph on `supp(p)` (2 for n=1/p*, 3 for n=2/S62,
   6 for S65); the extra Perron modes are component-label modes and must be kept
   in any spectral/LSI argument. `K_T>=0` (local SOSC) gives `lambda_j>=0`.
   Numerically at p*: `lambda_min(K_T)=0.0012313`, `lambda_max(T)~0.9983`,
   `chi^2=29.2602`, `I_q=3.36139`, `D_2=ln(1+chi^2)=3.40983`.
3. **Spectral (L^2 / chi-square) upper bound fails at S62.** Since
   `I_q <= D_2(q||p tensor p)=ln(1+chi^2)=ln(p^T W_{s^2}^{tensor n}p/m^2)`, the
   sufficient spectral inequality `8 n Delta >= log(1+chi^2)` holds at all window
   candidates (`n=1,2,p*`, min ratio `1.145793` at p*) and at S65 (`1.070431`) but
   **fails at S62** (`0.993988`) and at the outside-window crystals (`~0.49`).
   Thus the L^2 spectral route cannot be an all-KKT theorem; it could only be a
   global-minimality lemma. HGR maximal correlation is ~1 (p*: .9983, S62: .9999),
   so maximal-correlation/SDPI bounds are numerically too weak; no derivation.
4. **New Rényi-family candidate RENYI(3/2).** For `alpha>=1`,
   `D_alpha(q||p tensor p) = (ln(p^T W_{s^alpha}^{tensor n}p) - alpha ln m)/(alpha-1)`
   satisfies `I_q <= D_alpha <= -ln m` (proved: Rényi monotonicity and
   `W_{s^alpha} <= W_s` entrywise). Hence `8n Delta >= D_alpha` is a sufficient
   inequality. The `alpha=2` case is the spectral `log(1+chi^2)` above.
   The new `alpha=3/2` candidate **survives S62 and S65**:
   - window min of `8n Delta/D_{3/2}` = `1.153203` at p*; all 10 computed window
     rows pass; n=1 `2.46049`, n=2 `1.29770`, p* `1.15320`;
   - S62 ratio `1.004390` (passes; `D_{3/2}=3.337640`, `8n Delta=3.352290`);
   - S65 ratio `1.081989` (passes);
   - outside-window n=2 crystal s=.70,.75 fails (`0.490878`, `0.492454`), as
     TRMI must.
   `alpha=7/4` already fails S62 (`0.998808`); the S62 threshold is
   `alpha*=1.693415` (`D_alpha=8n Delta`). RENYI(3/2) is an unproved sufficient
   sublemma; no all-`n` derivation was obtained.
5. **Other new/continued inequalities.**
   - Conditional-entropy Rényi bound `H(Y|X) >= -E_p log sum_y K_xy^2`: sufficient
     at n=1,2,p*, **fails at S62** (`.551878 < B_req=.616343`).
   - Cap+collision distributional entropy bound `H(p) >= minH(m_n, sum p^2)`:
     a new universal lower bound (beyond `Delta>=log(1/qx)/n`) obtained by
     extremal distribution enumeration; sufficient at n=1 (margin .16425) and
     n=2 (margin .01650) but **fails at p*** (-.07011), S62 (-.05378), S65
     (-.02944), and the n=2 crystal (-.18210). No proof.
   - Phase-1 stronger `H>=(9/8)(-ln m)` (fails S62) and conditional-entropy
     water-filling (short at S62 by .00419) remain negative for a KKT-only proof.
6. **All-KKT / all-SOSC strengthening is plausible, not refuted.**
   TRMI(1/8) holds at exact strict-local KKT S62/S65 (ratios `.12729784`/`.13718986`),
   at all 15 n=1 KKT points at s=.56,.58,.6 (`min .291527`), at random local-KKT
   scans n=2 (97/99/99 points, min `.163601` at s=.60) and n=3 (50/50/50 points,
   min `.161465`), and at n=4 candidates. A 4000-proposal 2-5-swap support search
   around S62 found **0** feasible new local KKT points; 50 perturbations returned
   only S62. All-KKT `beta` is capped by S62 at `.12729784` (so `beta=1/7` already
   fails at S62, while `beta=1/8` survives narrowly); global-window data cap
   `beta` at `.14528833` (p*). No local counterexample was found.
7. **Global counterexample search.** No certified-global counterexample at n=3
   or n=4 inside `[u1,3/5]`; no new certified-global certificate was obtained
   (n=3 p* global optimality open; n=2 s<1 equality not certified; n=4 open;
   no new branch-and-bound/copositivity SDP run completed). The phase-1 exact
   certified-global n=2 crystal failure outside the window (`s=.70,.75,.80,.85,
   .90,.95`, ratios `.06071-.06163`) is unchanged and exact.

---

## 1. Spectral profile of the Gibbs kernel K

Artifacts: `outputs/spectral_candidate_tests.json`,
`outputs/spectral_components.json`, `scripts/spectral_candidate_tests.py`,
`scripts/spectral_components.py`.

For `p in Argmin_n(s)` (or any strict local KKT minimum), let `S=supp(p)` and
`K_xy=p_y(W_s^{tensor n})_{xy}/m_n(s)`. Then:
- `K` is `p`-reversible stochastic on `S`, `K1=1`, `K_xx=p_x/m_n(s) =: r_x`;
- `(W p)_x=m_n` on `S`, `p_x<=m_n`, `sum_{x in S} r_x = 1/m_n`;
- `K_T>=0` on `T={v:E_p v=0}` (local SOSC; equivalently `W_SS` PSD on the
  sum-zero tangent space) gives eigenvalues `0 <= lambda_j <= 1`, `lambda_0=1`;
- `sum_j lambda_j = trace K = sum_x p_x/m_n = 1/m_n`, so
  `sum_{j>=1} lambda_j = 1/m_n - 1`;
- if `mu` is the multiplicity of the eigenvalue 1, then `mu` equals the number of
  connected components of the graph on `S` with an edge `x~y` iff
  `(W_s^{tensor n})_{xy}>0`. The extra `mu-1` Perron modes are component-label
  modes. Values: n=1 support 5, components 2; n=2 support 20, components 3;
  p* support 87, components 2; S62 support 62, components 3; S65 support 65,
  components 6. (Crystals s=.70-.95 have their own component counts; see
  `spectral_components.json`.)
- With `phi_j` an orthonormal eigenbasis of `K` in `L^2(p)`:
  `q(x,y)/(p_xp_y) = 1 + sum_{j>=1} lambda_j phi_j(x) phi_j(y)`, hence
  `chi^2(q||p tensor p) = sum_{j>=1} lambda_j^2` and
  `D_2(q||p tensor p)=ln(1+chi^2)`.

Key numerical values:

| point | supp | components | `lambda_min(K_T)` | `lambda_max(T)` | `sum_{j>=1} lambda_j = 1/m-1` | `chi^2` | `D_2=ln(1+chi^2)` | `I_q` | `8 n Delta/D_2` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| n=1, s=.6 | 5 | 2 | .01125898 | ~1.0 | 2.2580645 | 1.95838 | 1.084641 | 1.063665 | 2.43790 |
| n=2, s=.6 | 20 | 3 | .00249640 | ~1.0 | 9.7230476 | 8.52823 | 2.254259 | 2.219245 | 1.28848 |
| p*, s=.6 | 87 | 2 | .00123126 | .9999999 | 34.164228 | 29.26022 | 3.409834 | 3.361389 | **1.14579** |
| S62 local KKT | 62 | 3 | .00137192 | .9999999 | 33.799293 | 28.15327 | 3.372567 | 3.291779 | **0.99399 (fails)** |
| S65 local KKT | 65 | 6 | .00112024 | ~1.0 | 33.763900 | 27.87848 | 3.363097 | 3.280092 | 1.07043 |
| n=2 crystal s=.7 | 13 | 3 | .03114187 | ~1.0 | 9.384083 | 9.063253 | 2.308891 | 2.301123 | **0.49012 (fails)** |

Consequences/negative steps:
- `I_q <= D_2 = ln(1+chi^2)` is general (`D(P||Q)<=ln(1+chi^2(P||Q))`) and was
  verified at all rows. The stronger **SPEC** inequality
  `8 n Delta >= ln(1+chi^2)` holds at n=1, n=2, p*, S65 and all 10 computed
  window rows, but fails at S62 (`ratio .993988`) and crystals. So a purely
  spectral L^2 proof cannot prove all-KKT TRMI; a global-minimality ingredient
  (or a sharper bound than chi^2) is required.
- HGR maximal correlation `rho=sqrt(lambda_max(T))` (or `lambda_max(T)`) is ~0.999
  at p*/S62; any SDPI bound using it is vacuous for the entropy target. The
  spectral gap `lambda_min(K_T)` is tiny (~10^-3); no useful log-Sobolev
  constant / entropy-decay bound was derived from it. The extra Perron (1)
  modes explain why `lambda_max(T)~1`: the support is disconnected and `X,Y`
  share a component; this is genuine mutual information and cannot be dropped.
  No rigorous LSI/hypercontractivity inequality for the `s`-weighted pair
  measure was established.

---

## 2. Rényi / log-Sobolev-type family and new candidate RENYI(3/2)

Artifacts: `outputs/renyi_alpha_tests.json`,
`outputs/renyi_alpha_window_scan.json`, `outputs/renyi_alpha_threshold.json`,
`scripts/renyi_alpha_tests.py`, `scripts/renyi_alpha_window_scan.py`,
`scripts/renyi_alpha_threshold.py`.

For `alpha>1`, define the Rényi divergence of the pair law:
```
D_alpha(q || p tensor p) = 1/(alpha-1) log [ sum_{x,y} p_x p_y (s^{a(x,y)}/m_n(s))^alpha ]
                         = 1/(alpha-1) log [ p^T W_{s^alpha}^{tensor n} p / m_n(s)^alpha ].
```
Because `(s^a)^alpha = (s^alpha)^a`, this is the `s^alpha`-weighted energy. Proved:
- `I_q = D_1 <= D_alpha` (monotonicity of Rényi divergence);
- for `alpha>=1` and `s in (0,1]`, `s^alpha <= s` entrywise, so
  `p^T W_{s^alpha}^{tensor n}p <= p^T W_s^{tensor n}p = m_n(s)`, hence
  `D_alpha <= -ln m_n(s)`.
Thus `alpha` interpolates between the exact `I_q` (alpha->1) and the phase-1
crude upper bound `-ln m` (large alpha). `alpha=2` is exactly the spectral
`ln(1+chi^2)`.

**Candidate RENYI(alpha):** `8 n Delta_n(s;p) >= D_alpha(q||p tensor p)`, which
implies TRMI(1/8) for every `alpha>1`. Data:

| point | `alpha=3/2` ratio `8nDelta/D` | holds? | `alpha=7/4` ratio | `alpha=2` ratio | holds? |
|---|---:|---|---:|---:|---|
| n=1, s=.6 | 2.460489 | yes | 2.448845 | 2.437901 | yes |
| n=2, s=.6 | 1.297702 | yes | 1.292876 | 1.288478 | yes |
| p*, s=.6 | 1.153203 | yes | 1.149309 | 1.145793 | yes |
| S62 local KKT | **1.004390** | **yes** | 0.998808 | 0.993988 | no |
| S65 local KKT | 1.081989 | yes | 1.075789 | 1.070431 | yes |
| n=2 crystal s=.7 | 0.490878 | no | 0.490483 | 0.490118 | no |
| n=2 crystal s=.75 | 0.492454 | no | 0.492186 | 0.491935 | no |

- All 10 computed window rows (n=1 exact rational grid, n=2 all s values, n=3 grid
  s=.56,.58,.6) pass `alpha=3/2` and `alpha=2`; min ratio for both is at p*
  (`1.153203`/`1.145793`).
- At S62, `alpha=3/2` passes with ratio `1.004390` (margin `8nDelta-D=.014651`);
  `alpha=7/4` fails; root `alpha*=1.693414985` at S62. At S65 `alpha=2` already
  passes (threshold >2). Crystals fail at every `alpha>1` (as TRMI must, since at
  crystals `8nDelta` is small while `D_alpha>=I_q~2.301`).
- **New sufficient spectral/Rényi sublemma:** prove RENYI(3/2) for all `n`,
  `s in [u1,3/5]`, all global minimisers. This would prove TRMI(1/8) in one
  stroke. No proof was obtained; unlike SPEC/`alpha=2`, it survives both exact
  local KKT obstructions S62/S65. It is not a KKT theorem at crystals (outside
  window), so a proof must use the window/global-minimality structure.
- The phase-1 all-n envelope `I_q/n >= c_I(s)=L1(s)-ln(1/s)>=lo=.61039928`
  (proved by w3) and `I_q<=D_alpha<=-ln m` give bounds on `D_alpha` but no lower
  bound on `n Delta` beyond the entropy–energy / cap bounds.

---

## 3. Correlation / positive-association / conditional-entropy attempts

Artifacts: `outputs/proof_attempts.json` (phase-1 baseline),
`outputs/cap_collision_bound.json`, `scripts/cap_collision_bound.py`,
`scripts/conditional_renyi_bound.py` -> `outputs/conditional_renyi_bound.json`.

### 3.1 Positive association from `K_T>=0`

`K_T>=0` is equivalent to `E_q[f(X)f(Y)] >= (E_p f)^2` for every real `f` (same
function on both replicas), i.e. `Cov_q(f(X),f(Y))>=0`. It does **not** imply
cross-covariances for different `f,g`; `S62` has `C1<0` (so the variance/covariance
combination can be negative). Choosing `f=log p_x` gives
`E_q[log p_X log p_Y] >= H(p)^2`, a lower bound on a second moment, not an upper
bound on `I_q`; no quantitative entropy consequence followed. FKG/Griffiths
correlation inequalities for `W_s^{tensor n}` as a Gibbs interaction were not
obtained: the interaction `s^{a}` is antiferromagnetic in `a` (`s<1`) and the
reference measure `p tensor p` is not a product measure; only the same-function
`K_T>=0` covariance is available. This is recorded as a negative step.

### 3.2 Conditional-entropy lower bounds

We need `H(Y|X) >= B_req := -7H(p)-8 ln m` for TRMI(1/8) (since
`7H+H(Y|X)+8 ln m>=0`). Three lower bounds were tested:

1. `H(Y|X) >= sum_x p_x h2(p_x/m)` (from `K_xx=p_x/m`, phase1): values
   n=1 .367746, n=2 .402616, p* .399741, S62 .505655 vs `B_req` -1.132582,
   -.169097, .141435, .616343; passes n=1,2,p*, fails S62.
2. Water-filling with off-diagonal caps `K_xy<=s p_y/m` (phase1): values
   n=1 .447999, n=2 .514712, p* .631610, S62 **.612154** vs `.616343` (short
   `.004189`); passes n=1,2,p*, fails S62.
3. Rényi conditional collision bound
   `H(Y|X) >= -sum_x p_x log sum_y K_xy^2`: values n=1 .379138, n=2 .422931,
   p* .553889, S62 **.551878** vs `.616343`; passes n=1,2,p*, fails S62.

No conditional-entropy bound tested closes TRMI at S62; the exact conditional
entropy itself is `.676855` at S62 and passes, so the gap is in the lower-bound
technique. All three are proved universal lower bounds; they are not enough.

### 3.3 Cap + collision distributional entropy bound (new universal bound)

For any probability `p` with atom cap `p_x<=m_n(s)` and collision
`C:=sum_x p_x^2 = m_n(s) q_x`, the minimum entropy is attained at an extremal
distribution with `k` atoms at the cap `m`, `l` equal atoms `r`, and one atom `t`
(satisfying `sum=1`, `sum p^2=C`); we enumerate this family (`cap_collision_bound.py`).
It yields the universal bound `Delta_n >= (minH(m_n,C)-ln m_n(s))/n`, which is
strictly stronger than the Rényi/collision bound `Delta>=log(1/q_x)/n` in some
regimes. Comparison with `H_req=(1/8)I_q-ln m`:

| point | `H` actual | `H_req` | `minH(cap,collision)` | margin `minH-H_req` | sufficient? |
|---|---:|---:|---:|---:|---|
| n=1, s=.6 | 1.511664 | 1.314091 | 1.478341 | +0.164250 | yes |
| n=2, s=.6 | 2.735466 | 2.649801 | 2.666305 | +0.016504 | yes |
| p*, s=.6 | 4.048400 | 3.980203 | 3.910097 | -0.070106 | **no** |
| S62 | 3.968633 | 3.961069 | 3.907289 | -0.053780 | **no** |
| S65 | 3.998575 | 3.958591 | 3.929152 | -0.029439 | **no** |
| n=2 crystal s=.7 | 2.481728 | 2.627915 | 2.445810 | -0.182105 | **no** |

This is a new universal entropy lower bound, but it does not prove TRMI for
`n>=3` (and fails at S62 even though S62 passes TRMI).

---

## 4. All-KKT / all-SOSC strengthening: plausible, not refuted

Artifacts: `outputs/all_kkt_evidence.json`, `outputs/local_kkt_trmi_scan.json`,
`outputs/local_trmi_search.json`, `outputs/local_trmi_multiswap.json`,
`outputs/s62_s65_trmi_check.json`.

If TRMI(1/8) held for **all** local KKT minima satisfying `K_T>=0` (not only
global minimisers), any proof could stop at KKT + second-order. Evidence:
- Exact strict local KKT S62: ratio `.12729784`, `G=+.00756399>0` (holds).
  S65: `.13718986`, `G=+.03998387>0` (holds). Phase-0 synthesis's statement that
  TRMI fails at S62/S65 was wrong; only EOH fails there.
- n=1: all 15 KKT points at each s=.56,.58,.60 pass (min ratios `.309736`,
  `.310648`, `.291527`).
- n=2 random local-KKT scans (97,99,99 distinct at s=.56,.58,.60): all pass,
  min ratios `.197646,.179102,.163601`.
- n=3 random local-KKT scans (50 each at s=.56,.58,.60): all pass, min ratios
  `.214898,.186171,.161465`; S62 remains the lowest-ratio KKT point found.
- n=4: w4's candidates at s=.56/.60 (products and others) pass; min ratio
  `.163601`.
- 50 perturbations of S62 returned only S62; a 4000-proposal random 2-5-swap
  support search around S62 found **0** feasible new local KKT points (the local
  KKT at S62 appears isolated in support space).

All-KKT constant: `beta` cannot exceed `.12729784` (S62). `beta=1/7` already fails
at S62; `beta=1/8` survives with margin `.00229784`. Global-window data allow
`beta<=.14528833` at p*. No KKT/SOSC counterexample was found, so the all-KKT
strengthening remains plausible and unproved; it is not the stated target.

---

## 5. Certified-global counterexample / global status

- **No new certified-global counterexample at n=3 or n=4 inside `[u1,3/5]`.**
  n=3 p* global optimality is open (DNN/level-2 gaps); n=2 s<1 global equality is
  open (strict local KKT + certified K1 bracket only; DNN gap 2.58% at s=.60);
  n=4 global optimality open. No branch-and-bound/copositivity SDP certificate was
  completed in this phase; the review of w4's n=4 search found all candidates
  passing TRMI (`>=.1636` at s=.60).
- **Certified-global outside-window counterexample (exact; from Phase 1):**
  n=2 crystal `s=7/10,3/4,4/5,17/20,9/10,19/20` (Stage-30 global certificates)
  give `G<0`, ratios `.0614716,.0616311,.0616055,.0614259,.0611186,.0607058`;
  `s=1` exact codes give `Delta=0`, `I_q=ln alpha_n`, failure for all beta>0.
  Any interval enlargement containing `s>=.70` is refuted. See
  `outputs/crystal_global_trmi.json`, `outputs/exact_ineq.json`.

---

## 6. Exactly one missing all-`n` lemma / proof plan

**Missing lemma (unchanged):** TRMI(1/8) for all `n>=1`, all `s in [u1,3/5]`,
all global minimisers `p` of `m_n(s)`:
```
H(p)+ln m_n(s) >= (1/8)(2H(p)-H(q))   <=>   Delta_n(s;p) >= (1/8) I_q(X;Y)/n.
```
With the proved all-n bound `I_q/n >= L0=ln(vartheta u1)=.610399281818`, it
implies an interval entropy floor `D_n(s)>=.07629991` and (conditionally)
`Theta(C7)<vartheta`; phase-1 lead's refined conditional value is
`Theta<=3.3093664483` (using `L1(s)` envelope; **conditional only, not proved**).

**Sufficient sublemmas for a spectral/Rényi proof attempt (new, all unproved):**
- RENYI(3/2): `8 n Delta >= D_{3/2}(q||p tensor p)` (survives S62/S65; fails
  crystals; all window rows pass). This is the cleanest spectral-type target.
- SPEC: `8 n Delta >= log(1+chi^2)=D_2` (holds window/S65, fails S62).
- `H(p)>= (9/8)(-ln m_n(s))` (holds window, fails S62).
- Conditional-entropy water-filling / Rényi / cap+collision bounds: universal but
  insufficient at S62 or p*.

**Falsifier candidates:**
1. A global minimiser at some `s in [u1,3/5]` with `8nDelta<I_q` (none found;
   p* ratio `.145288` is closest computed global candidate).
2. Enlargement to `s>=.70`: refuted exactly by certified-global n=2 crystals.
3. A local KKT/SOSC point with `8nDelta<I_q` (none found; S62 margin
   `.00230` in beta, RENYI(3/2) passes; multi-swap/perturbation searches
   negative).
4. Non-crystallinity: an exact uniform max-code global minimiser at some
   `s in (u1,1)` would make `Delta=0` while `I_q=ln alpha_n>0`; none found for
   C7 at s∈[u1,.70].

**Next proof steps.**
(i) Prove RENYI(3/2) for global minimisers, using global minimality in `s` and
the exact energy representation `p^T W_{s^{3/2}}^{tensor n}p/m^{3/2}`; this is
the first spectral/Rényi majorant that survives S62/S65. (ii) Alternatively
prove SPEC `8nDelta>=log(1+chi^2)` only for global minimisers, using
outside-support copositivity to exclude S62. (iii) If a KKT-only proof is sought,
sharpen the conditional-entropy water-filling bound at S62: the exact bound is
short by `.00419`; include the actual `s^{a}` caps or component structure
(K has 3 components at S62). (iv) Independently certify global optimality of p*
(n=3) or n=2 s=.6 and n=4, or find an exact global counterexample; until then
no inside-window global verdict is possible.

---

## 7. Claims status ledger (Phase 2)

| # | Claim | Status | Evidence |
|---:|---|---|---|
| 1 | Spectral profile: K reversible, `K_xx=p_x/m`, `trace=1/m`, `sum_{j>=1}λ_j=1/m-1`, mult(1)=# components; `K_T>=0` at local KKT | exact algebra + numeric spectral check | `scripts/spectral_candidate_tests.py`, `spectral_components.py`, outputs |
| 2 | `chi^2=Σλ_j²`, `D_2=ln(1+χ²)`, `I_q<=D_2` | exact/standard; numerically verified | `outputs/spectral_candidate_tests.json` |
| 3 | SPEC `8nΔ>=ln(1+χ²)` holds n=1,2,p*,S65/window, fails S62 and crystals | numeric at exact rational/KKT points | `outputs/spectral_candidate_tests.json`, `renyi_alpha_window_scan.json` |
| 4 | Rényi `I_q<=D_α<=-lnm` for α>=1 | proved algebra (Rényi monotonicity + `W_{s^α}<=W_s`) | §2 |
| 5 | RENYI(3/2) holds all 10 computed window rows, S62 (`1.00439`), S65; fails crystals; α=7/4 fails S62; S62 threshold α*=1.693414985 | numeric; candidate sublemma | `outputs/renyi_alpha_tests.json`, `renyi_alpha_window_scan.json`, `renyi_alpha_threshold.json` |
| 6 | `H(Y|X)>=Σp h2(p/m)`, waterfill, Rényi conditional bound: sufficient n=1,2,p*, fail S62 | proved lower bounds; numeric obstruction | `outputs/proof_attempts.json`, `outputs/conditional_renyi_bound.json` (rerun script) |
| 7 | Cap+collision distributional entropy bound sufficient n=1,2; fails p*,S62,S65,crystal | extremal enumeration + numerical optimization of lower bound | `outputs/cap_collision_bound.json`, `scripts/cap_collision_bound.py` |
| 8 | All-KKT/all-SOSC TRMI plausible: S62/S65 pass; n=1 all 15 KKT pass; random local scans pass; 4000 multi-swap search finds 0 new local KKT; perturbations return S62 | numeric/exact local tests | `outputs/all_kkt_evidence.json`, `outputs/local_kkt_trmi_scan.json`, `outputs/local_trmi_search.json`, `outputs/local_trmi_multiswap.json` |
| 9 | All-KKT beta max ≤.12729784 (S62); global-window beta data max .14528833 (p*) | numeric/sharp-constant summary | `outputs/sharp_constants.json` |
| 10 | Certified-global n=2 crystal fails TRMI for s=.70-.95 (ratios .0607-.0616); s=1 codes fail | exact rational Q + rational log bounds; Stage-30 certified global | `outputs/crystal_global_trmi.json` |
| 11 | No certified-global counterexample inside window at n=3/4; no new global certificate obtained; p* global open | negative search/status report | this README; `outputs/n4_trmi_review.json` |
| 12 | TRMI(1/8) all-n remains OPEN; single missing lemma M-TRMI(1/8) | unproved | submission.json |

---

## 8. Reproduction

From `runs/phase2/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
Phase-2 scripts:
- `spectral_candidate_tests.py` -> `outputs/spectral_candidate_tests.json`
- `spectral_components.py` -> `outputs/spectral_components.json`
- `renyi_alpha_tests.py` -> `outputs/renyi_alpha_tests.json`
- `renyi_alpha_window_scan.py` -> `outputs/renyi_alpha_window_scan.json`
- `renyi_alpha_threshold.py` -> `outputs/renyi_alpha_threshold.json`
- `all_kkt_n1_scan.py` -> `outputs/all_kkt_evidence.json`
- `search_local_trmi_multiswap.py` -> `outputs/local_trmi_multiswap.json`
- `cap_collision_bound.py` -> `outputs/cap_collision_bound.json`
- `conditional_renyi_bound.py` -> `outputs/conditional_renyi_bound.json`
- `verify_s62_trmi.py`, `crystal_global_trmi.py`, `n3_continuation.py`,
  `n4_review.py`, `sharp_constants.py`, `proof_attempts.py`,
  `local_kkt_trmi_scan.py`, `search_local_trmi.py` (copied from Phase 1; outputs
  already present in `outputs/`).
Baseline Phase-0 scripts (`n1_exact.py`, `n2_minimizers.py`, `n3_minimizers.py`,
`exact_ineq_check.py`, `inequality_analysis.py`, `local_kkt_scan.py`,
`conditional_bound.py`) are also copied and runnable from this directory;
`entropy_lib.py` resolves `OUT` to this Phase-2 member directory. No pycache,
network, installs or git; writes only under this member directory (apart from
read-only reads of Phase-0/1 data).

---

## 9. Handoff to lead

- **Positive Phase-2:** spectral profile/multiplicity law for K; χ²/D₂/HGR
  diagnostics; new Rényi-family majorants and the RENYI(3/2) candidate
  (survives S62/S65, fails crystals); exact evidence that S62/S65 pass TRMI and
  that all-KKT strengthening is plausible; cap+collision universal bound;
  no local counterexample through 4000-proposal search.
- **Negative Phase-2:** no all-n proof; SPEC/D₂ and stronger `H>=9/8(-lnm)` fail
  at S62; conditional-entropy/water-filling short at S62; symmetry/induction
  fail; HGR/λ_max~1 and LSI route not closing; no new certified-global
  counterexample or global certificate at n=3/4.
- **Blocker to record:** M-TRMI(1/8) unchanged; sufficient spectral sublemma
  RENYI(3/2) (or global-only SPEC) remains open; outside-window certified crystal
  counterexample exact; all-KKT strengthening plausible.
