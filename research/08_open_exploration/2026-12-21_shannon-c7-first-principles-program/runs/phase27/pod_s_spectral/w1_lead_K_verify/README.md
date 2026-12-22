# Phase 27 / Pod S / worker `c7-s-w1` — verification of lead n=6 hitting-plane crystal

**Write scope:** only `runs/phase27/pod_s_spectral/w1_lead_K_verify/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**Lead K and p=uniform K⊥ fully verified; lead E[a], C_full, R_full, R_J, R2, R_phi values reproduced.** At this exact u1 P6 crystal:
```
E[a]=2.012287188989356, target=1.1849606776491175,
C_full=.3264058684183343, R_full=-.06534700081814604  (NEGATIVE),
R_J=.10564876690010072, R2=.19025347302616158, R_phi=.3288200505592529,
H(p)-L6=ln2401-6lnθ=.5880692707409052  (POSITIVE; actual gap).
```
So **R_full is negative** and loses positivity, while R_J/R2/R_phi remain positive and H−L positive. R_full is still ≤H−L (negative), so this kills only R_full as a positive lower bound, not the true entropy gap or R_J/R2/R_phi.

**Lead brief H−L typo:** it reported `H(p)−L6≈4.47989`; correct `ln2401−6lnθ=.5880692707409052`. (H=ln2401=7.7836405962, L6=6lnθ=7.1955713255.)

## 1. K, K⊥ and P6 verification

K basis `v1=(1,1,2,4,6,4)`, `v2=(5,3,2,1,5,6)`.
- |K|=49 (48 nonzero); every nonzero k∈K has a coordinate in {3,4}: **0 bad** (hitting verified).
- `K∩B6={0}` with `B6={0,±1,±2}^6` (intersection size1); `K⊂A6`, `A6={0}∪{vectors with some coord∈{3,4}}` — K subset verified.
- |K⊥|=2401 exactly (enumerated all F7^6); K⊥ is a 4D subspace; annihilator of K⊥ is K.
- `K⊥∩D6` has **13** elements including0 (12 nonzero); they are the row-neighbor deltas for uniform p.
- Uniform p (support2401, p_y=1/2401): `W^{⊗6}p−θ⁻⁶1` max residual **6.51e−19**; pᵀWp=θ⁻⁶=.0007498995261957689 (difference −6.5e−19); Fourier support K⊂allowed zero-mode union, so exact P6/KKT global minimizer.
- Product identity verified: `E_q[∏q_j(Y_j)]=C_full`; direct product check difference `−3.7e−14`.

## 2. Sequential row statistics at uniform K⊥

Each of 2401 rows has 13 neighbors `x+δ` (`δ∈K⊥∩D6`), weights `u1^{#nonzero δ}`; level E_C, E_H, E[−ln C], Eφ:

| level i | E C_i | E H(q_i) | E[−ln C_i] | E φ(C_i) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | .4941442359709267 | .8756753165855264 | .7049278287610777 | .7252597193445502 |
| 1 | .8265849031289910 | .2995665811891830 | .2428191628411242 | .2535851735954069 |
| 2 | .7282974669664807 | .4910343571053514 | .3268074377683170 | .4281821417585336 |
| 3 | .9247949246534216 | .1067536935098795 | .1006597213047602 | .1067536935098795 |
| 4 | 1.0 | 0.0 | 0.0 | 0.0 |
| 5 | 1.0 | 0.0 | 0.0 | 0.0 |
| **Σ** | — | **1.7730299483899885** | **1.375213884326299** | **1.513780728708311** |

`R_J=Σ−ln(E C_i)−target=.10564876690010072`; `R2=ΣE−lnC_i−target=.19025347302616158`; `R_phi=ΣEφ−target=.3288200505592529`; all positive. `R_full=−ln C_full−target=−.06534700081814604` negative. H−L=H(Y|X)−target=.5880692707409052>0.

## 3. Lead comparison

| quantity | lead | w1 verified |
| :--- | ---: | ---: |
| E[a] | 2.012287189 | 2.012287188989356 |
| C_full | .3264058684 | .3264058684183343 |
| R_full | −.0653470008 | −.06534700081814604 |
| R_J | .105648767 | .10564876690010072 |
| R2 | .190253473 | .19025347302616158 |
| R_phi | ≈.32882 | .3288200505592529 |
| H−L | brief said 4.47989 | **.5880692707409052** (correct) |

Which bounds fail: **R_full only** (negative). R_J/R2/R_phi remain positive; H−L positive. This crystal is a valid P6/exact u1 minimizer and refutes positivity of the R_full relaxation, not R_J/R2/R_phi, TRMI, or collision floors. No finite-only `Theta(C7)` claim.

## Files/reproduce

- `scripts/01_verify_K_crystal.py` — K/K⊥ enumeration, hitting/B6/A6 checks, W6p residual, row/sequential statistics, exact values (~5 s).
- `outputs/01_verify_K_crystal.json`, `outputs/summary.json`.
- `README.md`, `submission.md`.

Run pinned command. No files outside scope; no `__pycache__`.

## Addendum: w2 orbit5 independent verification — R_J NEGATIVE

w2's full5040 permutation scan found a second n=6 hitting-plane crystal (orbit5, basis rows `[[0,1],[2,5],[3,3],[1,2],[1,0],[0,2]]` i.e. `v1=(0,2,3,1,1,0)`, `v2=(1,5,3,2,0,2)`). Independent recomputation (`scripts/02_verify_orbit5.py` → `outputs/02_verify_orbit5.json`):
- K: |K|=49 (48 nonzero), hitting {3,4} **0 bad**; K∩B6={0}; K⊂A6 true.
- |K⊥|=2401, `K⊥∩D6` size **11** (10 nonzero); uniform p: `max|W⁶p−θ⁻⁶1|=6.51e−19`, energy θ⁻⁶; exact P6/KKT.
- **Values (independently confirmed):**
  - `E[a]=1.7703915576058782`, target `1.0425173858302760`, `C_full=.3359850893598507`.
  - **`R_J=-.0203981199593579` (NEGATIVE; w2 −.0203981199597654, diff 4e−13)**
  - `R2=.0307471079749773` (w2 .0307471079749806) positive
  - `R_phi=.3281945784727502` (w2 .328194578462991) positive
  - `R_full=.0481711110785470` (w2 .048171111079) positive
  - `H−L=ln2401−6lnθ=.5880692707409052` positive.
- Row EC levels: `[.7346970641,.7376848874,.9582643319,.6928428331,1,1]`; EH sum1.6305866561; Eneg sum1.0732644897; Ephi sum1.3707119643.
- **Conclusion:** genuine P6 exact u1 minimizer with **R_J negative** (R_J positivity false); R2, R_phi, R_full remain positive at this crystal. This kills only R_J positivity as a lower-bound route; actual gap/TRMI remain unrefuted. No finite-only `Theta(C7)` claim.
