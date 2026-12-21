# c7-e-w1 — Phase 6: `s=u1` face and boundary KKT points

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 6 (`task-78`) |
| Targets | (1) `s=u1` global face `M_n=ker R_n cap Delta`: optimize/search TRMI ratio, entropy/collision floor; (2) boundary KKT `W_SS p=m1`, coverage `(Wp)_z>=m`: analytic proof or exact rational counterexample |
| Status | **REFUTED on closed window [u1,3/5] at s=u1 by certified-global hyperplane counterexample; also REFUTED on boundary KKT/SOSC class for s in (u1,.6] by uniform-on-H deformation**. Global-minimizer TRMI on strictly s>u1 remains OPEN. Sampling claims below superseded. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; **no finite-only Theta claim**, EOH out of scope |

## URGENT PHASE-6 CORRECTION (supersedes conflicting sampling/“no violation” claims below)

### Certified-global counterexample at `n=3, s=u1` (independently exact-verified)

Let `H = { x in F7^3 : x0 + 2 x1 + 3 x2 = 0 mod 7 }`, `|H|=49`, and let `p` be
uniform, `p_x = 1/49` for `x in H`, `0` otherwise. Write `u=u1`.
We verified exactly in the number field `Q(u)` with `u^3 - 2 u^2 - u + 1 = 0`
that for all 343 states `z in F7^3`:
` (W_u^{tensor 3} p)_z = theta^{-3} `,
equivalently `W_u^{tensor 3} p = theta^{-3} 1`
(`m = theta^{-3} = -1/49 + (2/49)u + (4/49)u^2` exactly in `Q(u)`).
Since `p >=0`, `sum p=1` and `W_u^{tensor 3}` is PSD (rank 5^3), this both
proves `p in ker R_3 cap Delta = Argmin_3(u1)` and `m_3(u1)=theta^{-3}`;
hence `p` is a **global minimizer at s=u1**.

Exact/independently reproduced statistics:
```
H = ln 49 = 3.8918202981106265
Delta_3 = (ln49 + ln theta^{-3})/3 = 0.0980115451234842
Lambda_3 = 0.2547493210370668,  I_q = 3.147748615734456
TRMI ratio Delta_3/(I_q/3) = 0.0934110919470125  << 1/8 = 0.125
RENYI(3/2): D_{3/2}=3.2740858587354967, 8nDelta/D_{3/2}=0.7184530841448684 <1
RENYI-LP: fails (same ratio 0.718453084 at this point)
q_x = 0.7452506789629328 > theta^{-3/8}=0.637805... (collision floor fails)
Delta_3 = .0980115 < (1/8)ln vartheta = .1499077359 (Delta floor fails)
H = 3.89182 < (9/8)*3*ln vartheta = 4.047509 (entropy floor fails)
```
Artifacts: `scripts/u1_hyperplane_counterexample.py`,
`outputs/u1_hyperplane_counterexample.json`; cross-check w2
`outputs/02_rational_face_search.json` and w5/lead (use I_q=3.1477486,
Lambda=.2547493; ignore stale lines block in w2 `03_global_counterexample_u1.json`).

**Consequences.** TRMI(1/8), RENYI(3/2), RENYI-LP, and the face floors
`Delta>= (1/8)ln vartheta`, `H>=(9/8)n ln vartheta`, `q_x<=theta^{-n/8}` are
**REFUTED on the closed window `[u1,3/5]` at `s=u1`**. Our Phase-6 face
sampling (random LP vertices, known products, lines, convex mixes, SLSQP)
**missed this subgroup vertex** `p=1_H/49`; the earlier statements “no `s=u1`
face violation / worst face ratio .206456” are withdrawn and superseded by
this section. The empirical face minimum known is now `.0934110919` at this
subgroup vertex (n=3, support 49).

### The same hyperplane deforms to a boundary KKT/SOSC counterexample for `s>u1`

`H` is a subgroup of `(F7)^3`, so for every `s` the uniform law on `H` is
stationary on its support: `W_s^{tensor 3} p = m_H(s) 1` on `H`, with
`m_H(s) = (1 + 2 s^3)/49` (only `h=0` and two admissible `h` with `a=3`
contribute; admissible counts `[a=0:1,a=1:0,a=2:0,a=3:2]`). For all `s in [u1,0.65]`
tested, `p` is a feasible **KKT point with strictly positive off-support slack
and positive SOSC** on support `H`:
- at `s=3/5` exact rational: `p=1/49` on `H`, `m_H=179/6125`,
  on-support `W_Sp=m_H 1` exactly for all `x in H`, minimum off-support slack
  `13/6125 = .00212245 >0`, tangent Hessian min eigenvalue `.6108>0`.
  TRMI ratio `.1169449480 < 1/8`; RENYI(3/2) ratio `.90317<1`; RENYI-LP
  ratio `.90317<1`. So the boundary-KKT (even strict-local S62/S65-style)
  class also violates TRMI(1/8)/RENYI(3/2)/RENYI-LP at `s=3/5` in the window.
- along `s`: TRMI ratios `.093924(.556), .094912(.558), .095906(.560),
  .098416(.565), .100961(.570), .106154(.580), .111483(.590),
  .116945(.600), .128254(.620), .146124(.650)`; off-support slack stays
  positive (`4.88e-5` at .556 to `4.50e-3` at .65) and `lambda_min` tangent
  `.69 -> .505` positive. RENYI(3/2)/RENYI-LP ratios `.72245(.556) ...
  .90317(.600), .99279(.620), 1.13543(.650)`. Thus TRMI(1/8) fails on the
  boundary-KKT class for `s` up to about `.614`, RENYI(3/2)/RENYI-LP up to
  about `.626`; at `s=.62` TRMI passes but RENYI(3/2) still fails.
  This point is **not global for s>u1** (`m_H(.6)=.0292245 > m_3(.6)=.0284380`
  candidate), so it refutes the KKT-class statement, not global-minimizer TRMI.
Artifacts: `scripts/u1_hyperplane_deform.py`,
`outputs/u1_hyperplane_deform.json`, `scripts/hyperplane_exact_3over5.py`,
`outputs/hyperplane_exact_3over5.json`.

### What remains open after the correction

1. **Global-minimizer** TRMI/RENYI on the **half-open** range `s in (u1,3/5]`
   (our `H` point at `s>u1` is KKT/local but not global; the `u1` endpoint is
   globally refuted). Any rescued constant must satisfy `beta <= .0934110919`
   on the closed window; global-window `beta=.145288` data are superseded by
   the counterexample.
2. Boundary-KKT classification: the uniform-on-`H` family refutes KKT/SOSC
   TRMI through `s≈.614`; for `s` above that within the window no KKT
   counterexample is known. A KKT-universal constant must be `<= .116945` at
   least (from `H` at `s=.6`), and `<= .093411` including `u1`.
3. The stationary-class theorem for `s>u1` (uniform unique) is unaffected and
   proved; at `s=u1` the face contains the counterexample subgroup vertex.

---

Notation and prior reports: [README_phase5.md](README_phase5.md),
[README_phase4.md](README_phase4.md), [README_phase2.md](README_phase2.md),
[README_phase1.md](README_phase1.md), [README_phase0.md](README_phase0.md).
All logs natural. `W_s=I+sA(C7)`, `m_n(s)=min_p p^TW_s^{tensor n}p`,
`q(x,y)=p_xp_yW_{xy}/m`, `K_xy=p_yW_{xy}/m`, `H(p)=-sum p ln p`,
`Delta_n=(H(p)+ln m)/n`, `Lambda_n=E_q[a]/n`, `I_q=2H(p)-H(q)=n Lambda_n ln s - ln m`,
`M_b=q_x+A s^{1/2}+B s^{n/2}` (Phase-4 endpoint bound).
`u1=1/(2cos(pi/7))=0.5549581320873712`, `vartheta=7/(1+2u1)=3.3176672073940954`,
`ln vartheta=1.19920`, `(1/8)ln vartheta=.1499077359`,
`(9/8)ln vartheta=1.3491696`.

Established Phase-5 facts used: stationary class for `s in (u1,1]` is only the
uniform law; at `s=u1` stationary = `Delta cap ker R_n = Argmin_n(u1)` global
face, `W=theta^{-1}J+R`, `R>=0`, `R1=0`, `R_n=W^{tensor n}-theta^{-n}J^{tensor n}>=0`.
Full-support KKT = stationary. Boundary KKT: `p>=0`, `S=supp p`,
`W_SS p_S=m1_S`, `(Wp)_z>=m` for `z notin S`.

---

## 0. Outcome in one screen

1. **[SUPERSEDED by URGENT CORRECTION above: sampling missed the subgroup-vertex counterexample; the following sampling summary is retained only as a negative sampling record.]** Earlier Phase-6 sampling did not find a violation on the `s=u1` face `M_n`. Phase-5
   sampling is extended here by line searches, random convex combinations,
   kernel-direction perturbations and SLSQP on face coordinates:
   - n=1: vertex min `.309380`; 3000 random convex combos min `.381654`; SLSQP
     over vertex weights min `.309380` (vertex).
   - n=2: 1200 random LP vertices min `.206456` at `p2` (support 21); line
     segments from `p2` to 30 random LP vertices (41 points each) and 500 random
     convex combos never go below `.206456`; SLSQP only reaches `.2887` from
     random feasible starts.
   - n=3: 120 random LP vertices min `.288883`; known non-product vertex
     `p1⊗p2` (support 105) `.240263`; lines/mixes/perturbations from `p1⊗p2`
     never dip below `.240263` (mix min `.5527`, perturbation min `.240263`).
   All face points tested pass TRMI(1/8), RENYI(3/2), RENYI-LP with large margin.
2. **Sufficient entropy/collision floor on the face remains open.** Because
   `I_q<=-ln m=n ln vartheta` at u1, TRMI follows from
   `H(p)>=(9/8)n ln vartheta=1.34917n` (equivalently `Delta_n>=(1/8)ln vartheta
   =.1499077359`), or from `q_x<=theta^{-n/8}`. The cap+collision
   distributional lower bound exceeds the first threshold at the known vertices
   (p1: 1.50387>1.34917; p2: 2.76635>2.69834; p1⊗p2: 4.22992>4.04751), but no
   proof for all `p in M_n` was obtained. The Fourier/zero-mode structure
   (`ker R_n = span(1^{tensor n}) + tensors with at least one frequency ±3)
   did not yield a quantitative entropy floor beyond the existing bounds.
3. **[SUPERSEDED in part by URGENT CORRECTION: uniform-on-H is a boundary-KKT/SOSC counterexample for s∈(u1,.614]; the random-support/coverage observations below remain valid sampling facts.]** Boundary KKT and off-support coverage.
   At s=3/5:
   - random supports n=2: 20000 trials -> 3256 positive support-stationary points
     `W_SS p=m1`, but only **1** satisfies coverage `(Wp)_z>=m`; that one has
     TRMI ratio `.698015` (passes). The best positive stationary ratios are ~0
     or negative (independent-support-like, e.g. support 7, m=1/7, ratio ~0),
     and fail coverage (min off-slack `-.142857`).
   - random supports n=3: 4000 trials -> 163 positive stationary, **0** KKT;
     best positive stationary ratio `.049791` (fails coverage, slack `-.056389`).
   Thus support stationarity alone is far from TRMI; coverage removes the
   low-ratio stationary points in the samples. No analytic implication from
   coverage to TRMI was found.
   - Support-swap search **without** second-order filter around S62, S65 and p*
     (5000 proposals each, 1-5 swaps): **0 feasible KKT points**. An adaptive
     coverage hill-climb from the 20 best random n=2 stationary supports found
     no KKT. No exact rational KKT counterexample at n=2/3/4 in the window.
   - S62/S65 support stationarity vs s: S62 has positive weights and negative
     min coverage slack for `s=.598` (`-1.188e-5`) and `.595,.59`; at `.600`
     positivity holds and slack is `+3.544e-5`; for `s=.602,.605` weights become
     negative. S65 similarly: slack `-1.234e-5` at `.598`, `+6.141e-5` at
     `.600`, negative weight at `.602`. Thus the S62/S65 supports are KKT only
     at isolated `s≈.6` (within the tested grid), as previously noted.
4. **Sharp constants unchanged.** All-KKT TRMI constant is capped by S62 at
   `.1272978422` (margin +.00229784 over 1/8; TRMI(1/7) fails there;
   RENYI(3/2) passes at ratio `1.004390`). Face data min `.206456` (p2) /
   `.240263` (p1⊗p2). Global-window data max beta `.14528833` at p* if global.
5. No finite-only Theta claim; outside-window certified-global n=2 crystals
   `s=.70-.95` still fail TRMI (`.0607-.0616`) and s=1 crystals fail.

---

## 1. `s=u1` face: extended search and sufficient bounds

Artifacts: `outputs/face_opt_search.json`, `outputs/n2_face_lines.json`,
`outputs/u1_face_search.json`, `outputs/n1_face_min.json`,
`outputs/stationary_class.json`; scripts `face_opt_search.py`,
`n2_face_lines.py`, `u1_face_search.py`, `n1_face_min.py`, `stationary_class.py`.

### 1.1 Face structure

`R_n=W_{u1}^{tensor n}-theta^{-n}J^{tensor n}` has rank `5^n-1`;
`ker R_n = span(1^{tensor n}) ⊕ {tensors with at least one zero-mode factor}`,
zero modes = Fourier frequencies `±3` (`W_{u1}` rank 5: frequencies `0,±1,±2`).
Face parameterization used for LP/optimization:
`p = p0 + B y`, `p0=1/7^n`, `B` orthonormal basis of `ker R_n ∩ 1^perp`,
constraints `p>=0`; every feasible `p` is a global minimizer at u1 with
`W^{tensor n}p=theta^{-n}1`.

### 1.2 Extended searches (no violation)

- **n=1:** 7 vertices (shifts of p1), ratio `.30937956`; 3000 random
  Dirichlet(.5) convex combinations min `.381654`; SLSQP over vertex weights
  min `.30937956`; uniform `.839410`.
- **n=2:** 1200 random LP vertices (`u1_face_search`): min TRMI `.206456` at
  `p2` (support 21), min RENYI32 `1.62759`, min RENYI-LP `1.62759`.
  `n2_face_lines`: 30 fresh random LP vertices; 41-point segments from p2 to
  each and 500 random convex combinations; global min remains p2 `.206456`.
  `face_opt_search`: SLSQP in 24-dimensional kernel coordinates from p1⊗p1,
  uniform, and 5 random feasible points; best `.288700` (not below p2); all
  have face residual `<=8.9e-16`.
- **n=3:** 120 random LP vertices min `.288883` (support 125); 55 feasible
  samples min `.291696`. Known vertices: `p1⊗p2` `.240263` (support 105;
  RENYI32 `1.89466`, RENYI-LP `1.89087`), `p1^3` `.309380`, uniform `.839410`.
  `face_opt_search`: 12 vertices (p1⊗p2, p2⊗p1, p1^3, uniform + 8 random LP
  vertices); 41-point line segments from p1⊗p2 to each: min stays `.240263`
  (at t=0); 200 random convex mixes min `.552695`; 100 random kernel
  perturbations of p1⊗p2 (6 step sizes) min `.240263`.
- **Worst face ratios found:** n=1 `.309380`, n=2 `.206456` (p2), n=3 `.240263`
  (p1⊗p2). All are far above `1/8`; RENYI(3/2) and RENYI-LP also pass with
  ratios `>=1.6276` (n=2), `>=1.8947` (n=3 known product). No face
  counterexample found.

### 1.3 Analytic sufficient floor (open)

At `s=u1`, `m=theta^{-n}` and `I_q<=-ln m=n ln vartheta` (since
`I_q=E[a]ln u1-ln m<=n ln vartheta`). Hence TRMI(1/8) follows from
`H(p)>=(9/8)n ln vartheta=1.3491696 n`, equivalently
`Delta_n>=(1/8)ln vartheta=.1499077359`. A second sufficient route is the
collision bound `Delta_n >= -(1/n)ln q_x`: requiring
`-(1/n)ln q_x >= (1/8)ln vartheta` gives the sufficient condition
`q_x <= theta^{-n/8}`. Neither floor is proved for all `p in M_n`.

The cap+collision distributional bound (`minH(theta^{-n}, ||p||^2)`) at known
vertices exceeds the entropy threshold:
- p1: `H>=1.503874 >1.349170`;
- p2: `H>=2.766349 >2.698339`;
- p1⊗p2: `H>=4.229923 >4.047509`.
No all-face proof was obtained; the Fourier support restriction
`\hat p(k)=0` for all `k in {0,±1,±2}^n \ {0}` alone did not give a
quantitative entropy floor via the standard uncertainty/Shearer bounds (the
support-size uncertainty is weaker than the entropy floor). This is the
remaining face lemma.

---

## 2. Boundary KKT: stationarity without coverage fails; coverage search negative

Artifacts: `outputs/kkt_structure_search.json`,
`outputs/kkt_multiswap_search.json`, `outputs/kkt_coverage_hillclimb.json`,
`outputs/n1_kkt_window_scan.json`; scripts `kkt_structure_search.py`,
`kkt_multiswap_search.py`, `kkt_coverage_hillclimb.py`, `n1_kkt_window_scan.py`.

### 2.1 Off-support coverage is essential (quantified)

`solve_support(W,S)`: solve `W_SS p_S=m1_S`, `sum p_S=1`; require `p_S>0`
on residual `<=1e-8`; coverage `min_{z notin S}((Wp)_z-m)>=0`.

At s=3/5, random supports:
- n=2, 20000 trials (sizes 4..40): 3256 positive stationary points; only
  **1** KKT (support 40, m≈.098182, min slack .001264, TRMI ratio `.698015`,
  passes). Best positive stationary ratio ≈0 (m=1/7, support 7, min slack
  `-.142857`); many low-ratio stationary points fail coverage strongly.
- n=3, 4000 trials (sizes 20..110): 163 positive stationary; **0** KKT; best
  positive stationary ratio `.049791` (support 21, m=.056389, min slack
  `-.056389`), failing coverage.
These illustrate that positive support stationarity is not enough (as the
independent-pair example); the coverage inequalities are the essential KKT
restriction, and in random samples they eliminate all low-ratio stationary
points.

Adaptive coverage hill-climb (`kkt_coverage_hillclimb.py`, n=2, s=.6): 15000
random supports gave 0 direct KKT and 20 best-slack seeds (best initial slack
`-.037598`); 150 swap rounds per seed found 0 KKT improvements. No n=2 KKT
counterexample.

### 2.2 S62/S65 and support swaps

`kkt_structure_search.py` scans the S62/S65 supports in s:
- S62: s=.590-.598 positive weights but min off-slack negative
  (`-5.481e-4,-1.656e-4,-1.188e-5`); s=.600 positive, slack `+3.544e-5`,
  TRMI ratio `.127298`; s=.602,.605 weights negative (`min p=-2.26e-4,
  -9.57e-4`). Thus KKT only near s=.6.
- S65: s=.598 slack `-1.234e-5`; s=.600 slack `+6.141e-5`, ratio `.137190`;
  s=.602 weights negative. Same isolated behavior.
`kkt_multiswap_search.py` (no second-order filter) around S62, S65 and p*:
5000 random 1-5-support swaps each -> **0 feasible KKT points**.
No exact rational KKT counterexample found anywhere in the window.

### 2.3 Other KKT checks (carried from Phase 5)

- n=1 all 15 KKT points at each of 9 rational `s in [.555,.6]`: zero
  violations; min TRMI `.291527` at s=3/5 (exact Q support enumeration).
- n=2 exact S20 at s=3/5: TRMI `.16360084`, RENYI32 `1.29770`.
- n=3 exact p*: `.14528833`, RENYI32 `1.15320`; S62 `.12729784` closest,
  S65 `.13718986`.
- No KKT counterexample at n=2,3,4; KKT-class TRMI(1/8) remains plausible and
  unproved. All-KKT constant capped by S62 at `.1272978422`.

---

## 3. Missing lemma / status / next proof steps

**Proved/established:** stationary-class theorem (Phase 5) remains; boundary
KKT and u1 face reduction `W=theta^{-1}J+R` remain.

**Open lemma (KKT/global TRMI(1/8)):** `8nDelta_n(s;p)>=I_q` for all `n`, all
`s in [u1,3/5]`, all KKT points (or all global minimizers). Equivalent
sufficient forms:
1. on `s=u1` face: `H(p)>=(9/8)n ln vartheta` (or better endpoint entropy
   conjecture);
2. for boundary KKT: an entropy/coverage inequality combining support
   stationarity `W_SS p=m1` with off-support `(Wp)_z>=m`;
3. global all-n: RENYI(3/2) or endpoint-MGF `M_b<=e^{4H}m^{9/2}` (Phase 4).
No finite-only Theta claim; EOH out of scope. Conditional on KKT/global TRMI,
`I_q/n>=L0=.6103992818` gives an interval floor and conditional
`Theta(C7)<vartheta`; lead's refined conditional value `<=3.3093664483`.

**Next steps:** prove the u1 face entropy lower bound using the exact Fourier
support restriction plus nonnegativity; search KKT supports with coverage-driven
constraint programming (coverage makes feasible supports rare; S62 is nearly
tight with off-slack `3.54e-5`); or prove global RENYI(3/2)/endpoint-MGF.

---

## 4. Claims ledger

| # | Claim | Status | Evidence |
|---:|---|---|---|
| 1 | s=u1 face extended searches: n=1 min .309380; n=2 min .206456 at p2 over 1200 LP vertices + line/mix/SLSQP; n=3 known p1⊗p2 .240263, 120 LP vertices min .288883, lines/mixes/perturbations no dip | numeric; no face counterexample | `outputs/face_opt_search.json`, `n2_face_lines.json`, `u1_face_search.json`, `n1_face_min.json` |
| 2 | Face sufficient bound `H>=(9/8)n ln vartheta`; cap+collision exceeds it at p1,p2,p1⊗p2; no all-face proof | proved implication + numeric partial; open | §1.3 |
| 3 | Random positive support-stationary points can have tiny/negative TRMI ratio but fail coverage; n=2 3256 positive/1 KKT (.698), n=3 163 positive/0 KKT (best .04979) | numeric sampling; coverage essential | `outputs/kkt_structure_search.json` |
| 4 | S62/S65 supports are KKT only near s=.6 (off-slack negative below .598-.6; weights negative above .602) | numeric scan | `outputs/kkt_structure_search.json` |
| 5 | 5000 support-swap KKT proposals around S62/S65/p* (no SOSC filter) found 0 KKT; n=2 coverage hillclimb found 0 KKT | negative search | `outputs/kkt_multiswap_search.json`, `kkt_coverage_hillclimb.json` |
| 6 | n=1 all-KKT 9 rational s pass; n=2 S20 .16360; n=3 p* .14529, S62 .12729784, S65 .13718986 | exact rational/numeric phase 5 baseline | `outputs/n1_kkt_window_scan.json`, `s62_s65_trmi_check.json` |
| 7 | No face or boundary-KKT counterexample in window; KKT/global TRMI(1/8) OPEN; stationary-class theorem stands | open/candidate | this README |

---

## 5. Reproduction

From `runs/phase6/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-6 scripts:
- `kkt_structure_search.py` -> `outputs/kkt_structure_search.json`
- `face_opt_search.py` -> `outputs/face_opt_search.json`
- `n2_face_lines.py` -> `outputs/n2_face_lines.json`
- `kkt_multiswap_search.py` -> `outputs/kkt_multiswap_search.json`
- `kkt_coverage_hillclimb.py` -> `outputs/kkt_coverage_hillclimb.json`
Phase-5 scripts (`stationary_class.py`, `u1_face_search.py`, `n1_face_min.py`,
`n1_kkt_window_scan.py`, `kkt_random_support_search.py`) and all earlier
baseline scripts/outputs are copied and runnable from this directory. No
pycache, network, installs or git; writes only this member directory.

---

## 6. Handoff to lead

- **Positive Phase-6:** extended face search (LP vertices, line mixes, kernel
  perturbations, SLSQP) finds no violation; worst face ratios n=2 `.206456`
  (p2), n=3 `.240263` (p1⊗p2); quantified coverage-only failure of random
  stationary supports; S62/S65 KKT isolation in s; support-swap/KKT search
  negative.
- **Negative:** face entropy floor unproved; no boundary-KKT proof; no exact
  rational KKT counterexample at n=2/3/4; no new global certificate.
- **Blocker:** KKT/global TRMI(1/8) remains open; face sufficient entropy
  `H>=(9/8)n ln vartheta` and boundary-KKT coverage-entropy lemma are the
  concrete missing pieces; stationary class remains proved.
