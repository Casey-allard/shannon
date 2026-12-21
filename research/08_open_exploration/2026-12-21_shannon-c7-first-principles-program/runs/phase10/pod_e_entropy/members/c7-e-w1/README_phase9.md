# c7-e-w1 — Phase 9: second-moment / variance mechanisms for the entropy–collision gap

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 9 (`task-92`) |
| Target | Entropy gap `H(p)>= (17/16)L_n` / collision `q_x<=m^{1/16}` / any `H>=L_n+c n`, `c>0`; try second-moment/variance/Paley–Zygmund, higher-order copositivity, entropy-vs-collision |
| Status | **UNPROVED**; new exact second-moment/Paley–Zygmund reduction: using actual `E_q[a²]` the second-moment upper bounds on `q_x` pass every known window candidate, but no universal improved `E_q[a²]` bound beyond the trivial `E[a²]<=nE[a]` is proved |
| Corridor | unchanged unconditional `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; **no unconditional finite-only Theta claim** |

Prior reports: [README_phase8.md](README_phase8.md),
[README_phase7.md](README_phase7.md), [README_phase6.md](README_phase6.md),
[README_phase5.md](README_phase5.md), [README_phase4.md](README_phase4.md),
[README_phase2.md](README_phase2.md), [README_phase1.md](README_phase1.md),
[README_phase0.md](README_phase0.md).
Natural logs. `W_s=I+sA(C7)`, `m_n=min p^T W_s^{tensor n}p`,
`q=p_xp_yW_{xy}/m`, `a=#{i:x_i~y_i} in {0,...,n}`,
`H=-sum p ln p`, `L_n=-ln m_n`, `n Delta=H-L_n`,
`Lambda=E_q[a]/n`, `I_q=L_n-n Lambda ln(1/s)`, `q_x=Pr_q[a=0]=||p||²/m`,
`E=E_q[a]=n Lambda`, `E2=E_q[a²]`, `Var=Var_q(a)=E2-E²`.
`u1=1/(2cos(pi/7))=.5549581320873712`, `vartheta=3.3176672073940954`.

---

## 0. Outcome in one screen

1. **Mean-only relaxation.** Since `a in {0,...,n}`, `a <= n 1_{a>=1}` gives
   `Pr_q[a>=1]>=E[a]/n=Lambda`, hence
   **`q_x=Pr[a=0]<=1-Lambda`**. This is the first-moment bound already used
   earlier. It is **not enough** at S62, S65, p* and n=4 p2⊗p2, where
   `1-Lambda > m_n^{1/16}`: S62 `1-Lambda=.83176` vs threshold `.80104`;
   S65 `.82480` vs `.80109`; p* `.87038` vs `.80051`; p2⊗p2 `.85010` vs
   `.74338`. It passes at the tightest u1 hyperplane (`.74525=.74525<thr
   .79863`) but that is not enough for all candidates.
2. **New second-moment/Paley–Zygmund bound (main Phase-9 result).** For any
   nonnegative `a`, Cauchy–Schwarz gives
   `Pr[a>=1]>=E[a]^2/E[a²]`, i.e.
   ```
   q_x <= B_PZ := 1 - E^2/E2.
   ```
   A two-moment linear program over `a in {0,...,n}` with fixed mean `E` and
   second moment `E2` gives an even tighter upper bound
   `q_x <= B_LP(n,E,E2) <= B_PZ`. **Using the actual second moment `E2` of the
   candidate**, both bounds are strictly below the collision threshold
   `m_n^{1/16}` at **every** known window candidate, including S62/S65/p*/p2⊗p2
   where the mean-only bound fails:

   | point | `E[a]` | `E2` | threshold `m^{1/16}` | `B_PZ=1-E²/E2` | `B_LP` | `1-Lambda` |
   |---|---:|---:|---:|---:|---:|---:|
   | u1 hyperplane H | .76425 | 2.29274 | .79863 | .74525 | .74525 | .74525 |
   | H deformation | .90503 | 2.71508 | .80188 | .69832 | .69832 | .69832 |
   | **S62** | .50471 | 1.05611 | .80104 | **.75880** | **.75543** | .83176 (fails) |
   | **S65** | .52560 | 1.09819 | .80109 | **.74845** | **.74504** | .82480 (fails) |
   | **p*** | .38886 | .59799 | .80051 | **.74713** | **.71570** | .87038 (fails) |
   | n2 S20 | .29981 | .40603 | .86219 | .77863 | .75330 | .85010 |
   | p1 u1 | .23411 | .23411 | .92779 | .76589 | .76589 | .76589 |
   | p2 u1 | .38807 | .55489 | .86079 | .72860 | .69534 | .80597 |
   | p1⊗p2 | .62218 | .97071 | .79863 | .60121 | .55208 | .79261 |
   | **n4 p2⊗p2** | .59962 | .99184 | .74338 | **.63750** | **.59649** | .85010 (fails) |

   Thus the entropy/collision gap would follow from **any** upper bound on
   `E_q[a²]` sharp enough to make `B_PZ` (or `B_LP`) `<=m_n^{1/16}`. This is a
   genuinely second-moment sufficient lemma, beyond atom-cap/support
   relaxations and beyond the first-moment `q_x<=1-Lambda`.
3. **Exact threshold for the second-moment lemma.** Define `E2_max` (or
   `E2_PZ_threshold`) by the equation `B_LP(n,E,E2_max)=m_n^{1/16}` (or
   `B_PZ=...`). At S62 the required upper bounds are
   `E2<=1.32976` (two-moment LP; actual `1.05611`, trivial `nE=1.51413`) or
   `E2<=1.28029` (PZ; actual `1.05611`, trivial fails); at S65
   `E2<=1.43450` (LP) vs trivial `1.57679`; at p* `E2<=.76761` vs trivial
   `1.16658`; at p2⊗p2 `E2<=1.45836` vs trivial `2.39847`. At the hyperplane,
   H deformation, n=1 p1, n=2 p2, n2 S20 and p1⊗p2 the **trivial** bound
   `E[a²]<=nE[a]` already yields `B_LP<=threshold`; no second-moment
   improvement is needed there (at hyperplane `a∈{0,3}` so `E2=nE` is exact).
   At S62 the required reduction of the trivial `E2` bound is
   `(1.51413-1.32976)/1.51413=12.2%` (actual is 30.2% below trivial);
   S65 9.0%; p* 34.2%; p2⊗p2 39.2%.
4. **Universal variance bound is only the trivial one.** The standard
   `Var_q(a)<=n² Lambda(1-Lambda)` is equivalent to `E2<=nE` because
   `E2=E²+Var`, `E=nLambda`: `E²+n²Λ(1−Λ)=n²Λ=nE`. It uses only `a<=n`
   and therefore reproduces the mean-only bound `q_x<=1-Lambda`. To improve it
   one must prove a lower bound on
   ```
   D := nE - E2 = E_q[a(n-a)] >= 0,
   ```
   the expected number of interior-overlap messages `a∈{1,...,n-1}`. At
   hyperplane/H deformation `a∈{0,n}` so `D=0` exactly; at S62 `D=.45802`
   (required `>=.18437`), S65 `.47860` (required `>=.14229`), p* `.56859`
   (required `>=.39897`), p2⊗p2 `1.40663` (required `>=.94011`). Pure
   second-moment algebra cannot produce a positive uniform `D` because the
   hyperplane saturates `D=0`, yet still passes the threshold.
5. **Other mechanisms.** Cap+collision water-filling gives a collision
   threshold `N2_cap(m)` slightly **looser** (by .3-1.3%) than the H2 threshold
   `m^{17/16}`: actual values are below it at all candidates; e.g. hyperplane
   `N2_cap-m^{17/16}=+.000066` (`+.3%`), S62 `+.000084`, S65 `+.000081`,
   p* `+.000028`, n2 S20 `+.001041` (`+1.3%`). Outside-window crystal s=.7
   fails all these tests. Outside-support directions `r=delta_z` give only
   the coverage inequality `(Wp)_z>=m`; for a general probability `r`, the
   global feasibility quadratic is equivalent to `(Wp)·r>=m` and
   `r^T W r>=m`, i.e. KKT coverage plus the definition of the global minimum,
   with no new entropy/collision implication found. No certified-global
   counterexample to the target was found; no new exact rational violation.

---

## 1. Moment algebra and the new sufficient lemmas

Let `q` be the joint law of `(X,Y)` at a global minimizer/KKT point; `q` is
supported on `S×S`, marginals are `p`, and `a(x,y)` counts coordinates that are
C7-adjacent (not equal). Standard identities at KKT/equilibrium:
`E_q[a]=n Lambda`, `I_q=L_n-n Lambda ln(1/s)`, `q_x=Pr_q[a=0]=||p||²/m`.
The following are exact for any distribution of `a in {0,...,n}`:

- **Mean-only:** `a <= n 1_{a>=1}` ⇒ `Pr[a>=1] >= E/n = Lambda` ⇒
  `q_x <= 1-Lambda`.
- **Second moment (PZ):** `E[a] = E[a 1_{a>=1}] <= sqrt(E[a²] Pr[a>=1])` ⇒
  `q_x <= 1 - E²/E2 =: B_PZ`.
- **Two-moment LP:** maximize `q_0` subject to `q_a>=0`, `sum q_a=1`,
  `sum a q_a=E`, `sum a² q_a=E2`; optimum `B_LP(n,E,E2)` is tighter than
  `B_PZ` (computed with HiGHS in `second_moment_bound.py`).
- **Deficit form:** `D:=nE-E2=E_q[a(n-a)]>=0`; `D=0` iff `a in {0,n}` a.s.
  For fixed `E`, `B_LP` increases with `E2` (decreases with `D`), so any lower
  bound `D>=D_min(n,E,m)` that keeps `B_LP<=m^{1/16}` proves the collision
  target. Thresholds `E2_max`/`D_min` are in
  `outputs/second_moment_thresholds.json`.
- **Variance identity (fixed p):** `Var_q(a) = s d/ds E_q[a]`
  since `D_s=s d/ds` gives `D_s ln m=E[a]` and
  `Var=D_s E[a]=D_s² ln m`. Also `Var=(nE-E2? no)`: `E2-E²=nE-D-E²=E(n-E)-D`.
  In particular `Var<=n²Λ(1−Λ)` is exactly `D>=0`.

**Sufficient second-moment lemma (unproved).** For all window global
minimizers, prove
```
E_q[a²] <= E2_max(n,Lambda,m)  := max{E2 : B_LP(n,E,E2) <= m_n^{1/16}}
```
or the simpler PZ version
`E_q[a²] <= E^2/(1-m_n^{1/16})`. Then `q_x<=m_n^{1/16}`, hence H2 target and
`H>=17/16L`, hence TRMI(1/16) and the conditional Phase-7
`Theta<=3.3141480544`. Equivalently prove a lower bound
`D=E_q[a(n-a)] >= nE-E2_max`. No such bound is proved; at hyperplane/H
deformation `D=0` is allowed (and passes because `B_LP=.74525 < .79863`).

---

## 2. Computed evidence

Artifacts: `outputs/second_moment_bound.json`,
`outputs/second_moment_thresholds.json`, `outputs/cap_collision_thresholds.json`;
scripts `second_moment_bound.py`, `second_moment_thresholds.py`,
`cap_collision_thresholds.py`.

- All known candidates: `E2` actual is within feasible range and
  `B_PZ<=threshold`, `B_LP<=threshold`; margins:
  hyperplane `BPZ-thr=-.05338`; S62 `-.04223` (LP margin `-.04561`);
  S65 `-.05264`; p* `-.05338`; n2 S20 `-.08357`; p1 `-.16190`;
  p2 `-.13219`; p1⊗p2 `-.19742`; p2⊗p2 `-.10588`.
- Trivial `E2<=nE` yields `B_LP<=threshold` for hyperplane, H deformation,
  p1, p2, n2 S20, p1⊗p2; it fails mean/trivial at S62, S65, p*, p2⊗p2
  (matches `1-Lambda>threshold`).
- `E2_PZ_threshold` (PZ) and `E2_max_LP` (two-moment LP) table is in the JSON;
  actual `E2` is significantly below both thresholds at the four points needing
  improvement.
- `cap_collision_thresholds.json`: water-filling `minH(m,N2)` reaches
  `17/16 L` at `N2=N2_cap(m)`, which is `1.0030-1.0037x m^{17/16}` (n3 points)
  and `1.0129x` (n2 S20). The H2 norm bound is therefore already very close to
  optimal for the cap+collision relaxation; proving either `N2<=m^{17/16}` or
  the slightly weaker `N2<=N2_cap(m)` suffices.
- Outside-window s=.7 crystal: the target/PZ/LP and collision tests fail; e.g.
  `N2=.087907 >m^{17/16}=.083197`, `q_x=.912832>m^{1/16}=.863927`, and
  water-filling target fails. Window/global structure remains essential.

---

## 3. Other attempted mechanisms (negative/partial)

- **Higher-order copositivity / outside directions.** At a global minimizer,
  for any probability `r` and `t in [0,1]`, `p_t=(1-t)p+t r` is feasible and
  `Q(t)=p_t^T W p_t-m=2t((Wp)·r-m)+t^2(r^T W r+m-2(Wp)·r)>=0`. For all
  `t in [0,1]` this is equivalent to the two endpoint conditions
  `(Wp)·r>=m` (KKT coverage) and `r^T W r>=m` (definition of global minimum);
  no extra upper bound or new entropy/collision consequence followed. In
  particular applying it to `r=delta_z` gives only the coverage bound
  `(Wp)_z>=m`, not an upper bound on `(Wp)_z`.
- **Atom cap/support:** `p_x<=m` gives `||p||²<=m`; support `>=1/m` does not
  improve the cap extremum. Cap+collision water-filling is slightly weaker
  than H2 threshold and still needs a collision bound.
- **Entropy-vs-collision:** `H>=H2=L+ln(1/q_x)` is the exact bridge; water-filling
  `minH(m,N2)` at `N2=m^{17/16}` exceeds the target by only `.00228` at the
  hyperplane, confirming a collision bound near threshold is tight.
- **Vertex/entropy concavity on `u1` face:** min entropy at a vertex; nonlinear
  vertex p2 (support21) and hyperplane H (support49) show simple rank count
  `T<=5^n` does not force `T>=7^{2n/3}`. No proof of support/H2 floor.
- **Search:** no certified-global violation of `H>=17/16L` or H2 floor found at
  n=2/3/4; all known window candidates pass; no new exact rational violation.

---

## 4. Missing lemma / status

**Unproved:** entropy-gap `H(p)>=17/16 L_n` for all window global minimizers;
stronger collision/H2 floor `q_x<=m_n^{1/16}` ⇔ `||p||²<=m_n^{17/16}`;
second-moment lemma `E_q[a²]<=E2_max(n,Lambda,m)` (or PZ version); cap+collision
threshold `||p||²<=N2_cap(m)`. Any positive linear gap `H>=L_n+c n`,
`c>0`, would give `TRMI(c/lnθ)` and a strict conditional `Theta` bound;
`c=lnθ/16=.07495387` suffices for TRMI(1/16) and conditional
`Theta<=3.3141480544`. No finite-only unconditional Theta claim; EOH out of
scope.

---

## 5. Reproduction

From `runs/phase9/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-9 scripts:
- `second_moment_bound.py` -> `outputs/second_moment_bound.json`
- `second_moment_thresholds.py` -> `outputs/second_moment_thresholds.json`
- `cap_collision_thresholds.py` -> `outputs/cap_collision_thresholds.json`
Copied Phase-0..8 scripts/outputs remain in this directory; no pycache,
network, installs, or git; writes only this member directory.

---

## 6. Handoff to lead

- **Positive Phase-9:** new second-moment/Paley–Zygmund reduction
  `q_x<=1-E²/E2` (and tighter two-moment LP) passes all known window candidates
  using actual `E2`; clean threshold lemma `E2<=E2_max` / deficit
  `D=E[a(n-a)]>=D_min`; mean-only `q_x<=1-Lambda` fails at S62/S65/p*/p2⊗p2;
  cap+collision collision threshold `N2_cap(m)` slightly looser than H2 target;
  outside-direction quadratic reduces to coverage/global-minimum definition
  (no new inequality).
- **Negative:** universal `Var<=n²Lambda(1-Lambda)` is only trivial `E2<=nE`;
  no universal lower bound on `D=E[a(n-a)]`; no proof of second-moment lemma,
  H2/collision floor, or any positive linear entropy gap; no counterexample.
- **Ledger suggestion:** second-moment lemma is the cleanest new sufficient
  sublemma: prove `q_x<=1-E²/E2` is below `m^{1/16}` via an upper bound on
  `E[a²]`/lower bound on `E[a(n-a)]`; all data support it; TRMI(1/16) and
  conditional Theta bound remain conditional on it.
