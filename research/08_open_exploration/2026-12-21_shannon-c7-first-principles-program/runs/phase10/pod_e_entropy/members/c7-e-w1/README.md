# c7-e-w1 — Phase 10: derivative/moment and shape analysis of `m_n(s)` for the entropy gap

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 10 (`task-96`) |
| Target | New analytic mechanisms for the PZ second-moment condition `E_q[a²]≤E2max` or entropy gap `H≥L_n+c n`: derivative/moment bounds from `m_n(s)=Σ c_a s^a`, log-convexity/shape, LSI/SDPI |
| Status | **UNPROVED**; structural negative found: `log m_n(s)` is numerically **concave** in `t=ln s` on the window (opposite of fixed-p log-convexity), so the brief's envelope second-derivative formula for `E[a²]` is invalid; no new E2 upper bound or positive entropy gap proved |
| Corridor | unchanged unconditional `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; **no unconditional finite-only Theta claim** |

Prior reports: [README_phase9.md](README_phase9.md),
[README_phase8.md](README_phase8.md), [README_phase7.md](README_phase7.md),
[README_phase6.md](README_phase6.md), [README_phase5.md](README_phase5.md),
[README_phase4.md](README_phase4.md), [README_phase2.md](README_phase2.md),
[README_phase1.md](README_phase1.md), [README_phase0.md](README_phase0.md).
Natural logs. `W_s=I+sA(C7)`, `m_n(s)=min_p p^T W_s^{tensor n}p`,
`a=#{adjacent coords}∈{0,...,n}`, `E=E_q[a]=n Lambda`, `E2=E_q[a²]`,
`Var=E2−E²`, `D=nE−E2=E_q[a(n−a)]`, `L_n=−ln m_n`,
`n Delta_n=H−L_n`, `I_q=L_n−n Lambda ln(1/s)≤L_n`, `H≥H2=−ln||p||²`,
`H2=L_n+ln(1/q_x)`, `q_x=||p||²/m_n`.
`u1=1/(2cos(pi/7))=.5549581320873712`, `vartheta=3.3176672073940954`.

---

## 0. Outcome in one screen

1. **Derivative identities: fixed `p` vs envelope `m_n`.**
   For a **fixed** distribution `p`, `g_p(s)=p^T W_s^{tensor n}p=Σ_{a=0}^n c_a(p)s^a`
   with `c_a(p)≥0` (energy of overlap classes). With `D_t=s d/ds`, `t=ln s`:
   ```
   E_p[a] = D_t ln g_p,
   Var_p(a)=D_t² ln g_p >=0,
   E_p[a²] = E_p + s² g_p''/g_p = E_p²+Var_p(a).
   ```
   These are **proved** and numerically verified at S62 (`E=.5047094268`,
   `E2=1.056109804`, finite-difference `1.056109808`, `Var=.801378198`).
   But `m_n(s)=min_p g_p(s)` is an infimum over `p(s)`, **not** a fixed
   polynomial `Σ c_a s^a`. Only the first envelope derivative survives:
   `D_t ln m_n(s)=E_q[a]` at differentiability points (Danskin). The second
   derivative contains the response `p'(s)` and is **not** `E2−E²`.
2. **New structural observation: `log m_n` is numerically CONCAVE in `t=ln s`
   on `[u1,3/5]`, not convex.** First differences of `ln m_n` vs `ln s` are
   decreasing on every tested branch; estimated `D_t² ln m_n` is strictly
   negative everywhere:
   - n=1 exact formula `m1(s)=(1+s−s²)/(5−s−s²)` (dense 1001 points):
     `D_t² ln m1 in [-.07508,-.03325]`, all negative;
   - n=2 candidates at s=.56,.58,.60,.625,.65,.70,.80:
     `−1.602,−.788,−1.007,−.738,−1.749,−.390,−.024`;
   - n=3 candidates at s=.58,.60,.62,.625: `−3.003,−1.725,−2.662,−.891`;
   - n=3 p* branch s=.6025...6175: `−1.702,−1.761,−1.821,−1.884,−1.948,
     −2.015,−3.886`.
   At `p*` (s=.6), `Var_p(a)=.446779>0` (so fixed-p log energy is convex), while
   the envelope branch has `D_t² ln m_n≈−1.725`. Thus coefficient positivity of
   fixed-p energies cannot bound the curvature of `m_n`; the hoped
   log-convexity route is false in the direction needed. (Even if log-concavity
   were proved, it only gives slope/E[a] ordering and lower bounds on `m_n`,
   not an upper bound on `E2`.)
3. **Moment/PZ status unchanged.** Phase-9 clean sufficient lemma remains:
   prove `E_q[a²] <= E^2/(1−m_n^{1/16})` (PZ) or the tighter two-moment LP
   `E2<=E2_max`; using actual `E2` this passes 16/16 known window rows
   (S62 `B_PZ=.75880`, `B_LP=.75543` vs threshold `.80104`; S65 `.74845/.74504`;
   p* `.74713/.71570`; n4 p2⊗p2 `.63750/.59649`; hyperplane `.74525`).
   No new upper bound on `E2` or lower bound on `D=E[a(n−a)]` follows from
   derivative/coefficient structure. Hyperplane/H deformation have `a∈{0,n}`,
   `D=0`, `E2=nE`; any universal improvement must be structure-dependent and
   vanish there, yet those points already pass threshold.
4. **LSI/SDPI/spectral gap obstruction.** At known minimizers the reversible
   kernel `K` is reducible: eigenvalue `1` multiplicity = number of
   compatibility components = 2 (n=1), 3 (n=2), 2 (p*), 3 (S62), 6 (S65).
   Hence the full-support spectral gap is 0; standard LSI/SDPI/expander
   arguments cannot apply. The smallest nonzero eigenvalue of `K_T` in the
   tested points is tiny (S62 `λ_min(K_T)=.001372`, S65 `.001120`, p*
   `.001231`); a restricted spectral-gap/LSI bound would be enormous and gives
   no positive entropy-gap constant. No modified LSI proof was obtained.
5. **No counterexample; no positive linear gap proved.** All known window
   candidates pass `H≥17/16L_n`, H2/collision targets, PZ second-moment bounds;
   outside-window n2 crystal s=.7 fails all of them. No certified-global
   violation found at n=2/3/4.

---

## 1. Exact identities and what they do/do not give

Let `c_a(p)=Σ_{x,y:x~y count=a} p_xp_y≥0`. For fixed p:
`g_p(s)=Σ_{a≥0} c_a s^a`, `D_t=s d/ds`.
```
D_t g_p = s g_p' = Σ a c_a s^a = g_p E_p[a].
D_t² g_p = Σ a² c_a s^a = g_p E_p[a²].
D_t² ln g_p = (D_t² g_p)/g_p - (D_t g_p/g_p)² = E_p[a²]-E_p[a]² = Var_p(a)>=0.
```
Equivalently `E_p[a²]=E_p[a]+s² g_p''(s)/g_p(s)`. Coefficient positivity
`c_a≥0` therefore yields only lower bounds: `Var_p≥0`, `E2≥E²`, `E2≥E`
(since `a²≥a`), and log-convexity of `g_p` in t. It gives **no upper bound**
on `E2` or positive lower bound on `D=nE−E2` beyond `D≥0` (which is exactly
`a≤n`).

For the envelope `m_n(s)=min_p g_p(s)`, at a differentiable minimizer branch:
```
D_t ln m_n = E_q[a],    q_x=Pr_q[a=0],   E[a]=nLambda.
```
But `D_t² ln m_n =?` contains `p'(s)` and the KKT/response term; it equals
`Var_p(a)` only if `p` is held fixed. The numerical values in §0 prove this is
not `E2−E²` for the moving minimizer: at p* `Var_p=.4468` while
`D_t² ln m_n≈−1.725`. Therefore differentiating `m_n` twice is not a valid
route to `E2`.

**Bounds `theta^{-n}≤m_n≤m1(s)^n`.** Both are valid (DNN lower, product upper);
`m1` is known explicitly. They bound `L_n` and slopes only if one has
curvature control (e.g. concavity), but provide no pointwise upper bound on
`E2`. At u1 equality `m_n=theta^{-n}`; at s=.6 m_n≈.0284< m1(.6)^3≈.02884.
Interpolation cannot bound second moments without a structural inequality.

---

## 2. Shape tests (artifacts)

Artifacts: `outputs/logm_shape.json`, `scripts/logm_shape.py`.
Data sources: `outputs/n1_exact.json` rational grid + exact formula dense check;
`outputs/n2_minimizers.json`; `outputs/n3_minimizers.json`;
`outputs/n3_continuation.json`.

Method: `t=ln s`, `y=ln m_n`; for consecutive data estimate
`D_t² y ≈ 2[(y_{i+1}−y_i)/h_2 − (y_i−y_{i−1})/h_1]/(h_1+h_2)`.
All estimates negative as listed in §0 (`all_second_derivative_negative=True` in
JSON for every dataset; n1 dense exact formula range `[-.07508,-.03325]`).
`slopes` (=E[a]) decrease monotonically along every branch. This is consistent
with `m_n` being a lower envelope of log-convex fixed-p energies whose
minimizing p changes; it is not a theorem (numerical observation on available
grids), and even a proof of concavity would not directly bound `E2`.

Fixed-p identity check at S62 (solve support p at s=.6): `E_features=.5047094268`,
`E_fd=.5047094287`; `E2_features=1.0561098037`, `E2_fd=1.0561098075`;
`Var=.8013781982`. At p* s=.6: features `E=.3888611069`, `Var=.4467794713`,
`E2=.5979924318`.

---

## 3. LSI / SDPI / spectral gap obstruction

Artifacts: `outputs/spectral_components.json`, `outputs/s62_s65_trmi_check.json`
(copied Phase-2 baseline). For the equilibrium Markov kernel
`K_xy=p_yW_xy/m` (reversible w.r.t. p, `K1=1` on support), the eigenvalue 1
multiplicity equals the number of connected components of the support
compatibility graph: n=1: 2, n=2: 3, p*: 2, S62: 3, S65: 6. Hence spectral
gap 0 on the full state space; standard LSI/SDPI/expander constants are
infinite/zero and cannot yield a positive uniform entropy production. On the
support components the smallest nonconstant eigenvalues are very small
(`λ_min(K_T)=.001372` S62, `.001120` S65, `.001231` p*); any restricted
spectral/LSI bound would be of order 1/gap and too weak to prove a positive
entropy gap without a sharper modified inequality. No modified LSI/SDPI proof
was obtained in this phase.

---

## 4. PZ second-moment condition (carried, still the cleanest sufficient lemma)

From Phase 9: `q_x≤1−E²/E2=:B_PZ`; two-moment LP gives tighter `B_LP`.
Sufficient target: `E2≤E2_max` where `B_LP(n,E,E2_max)=m_n^{1/16}`, or
PZ form `E2≤E²/(1−m_n^{1/16})`; equivalently deficit
`D=E_q[a(n−a)]≥D_min`. Actual values pass all known rows:
S62 `E2=1.05611` vs `E2_max=1.32976` (trivial `nE=1.51413`);
S65 `1.09819` vs `1.43450` (`1.57679`);
p* `.59799` vs `.76761` (`1.16658`);
n4 p2⊗p2 `.99184` vs `1.45836` (`2.39847`);
hyperplane H/Hdef have `E2=nE` and `D=0` but `B_PZ=.74525/.69832 <` thresholds
`.79863/.80188`. Mean-only `q_x≤1−Λ` fails at S62/S65/p*/p2⊗p2. No new E2 upper
bound was obtained from derivatives, coefficients, or LSI. This remains an
open sufficient lemma; proving it yields `q_x≤m_n^{1/16}`, hence
`H2≥17/16L_n`, `H≥17/16L_n`, TRMI(1/16), and conditional
`Theta≤3.3141480544`.

---

## 5. Missing lemma / status

**Unproved:** entropy gap `H≥(17/16)L_n`; collision/H2 floor
`q_x≤m_n^{1/16}`/`||p||²≤m_n^{17/16}`; PZ second-moment bound
`E2≤E²/(1−m_n^{1/16})` or `E2≤E2_max`; any positive linear gap
`H≥L_n+c n`, `c>0` (which would give `TRMI(c/lnθ)` and conditional
`Theta<θ`). Specific Phase-10 negative findings: `log m_n` is numerically
concave in `log s` (not convex); fixed-p `E2` derivative formula does not
apply to the envelope; coefficient positivity gives no upper E2 bound;
`K` is reducible (gap0) so standard LSI/SDPI fails. No certified-global
counterexample; no unconditional finite-only Theta claim; EOH out of scope.

---

## 6. Reproduction

From `runs/phase10/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-10 script:
- `logm_shape.py` -> `outputs/logm_shape.json`
Copied Phase-0..9 scripts/outputs remain in this directory; no pycache,
network, installs, or git; writes only this member directory.

---

## 7. Handoff to lead

- **Positive Phase-10:** exact fixed-p derivative identities verified; new
  structural evidence that `log m_n` is concave (not convex) in `log s` on all
  tested window branches, with numbers; proof that the `m_n''` formula for
  `E2` is an envelope error (response term); LSI/SDPI obstruction quantified
  (reducible K, tiny restricted gaps); PZ second-moment lemma remains the
  cleanest sufficient route and passes all known rows.
- **Negative:** no derivative/coefficient upper bound on `E2`, no positive
  linear entropy gap, no modified LSI proof, no certified counterexample.
- **Ledger suggestion:** record the log-envelope concavity / derivative error
  as an obstruction; PZ second-moment condition remains the open sufficient
  lemma; all conditional Theta bounds remain conditional.
