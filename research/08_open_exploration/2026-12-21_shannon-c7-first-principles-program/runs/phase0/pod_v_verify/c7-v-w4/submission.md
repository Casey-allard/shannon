# c7-v-w4 — independent adversarial audit of Pod L and Pod E

**Auditor:** `c7-pod-v/c7-v-w4` · **tree** `tree-6be26c8968d658d3` · **shared task** `task-51`
**Window:** 2026-12-21 12:36–12:55 EST (pinned interpreter, CPU only, no git/installs/pycache).
**Write scope:** only `runs/phase0/pod_v_verify/c7-v-w4/`.
**Machine-readable companion:** [`submission.json`](submission.json) (21 audited candidates, per-claim verdicts, exact checks, prior-art notes).

At audit start both target dirs were empty (Pod E only had a member skeleton);
content was read repeatedly while it appeared. Pod L root `OBJECT.md`,
`CALIBRATION.md`, `BLOCKER.md`, lead/worker READMEs/submissions, and worker
outputs were audited; Pod E had `POD_BRIEF.md`, `members/c7-pod-e/README.md` +
`submission.json`, worker `w4`/`w5` READMEs and outputs; `w1` README appeared at ~12:55
(status candidate, TRMI(1/8), one missing all-n lemma, no Theta bound) and was
checked; `w2` was scripts only, no report at audit time). **No Pod E root `OBJECT/CALIBRATION/LEDGER` existed
at audit time**; Pod E verdicts therefore cover the lead-member deliverables
and worker results that were present.

## 0. Bottom line

**No candidate in either pod proves `Theta(C7)=theta` or `Theta(C7)<theta`.**
The corridor is unchanged: `3.2588407547461085 < Theta(C7) <= 3.3176672073940954`
(`theta(C7)=3.31766720739409539273320829807238137146…`).

- **Pod L** delivers an honest conditional reformulation (versioned block
  products), valid elementary fragments (block separation/weight formula,
  renormalization monotonicity, row-multiplicity ceiling, Perron obstruction to
  finite-state integer linear towers), exact calibrations, and an explicit
  open lemma `L*`. It contains **fixable errata** (theta-body normalization,
  a false `floor(theta^d) <= theta^d-1` inequality, exponent thresholds in the
  Fourier-defect corollaries, an out-of-range deficit number) and **one real
  false transfer law** (non-induced subgraph direction; plus a false
  homomorphism-monotonicity sentence for `f`).
- **Pod E** delivers exact calibration (all constants independently reproduced),
  a valid superadditive/concave reformulation of the mixed-LM family, and
  conditional/finite-level entropy-floor candidates (`TRMI`, `EOH`), plus a
  convex-corner obstruction screen. **No strict all-n upper bound is proved.**
  The mixed-LM envelope is only a conditional affine reformulation (no strict
  gap lever), and its discrete-convexity hypothesis is unproved (finite
  `d=2,3,4` numerics only).

## 1. Independent reproductions (all pass)

| check | independent result | artifact |
|---|---|---|
| `theta(C7)` closed form + cubic `x^3+7x^2-49x+49` + 3 real roots + `floor(theta^d)`, d≤10 | PASS; `3.317667207394095392733208298072…`; floors `3,11,36,121,401,1333,4424,14677,48696,161557` | `outputs/verify_pod_e_constants.out` |
| `m_1(3/5)=31/101` over all 127 supports (Fraction KKT) | PASS; unique global min; support `{0,1,2,3,5}`; `p=(25,10,10,25,0,31,0)/101`; 15 stationary supports total | `outputs/verify_pod_e_constants.out` |
| exact `alpha` by independent HiGHS MILP: C5=2, C5²=5, C5³=10, C7=3, C7²=10, G27=6 | PASS (`C5^4=25` by product witness + `theta(C5)^4=25`, not MILP) | `outputs/check_calibration.out`, `outputs/check_entropy_laws_selftest.out` |
| `theta(C7)`, `theta(C5)=sqrt5`, `theta(G27)=9` by CLARABEL SDP | PASS within 3e-10 | `outputs/check_entropy_laws_selftest.out` |
| C7² 10-word witnesses (Pod L lead, Pod L w4, Pod E w5) | PASS 0 conflicts, 45 pairs; rate `3.16227766<theta` | `outputs/check_witness_podl_c7_2*.out` |
| C7³ 33-word witness (Pod L w4 / external bundle) | PASS 0 conflicts, 528 pairs; rate `3.20753433<theta`; upper ≤33 cited (read-only Lean `ShannonC7/AlphaC7Cube.lean:5679`) | `outputs/witness_podl_c7_3.out` |
| Pod L w5 105-word union-of-cosets code in C7^4 | PASS 0 conflicts; rate `3.201085873` | `outputs/witness_podl_c7_4_105.out` |
| Pod L w5 362-word code in C7^5 (Appendix-A phases) | PASS 0 conflicts; rate `3.248940172<367^{1/5}` | `outputs/witness_podl_c7_5_362.out` |
| Pod L w2: `D_7(2)=5` witness `[1,7,9,11,22]`; bitset DFS finds no 6-set containing basis; 343-word kernel of `[[1,0,2,4,1],[0,1,1,1,3]]` | PASS: 5-set dissociated; no 6-set (861 nodes); kernel 343 words, 0 box hits, 58,653 pairs 0 conflicts; `7^{3/5}=3.21409585` | `outputs/verify_linear_n5.out`, `outputs/dissoc_m2_n6.out` |
| weighted C5 `q=(359,19,8,8,348)`: `alpha_w=367`, `alpha_w^2=134753`, `sum q=742`, best affine pair weight 250474 | PASS | `outputs/verify_pod_e_constants.out` |
| Pod L w1 switch prices `lambda_k=(R_k-Q_k)/(J_k-367^k)` | PASS exact: `18.874600933, 15.878019254, 13.653242003, 11.988526214, 10.784139859, 9.878355681, 9.145763892` (k=3..9) | `outputs/` (see L-09/L-10 in JSON) |

`theta(C7) = 3.317667207394095392733208298072381371461931021996677379180551322…`
(90 digits). `G27 = SRG(27,10,1,5)` has `alpha(G27)=6` (confirmed; the prompt's
"7" was a typo), `theta(G27)=9`, `Theta(G27)<=7`.

## 2. Verdict table

Verdicts: **VF** = valid/proved fragment, **C** = conditional, **R** = refuted
(sub-claim), **U** = unsupported/overclaim, **open**. Full text in `submission.json`.

| id | pod | object / claim | verdict |
|---|---|---|---|
| L-01 | L | block separation & weight formula (Lemma 1.3) | VF |
| L-02 | L | renormalization monotonicity `R_{mN}(B)<=R_m(A)` (Lemma 2.1) | VF (stated `lim= =R_{m0}` equality unjustified) |
| L-03 | L | row-multiplicity ceiling + layout numbers (Lemma 2.2) | VF (actual mixed-token check open) |
| L-04 | L | non-Perron obstruction + irrationality/floors | VF; **erratum** `floor(theta^d)<=theta^d-1` false |
| L-05 | L | Definition 1.5 weighted-theta screen | **U as written** (missing `0<=x<=1`; cone unbounded) |
| L-06 | L | Lemma L* theta-tight block system | **open**; "equivalently sequence m_k" quantifier error |
| L-07 | L | exact calibration (theta, floors, small alpha) | VF; minor numeric typos |
| L-08 | L | constraints P1–P13 (BLOCKER) | VF (`K2->C5` not a hom-monotonicity refuter) |
| L-09 | L | w1 row budget / ordinary algebra / ceilings | VF; **C** for the actual layout |
| L-10 | L | w2 dissociated/linear codes | VF; **prior-art duplicate**; no Θ gain |
| L-11 | L | w3 exact theta dual + defect identity; equality corollaries | VF for identities; **U** for (a),(c) thresholds |
| L-12 | L | w5 transfer laws / quotient / averaging / 362 | **R** for non-induced subgraph law; VF otherwise; minor overclaim |
| L-13 | L | w4 calibration lab | VF |
| E-01 | E | lead constants / calibration | VF |
| E-02 | E | mixed-LM supermultiplicativity/concavity envelope | VF; ray-limit needs monotonicity; **no strict bound** |
| E-03 | E | conditional affineness under discrete convexity | **C** (finite d≤4 only; no strict gap) |
| E-04 | E | C1/SP/G2 exact minimizer data + scaling diagnostic | VF finite data; all-n SP/G2 **open** |
| E-05 | E | w1 TRMI(beta): `Delta_n >= beta I_q/n` on `[u1,3/5]` | **C/unproved** (n=1 interval + finite n=2,3 only) |
| E-06 | E | w4 EOH: `Delta_n >= c Lambda_n^{1/2}`, c=9/20 | **C/unproved**; fails at non-global KKT (S62/S65) |
| E-07 | E | w5 Vrana convex-corner obstructions | VF for tested families; **R** for "f hom-monotone" |
| E-08 | E | weighted-C5 landscape (lead §4) | **C/unverified**; no strict `C<lambda` proved |

## 3. Pod L — what is valid, what must be fixed

### Valid fragments (proofs checked)
- **Lemma 1.3** (separation + weight formula) is correct; it is precisely the
  row-dep preprint Lemma 2.1/eq.(2) in block-system language.
- **Lemma 2.1** monotonicity `R_{mN}(B)<=R_m(A)` is correct: expand a `B`-row
  code into concatenated `A`-rows; independence follows from outer and inner
  independence; weights multiply. Consequence: iterating union-of-products
  re-encodings cannot increase rate. **But** the text's additional equality
  `lim_k R^(k)=R_{m0}(A0)` is not proved (only `<= R_{m0}`).
- **Lemma 2.2 row budget**: `|C|<=N rho_0^L`, rate `<=rho_0 N^{1/(mN)}`. Verified
  numbers: `22001^{1/700}=1.014386566`; `rho_side=3.258588288 -> 3.305468185<theta`;
  `(theta/rho_side)^700=289954.28` (13.18×22001); with `367^{1/5}`, ceiling
  `3.304735472<theta`, threshold `338629.7`.
- **Perron obstruction (Prop 3.3)**: `p(x)=x^3+7x^2-49x+49` irreducible with a
  real root in `(-12,-11)` (modulus `>11>theta`), so `theta` is not a Perron
  number, hence not the spectral radius of a nonnegative integer/rational
  matrix. This rules out finite-state *linear integer transfer* towers only
  (growing-state/nonlinear towers are not excluded — the text says so).
- **Irrationality (Lemma 3.4)** is correct (`theta^d` has a conjugate of larger
  modulus, so cannot be rational). Exact floors d≤10 reproduced.
- **w3 Theorem 2.1** explicit dual `M_n=theta^n I-J+Y_n`, eigenvalues
  `prod_i w(a_i)-7^n delta_{a,0}` with `w=(7,alpha,beta,0)`,
  `alpha=theta+(7-theta)cos(2pi/7)=5.613564…`,
  `beta=theta+(7-theta)cos(4pi/7)=2.498271…`, kernel
  `{0}∪{a:some |a_i|=3}` (dim `7^n-5^n+1`), min positive `beta^n`, max on
  `B_0\{0}` `7^{n-1}alpha`; and the **defect identity**
  `(1/7^n) sum_{a in B_0\{0}} muhat_n(a)|hat 1_S(a)|^2 = |S|(theta^n-|S|)`
  with bounds `(theta/alpha)(theta/7)^{n-1} delta_n <= phi_n <= (theta/beta)^n delta_n`
  were all independently re-derived. (This is prior-record theta-dual structure.)

### Errata / overclaims to fix before citing
1. **Def 1.5 weighted-theta screen** (`OBJECT.md`): `TH(H)={x>=0: exists M>=0,
   M_aa=x_a, M_ab=0 on E(H)}` is a **cone** without `0<=x_a<=1`; then
   `theta_w=max sum w_a x_a = +infinity`, so `R_m(A)<=theta_w^{1/m}` is vacuous.
   Repair: add `x in [0,1]^s` (standard theta body); then the weighted-theta
   bound is valid. No positive proof relies on it.
2. **Lemma 3.4**: "`alpha_d <= floor(theta^d) <= theta^d - 1`" is false (d=1:
   `3 > 2.317…`). Correct: `alpha_d <= floor(theta^d) < theta^d`.
3. **Lemma L\* quantifiers**: `sup_{m,A} R_m(A)=Theta(C7)` is true, and the
   "sequence at widths `m_k` with `R_{m_k}->theta`" form is *literally
   equivalent to `Theta(C7)=theta`* (tautological), whereas existence of a
   **fixed** `m,A` with `R_m(A)=theta` is strictly stronger and not implied by
   `Theta=theta`. They are not "equivalent".
4. **w3 equality corollaries (a),(c)**: from `Theta=theta` one gets only
   `delta_n=1-|S_n|/theta^n ->0`, which does **not** imply
   `(theta/beta)^n delta_n ->0` (`theta/beta=1.328>1`); to force `delta_n->0`
   from `phi_n->0` one needs `phi_n=o((theta/7)^n)` (`theta/7=0.47395`), not
   `o((theta/alpha)^n)` (`theta/alpha=0.59099`). A uniform lower bound decaying
   like `(theta/alpha)^n` in (c) is likewise insufficient; the threshold is
   `(theta/beta)^n`. The exact identities/bounds themselves are fine.
5. **Numeric typos**: d=10 deficit is `161557-134753=26804` (not 26794);
   the rational bracket in `CALIBRATION.md` renders as `...0953744..0953745`
   instead of `...095392733208298072..073`. The a/b inside/outside mismatch in
   OBJECT §1 was already fixed in the 12:53 revision.
6. **BLOCKER hom-monotonicity example**: only `C5->C3` refutes
   `G->H => Theta(G)<=Theta(H)`; `K2->C5` is consistent (`Theta(K2)=1<sqrt5`).

### w5 — one real error
`members/c7-l-w5/README.md` §1 law 1: "**Subgraph (not necessarily induced):**
`H subset G => H^{box m} subset G^{box m}`, so `alpha(H^{box m}) <= alpha(G^{box m})`
and `Theta(H) <= Theta(G)`" is **false**. A non-induced subgraph has fewer
edges, hence independent sets can be larger. Exact counterexample: the edgeless
graph on 2 vertices is a non-induced subgraph of `K2`, with `alpha=2>1=alpha(K2)`
and `Theta=2>1`. The direction is true for **induced** subgraphs. Similarly the
sentence "`f` is monotone decreasing under graph homomorphisms" is false:
`K2->C5` is a homomorphism with `f(K2)=1<sqrt5=f(C5)` for the Lovász corner
(and `Theta(K2)=1<Theta(C5)`). The quotient/surjective-homomorphism transfer
(law 2) and strong-product law 3 are valid; the 105- and 362-word codes pass
exact zero-conflict checks; the phase-averaged rounding formula is valid
(`p_i(t)` derivation and averaging; table maximum `3.225373<3.25884`) but weak.
"Maximum translation-invariant code in C7^4 is 105" should read *over nontrivial
subgroups `H` with `H∩B={0}`* (the trivial `H={0}` allows any 108-code).
The 362-at-d5 sharpness for prescribed phases is quoted/computed by w5; the
all-phases Appendix-A theorem is external.

### w2 prior-art duplication (important)
`members/c7-l-w2/README.md` rediscovers, without citing it, the entire
2026-12-16 Step-19 **linear thread** (`research/06_socratic_steps/socratic_step19_blackboard/blackboard/L1_linear_state.md`;
`memory/WORKING_STATE_HISTORY.md` lines 290–295): edge-free linear codes =
±1-weighted zero-sum-free/dissociated columns; `L_n = n - min{m:D_7(m)>=n}`;
`D_±(Z7^r) = floor(5r/2)+1` exact for `r=1,2,3,4,6,8` (Davenport constant; max
dissociated size = `D_±-1`); Lovász upper `D_±/r <= 1/(1-log_7 theta)=2.60619`;
Conjecture L; first open `[13,8]_7`; `Theta_lin=7^{3/5}=3.2141`. w2's values
`D_7(m)=2,5,7,10,15,20` for m=1,2,3,4,6,8 are consistent with that prior record.
**Numbers:** reaching `theta` needs dissociated density
`delta >= 1/(1-log_7 theta) = 2.606193906097782…`; the proved construction
gives `2.5` (exact value for m=1,2,3,4,6,8), gap `0.10619`; counting gives only
`2.807`; theta gives the cap `2.60619`. (`2.60655` in the lead's relay is a
slip; use `2.606193906`.) Outcome: valid proved fragment, prior-art duplicate,
rate `7^{3/5}=3.21409585<3.25884`, **no** Θ improvement.

### Pod L w1 finite-check caveat
w1's row-budget ceilings are correct arithmetic, and its ordinary-tuple DP
(`MV[k]` componentwise max, `k<=35`) gives a valid upper bound `3.261377` for
ordinary tuples (the scalar recursion `c->c^2+4/45` diverges in `c` but
`log c_t/2^t` converges, so the `3.29235` bound is valid though loose). But
the **actual** published-layout top-level tokens include non-ordinary mixed
tokens; w1 explicitly says the finite mixed-token block-rate verification
against `rho_theta=3.2706142977` needs absent ancillary node/representation
tables. So the strict ceiling for the actual 700-code layout is **conditional**
on that finite check. No positive all-n rate result.

## 4. Pod E — what is valid, what stays open

### Valid
- **Calibration**: all constants above independently reproduced; `m_1(3/5)=31/101`
  exact; weighted `alpha_w=367`, `alpha_w^2=134753`; `G27` SRG identities,
  `alpha=6`, `theta=9`, Haemers rank 7. (SDP/weighted theta values are
  numerical with residuals, not exact certificates.)
- **Mixed-LM superadditivity/concavity (E-02)**: `Psi_{d,k}=1/min p^T M_{d,k}p`;
  product distributions give `Psi_{d1+d2,k1+k2} >= Psi_{d1,k1}Psi_{d2,k2}`.
  Hence Fekete along rational rays, `f(theta)=log Theta_mix(theta)` concave,
  `f(0)=log theta`, `f(1)=log Theta`, and the tensor floor
  `Psi_{d,k}>=theta^{d-k} alpha_k` gives
  `f(theta) >= (1-theta)log theta + theta log Theta`. **No strict upper bound
  on Theta is produced.** The step `lim_{k/d->theta}=sup_d` along the exact ray
  needs monotonicity of `k->Psi_{d,k}` (or a definition along the ray).
- **C1/SP/G2 exact data**: n=1 exact KKT/minimum and features, n=3 exact `p*`
  (support 87, `m*=2218112/77998197`, `C1(p*)=0.3959177196`, `Delta=0.1627902029`,
  `H=4.0483999361`, `qx=0.7056065226`, `Iq=3.3613891099`) match prior exact
  record and independent algebra; n=2 data read from w4 exact JSON. Identity
  `Delta_n=(H-H_2)/n+log(1/q_x)/n>=0` valid; `Delta/Iq=0.311,0.0818,0.0484`
  consistent. All-n interval floor SP, global-minimizer C1≥0, and G2 remain
  **open**; the constant-β two-replica incompatibility is a heuristic scaling
  diagnostic, not a theorem.

### Conditional / open candidates
- **E-03 discrete convexity → affineness**: logic is valid (convex sequence lies
  below endpoint chord). Numerics only `d=2,3,4` from prior record (`d=2` slopes
  verified: `ln(Psi_{2,1}/Psi_{2,0})=-0.053435`, `ln(Psi_{2,2}/Psi_{2,1})=-0.042503`;
  `d=3` endpoints consistent with `Psi_{3,2}=30+theta`, `Psi_{3,3}=33`). No
  all-`d` proof. Even granted, it only gives
  `Theta_mix(theta)=theta^{1-theta}Theta(C7)^theta` — an equivalent
  reformulation with **no strict-gap lever**; do not quote as progress on `<theta`.
- **E-05 w1 TRMI**: `Delta_n(s)>=beta I_q(X;Y)/n` on `[u1,3/5]`, β=1/8, 1/7.
  n=1 interval certificate and finite n=2,3 point checks only. At n=3,
  `Delta/(I_q/n)=0.14529`, only `0.00243` above β=1/7, and the ratio decreases
  with n; all-n remains unproved. Treat as laboratory inequality.
- **E-06 w4 EOH**: `Delta_n(s)>=c Lambda_n(s)^{1/2}`, c=9/20, on `[0.56,0.6]`.
  Finite checked points pass with min ratio `0.45216` at n=3 `p*`, s=3/5 (razor
  thin). **Counterexamples at non-global local KKT points S62/S65** (ratios
  `0.34054`, `0.35836 < 0.45`; energies above global min) show EOH_c=0.45 is
  false for all KKT points; it can only be a global-minimizer statement.
  Conditional integral floor `0.0003277` and conditional `Theta<3.31658` hold
  only if EOH is proved for all n on the interval. Unproved.
- **E-08 weighted C5**: `C(C5,U)=lambda(C5,U)=log sqrt5` and constants verified;
  the identity `lambda(C5,P)+lambda(C5,sigma_*P)=H(P)`, the non-uniform
  `F_{H_f}` claims, and any strict `C(C5,P)<lambda(C5,P)` had **no completed
  proof/output from w2 at audit time** and remain unverified/open. The recorded
  reduction direction is right, but no strict gap is established.

### Convex-corner screen (w5)
Radius lemma `f_C(G)=max_P exp H_C(P)=1/m(C)`, `m(C)=max{a in C}min_v a_v`,
derived by Sion minimax + Aut-averaging is valid. Table checks: `TH(C7)` gives
`f=7/theta=2.109916<alpha(C7)=3`; `C_theta=TH(C7bar)` gives `f=theta`;
`VP` gives `7/3`; `QSTAB/FRAC` give `2`; `VP(Gbar)=chi_bar_f` gives 5/2,7/2,9.
The obstructions for `VP(C7)⊆C⊆TH(C7)` and restrictions of `C_theta`, and the
four parametric families F1–F4, are valid conditional on the stated corner
definitions (numeric SDP inputs). They do **not** rule out arbitrary new
functors. The claim "`f` is monotone decreasing under graph homomorphisms" is
**false** (`K2->C5`); the W32.3 window is a recorded prior fact but this
derivation is not valid. No strict-gap candidate appears in these families.

## 5. Prior-art map (what is not new)
- VBP / row-dependent substitution / side-code tables / circular rounding:
  external Abdul-Hadi preprint (`scratch/rowdep.txt`); w1/w5 re-derive it.
- Linear/dissociated codes: 2026-12-16 Step-19 linear thread (see above).
- Theta dual kernel `dim=7^n-5^n+1`, `theta` multiplicative and `DNN` dual
  `theta^d`-tight, `m_n(u1)=theta^{-n}`: prior record (`WORKING_STATE.md`,
  u1-face / DNN reports).
- C1/SP/G2 data, `p*`, `m_1(3/5)`, weighted C5 `P*`, mixed-LM `Psi_{d,k}`,
  Vrana convex-corner framework and FRAC/QSTAB traps: prior campaigns
  (`2026-12-18_*`, cycle20/21, Step-21 S4).
- New (to this audit) elementary fragments: row-budget ceiling; Pod L w5
  phase-averaged rounding bound (weak); Perron obstruction to finite-state
  nonnegative-integer linear transfer towers; Pod E mixed-LM superadditive
  envelope (reformulation only).

## 6. Reproduce
All scripts use the pinned interpreter with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
From this directory:
```
python3 -B scripts/verify_pod_e_constants.py      # theta, m1(3/5), weighted C5
python3 -B scripts/verify_linear_n5.py            # D_7(2), 343-word code, D_7 bounds
python3 -B -W error scripts/check_calibration.py  # (slow C7^3 MILP; see outputs)
python3 -B -W error scripts/check_witness.py outputs/witness_podl_c7_3.json
python3 -B -W error scripts/dissoc_fast.py 2 6
```
Artifacts: `scripts/AUDIT_RUBRIC.md`, `scripts/auditlib.py`,
`scripts/check_witness.py`, `scripts/check_entropy_laws.py`, `scripts/check_dissociated.py`,
`scripts/dissoc_fast.py`, `scripts/verify_pod_e_constants.py`,
`scripts/verify_linear_n5.py`, `scripts/build_submission.py`, `outputs/*.out`.
