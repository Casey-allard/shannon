# c7-e-w5 — Phase 4: TRMI / RENYI(3/2) exact verification, K1 rational-certificate reconstruction, sharp-threshold & claim audit

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-70` (phase 4).
**Status:** `partial` — deterministic phase-4 PTC harness **14/14 PASS**.
No all-n proof of TRMI(1/8) or RENYI(3/2); no certified-global counterexample
inside `[u1,3/5]`. **New verified positive result:** w2's rational K1 `n=2`
certificate is now fully reconstructed and independently verified from
`h_orbit_rationals` + `k1_lib` (exact PSD LDL^T, all 20,825 monomial
inequalities, exact `m_K1 = 92765173/1000000000`). RENYI(3/2) ratios/threshold,
new phase-4 candidates, sharp brackets and Stage-30 certified-global points
were independently re-verified with rigorous rational interval bounds.
**EOH out of scope; no finite-only `Theta(C7)` claim.**

---

## 0. Deliverables and run command

All writes are inside `runs/phase4/pod_e_entropy/members/c7-e-w5/`.

| Path | Purpose |
| :--- | :--- |
| `scripts/ptc_core.py` | exact rational KKT/features + Fraction interval arithmetic with rational log/sqrt bounds (reuse of phase-1 core) |
| `scripts/exact_cert.py` | exact rational-point TRMI(1/8) certificates (exact `p,m,q`, outward-rounded interval `H,Hq,ln m,Iq,G`) |
| `scripts/renyi_cert.py` | rigorous RENYI(alpha) certificates: exact `c_a`, rational Taylor `exp` bounds with geometric tail, rational atanh `ln` bounds |
| `scripts/k1_verify.py` | independent reconstruction of w2's rational K1 n=2 certificate (exact `H0`, rational LDL^T, all 20,825 monomial coefficients) |
| `scripts/phase4_harness.py` | deterministic phase-4 harness: all checks, audits, thresholds, positive/negative steps |
| `outputs/ptc_phase4_report.json` / `.txt` | machine/human readable report (PASS, 14 checks) |
| `README.md`, `submission.json` | this note and machine-readable submission |

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase4_harness.py
```

Deterministic; no RNG, no network, no installs, no pycache. Observed Python
3.15.0, numpy 2.5.4, scipy 1.18.1.

Labels: **EXACT** rational/algebraic arithmetic; **RIGOROUS** exact Fraction
interval arithmetic with outward rounding + rational log/exp/sqrt bounds;
**FLOAT/LAB** numeric only; **OPEN** global optimality unproved.

Definitions: `C7` on Z7; `W_s=I+sA(C7)`, `W_s^{⊗n}(x,y)=s^{a(x,y)}` if all
coordinates equal or adjacent else 0; `m_n(s)=min_p p^T W_s^{⊗n}p`;
`q=p_xp_y W/m`; `Delta_n=(H(p)+ln m_n)/n`; `Lambda_n=E_q[a]/n`;
`I_q=2H(p)-H(q)`. `u1=1/(2cos(pi/7))=0.5549581320873712`,
`vartheta=3.3176672073940954`.

- **TRMI(1/8):** `Delta_n(s;p) >= (1/8) I_q(X;Y)/n` for all `n>=1`,
  `s∈[u1,3/5]`, all global minimizers; equivalently
  `G=H(p)+ln m_n-(1/8)I_q >=0` or `8H(p)+9ln m_n-E_q[a]ln s >=0`.
- **RENYI(alpha):** `8 n Delta_n >= D_alpha`,
  `D_alpha=(ln(p^T W_{s^alpha}^{⊗n}p)-alpha ln m_n(s))/(alpha-1)
  =D_alpha(q||p⊗p)`. `alpha=3/2` candidate: `D_{3/2}=2 ln(E_t/m^{3/2})`,
  `t=s^{3/2}`; implies TRMI since `I_q<=D_{3/2}<=-ln m`. `alpha=2` is S8:
  `8nDelta >= ln(1+chi^2)`.

---

## 1. Rational K1 n=2 certificate — independent exact reconstruction [EXACT]

**Input:** phase-2 w2 `outputs/04_k1_n2_rational_cert.json` (`h_orbit_rationals`,
length 181, denominators 1e9) + `scripts/k1_lib.py` (`orbit_maps(2)`).
Phase-4 copy `phase2_k1_n2_rational_cert_source.json` matches the phase-2
`h_orbit_rationals` and `m_K1` exactly.

**Independent reconstruction/checks (all PASS):**

1. `H0[i,j]=Fraction(h_orbit_rationals[orb_pair[i,j]])` is a 49×49 rational
   symmetric matrix, exactly invariant under all 8 point-group permutations
   (`perms`).
2. **Exact rational LDL^T** without pivoting: all **49 pivots positive**
   (min pivot `4.6446683517e-9` double), so `H0 ≻ 0` exactly.
3. **Full K1 polynomial expansion** over **all 20,825 unordered degree-3
   monomials** `(a≤b≤c)` of `V(2)=Z7²`: using
   `(Σ_i y_i)(y^T(W-mJ)y)=Σ_i y_i(y^T H_i y)+Σ c_{ijk}y_i y_j y_k`,
   `H_i[u,v]=H0[u-i,v-i]`, we computed exact rational coefficients for every
   multiset (distinct permutations handled correctly for `aaa`, `aab`, `abc`).
   The minimum of the exact rational upper bounds over all monomials is
   **`92765173/1000000000 = 0.092765173`**, attained at triple `(0,0,10)`,
   exactly equal to w2's claimed `m_K1_rational_certificate`.
4. Hence this is a **fully reconstructible finite rational certificate** that
   the Parrilo-K1 copositive relaxation at `n=2, s=3/5` has value
   `K1_opt >= 92765173/1000000000`.
5. Gap to the exact rational KKT candidate
   `m_2(3/5)=143104/1534511=0.093257070168` is
   `754821614597/1534511000000000 = 0.00049189716763` relative
   `0.0052746367 = 0.52746%`. K1 does **not** certify global optimality of
   `m_2(3/5)`. DNN lower bound is `vartheta^{-2}=0.0908519723`.

**Phase-4 w2 replay/dedup audit:**
- `01_k1_n2_replay.json`: `PSD_exact_LDLT=true`, `m_saved=m_cert_recomputed=
  92765173/1e9`; `all_inequalities_at_m_saved_gt_0=false` is expected because
  the minimum monomial coefficient is exactly zero (equality) — consistent.
- `02_k1_n2_dedup_clarabel.json`: numeric K1 `.0910803567, .0919546224,
  .0927651605` at s=.56,.58,.60; consistent with prior numeric values
  (≤1e-8) and Stage-30 `.092765171`, all strictly below exact KKT candidate m
  (relative gaps .0907%, .3368%, .5275%). These are scalar SDP values only
  (no PSD/monomial matrices saved); only the rational certificate above is
  accepted as independently verified.
- `06_k1_translation_ansatz.json`: translation-invariant `H0` subspace gives
  exactly DNN `theta^{-2}=.0908519723` and `theta^{-3}=.0273842934`; this is
  not a full K1 bound.

**Other K1 n=3 / KKT-MILP / copositivity claims (NOT accepted as certificates):**
- `03_k1_n3_status.json`: `status="incomplete_no_valid_bound"`; counts
  `N=343, point_group_order=48, Kh=1536, Kd=19, Ktr=2867, raw=2887,
  deduplicated=564`; CLARABEL/SCS runs incomplete; explicitly no K1 n=3 bound
  claimed. Translation-invariant ansatz only gives DNN. Accepted as honest
  incomplete negative result.
- `04_kkt_milp_n2.json` (s=.6): all cases hit 30 s HiGHS time limit:
  A fun .094109 dual bound .061758 gap .344; B1b fun .098776 dual .060769 gap
  .385; B2/B1a no feasible point; none solved to optimality.
  `04b_kkt_milp_n2_lb.json`: another run all four cases time-limited with no
  primal/dual values. w4 `milp_tight_*.log`: only `WARM CHECK`, no results.
  **No KKT-MILP global certificate.**
- `05_caseA_H40_dnn.json` / w4 `caseA_H40_probe.json`: corrected case A
  reduces to H40 with exact `m_A=m_H/(1+m_H)`, threshold to beat candidate
  `m_H*=m2/(1-m2)=.102848412`; DNN lower `.101101859 < threshold < FISTA
  upper .103866731`; case A not ruled out (numeric probe only).
- No K2/copositivity certificate matrices supplied in phase-4 artifacts.
  No scalar K1/KKT-MILP claim is accepted without reconstructible certificate.

---

## 2. RENYI(3/2) exact rational-interval re-verification [RIGOROUS]

`renyi_cert.py` computes `E_alpha = Σ_a c_a (s^alpha)^a` with exact rational
`c_a = Σ_{i,j:a(i,j)=a} p_i p_j`, enclosing `s^alpha = exp(alpha ln s)` by
rigorous rational Taylor `exp` bounds (80 terms + geometric tail) and rational
atanh `ln` bounds, then `D_alpha` and `G_R = 8nDelta - D_alpha` by outward-
rounded interval arithmetic.  No float enters a sign decision.

| point | `nDelta` interval | `D_{3/2}` interval | `8nDelta/D` interval | `G_R` sign |
| :--- | :--- | :--- | :--- | :---: |
| n1 s=3/5 | [.3305308014,.3305308062] | [1.0746831839,1.0746831935] | [2.4604892186,2.4604892765] | + |
| n2 s=3/5 | [.3630703521,.3630703598] | [2.2382357284,2.2382357472] | [1.2977019156,1.2977019542] | + |
| **p*** | [.4883706027,.4883706141] | [3.3879250563,3.3879250847] | **[1.1532028378,1.1532028744]** | + |
| **S62** | [.4190363037,.4190363150] | [3.3376394934,3.3376395220] | **[1.0043896016,1.0043896372]** | + (narrow) |
| S65 | [.44999536,.44999537] | [3.3271723835,3.3271724122] | [1.0819886710,1.0819887076] | + |
| crystal 7/10 | — | [2.3053175291,2.3053175475] | [0.4908780123,0.4908780419] | − |
| crystal 19/20 | — | [2.3026271174,2.3026271360] | [0.4856269394,0.4856269694] | − |

All 11 exact n=2 KKT points were certified: positive at s=14/25,57/100,23/40,
29/50,3/5,5/8,13/20; negative at 7/10,4/5,9/10 and s=1 code. All exact
rational n=1 global rows s=14/25,29/50,3/5,5/8,13/20,7/10,4/5,9/10 were
certified positive (n1 s=1 fails). Six Stage-30 crystals s=.70–.95 all fail
(ratios `.48563–.49248 <1`). Values match w1/w4 to `<2e-5` on interval
midpoints; window minimum is **1.15320286 at p***; smallest non-crystal is
S62 **1.00438962**. `alpha=2`/S8 independently certified positive at p*
(`D_2=3.4098339`, ratio range ~1.145793) and negative at S62
(`D_2=3.3725671`, ratio ~0.993988), positive at S65 (~1.070431), all
consistent with w1/w3/w4.

---

## 3. S62 alpha threshold [EXACT/RIGOROUS bracket + numeric root]

At S62,s=3/5, target `8nDelta = 3.3522904747`. Numeric root
`alpha*=1.69341496484...` (w1 reports `1.69341498485...`, difference 2e-8
within numeric root tolerance). Independent rigorous rational-alpha bracket:
```
alpha_L = 169341/100000 = 1.69341 : G_R in [3.031e-7, 4.155e-7] >0 (RENYI holds)
alpha_R =  84671/50000  = 1.69342 : G_R in [-4.150e-7,-3.026e-7] <0 (RENYI fails)
```
width `1e-5`, both endpoints exact rational alpha with rigorous interval
`D_alpha`/`G_R`. At `alpha=3/2`, S62 margin `G_R in [0.01465091,0.01465103]>0`;
at `alpha=2` fails. S65 alpha=2 still holds (ratio ~1.07043), so S65 has no
threshold in `[1,2]`. **RENYI(3/2) survives S62 by only 0.00439 in ratio;
any alpha > alpha* fails at S62.**

---

## 4. New candidate inequalities / w1/w3 claims audit

**w1 conditional-Rényi bound** `H(Y|X) >= -Σ_x p_x ln Σ_y K_xy²`:
independently certified with exact rational `p,m,K` and interval logs at
n1,n2,p*,S62,S65 (matches w1 B values to `<1e-9`):
- n1 `B∈[.3791381919,.3791381927]` vs `B_req∈[-1.13258233,-1.13258230]` (pass)
- n2 `B∈[.4229305574,.4229305587]` vs `[-.16909712,-.16909706]` (pass)
- p* `B∈[.5538885517,.5538885531]` vs `[.14143502,.14143511]` (pass)
- **S62 `B∈[.5518777265,.5518777278]` vs `[.6163428721,.6163429567]` FAIL**,
  margin `[-0.06446523,-0.06446514]`
- S65 pass (`B≈.58819686` vs `.39861194`).
So the conditional-Rényi route cannot close TRMI at KKT level (fails S62),
though sufficient at n1,n2,p*,S65.

**w1 cap+collision distributional bound:** independently re-enumerated the
extremal distributions (k atoms at cap m, l at r, one at t; fixed `sum=1`,
`sum p²=C`); values match w1 to `<2e-6`, `minH<=H` sanity holds:
- sufficient at n1 (`minH=1.478341` vs `H_req=1.314091`, margin +.16425) and
  n2 (`2.666305` vs `2.649801`, +.01650);
- **fails at p*** (`3.910097` vs `3.980203`, margin `-.070106`), **S62**
  (`3.907289` vs `3.961069`, `-.053780`), **S65** (`3.929152` vs `3.958591`,
  `-.029439`), crystal 7/10 (`2.445810` vs `2.627915`, `-.182105`).
Numeric distributional evidence; not a proof.

**w3 RENYI probe / local scans:**
- Independently verified `W_t` (`t=s^{3/2}`) eigenvalues `1+2t cos(2πk/7)`,
  `min=1-s7 t`; PSD iff `t<=u1`; on window `s<=3/5`, `t<=0.6^{3/2}=
  0.464758002<u1`, at s=.7 `t=.585662>u1` indefinite. `W_t` values match w3.
- `E_{3/2}=p^T W_t p <= p^T W_s p = m` entrywise for `s∈(0,1)`, so
  `D_{3/2}<=L=-ln m`; verified at all points, but this only yields
  `H>=(9/8)L`, which fails at S62; it does not prove RENYI(3/2).
- w3 exact D_15 values at p*,S62,S65,n1,n2 match ours to `<3e-9`.
- `03_local_kkt_renyi_scan.json`: n=2 248 distinct local KKT min RENYI ratio
  `1.1992690`, n=3 70 distinct min `1.1722932`, 0 RENYI/TRMI violations;
  saved rows consistent. Evidence only (weights not saved).
- Correction: w3 `n2_crystal_s0.70/0.80/0.90` rows are the uniform max-code
  distribution `m=.1` (not true Stage-30 crystal global minimizers); true
  crystals are covered by our exact certificates and fail RENYI(3/2).

**w4 convexity upper bound `D_conv` (new, proved algebra):**
For `g(a)=s^{a/2}` convex on `[0,n]`, fixed `q_x=Pr_q[a=0]` and
`E_q[a]=n Lambda`, maximum `E_q[g]` is `q_x` at a=0 plus remaining mass on
endpoints `{1,n}`: `w_n=(nLambda-(1-q_x))/(n-1)`, `w_1=1-q_x-w_n`,
`U=q_x+w_1 sqrt(s)+w_n s^{n/2}`, `D_conv=2 ln(U/sqrt(m)) >= D_{3/2}`.
We independently recomputed `U,D_conv,ratio` with exact rational `q_x,Lambda`
and rigorous sqrt/log intervals:
- p*: `D_conv∈[3.3911081296,3.3911081373]`, ratio `~1.1521204` (w4 diff
  `2.3e-9`), vs actual `D_{3/2}=3.38792506` (upper bound holds);
- n2 s=.6: `D_conv=2.23823574`, ratio `~1.297702`;
- S62: `D_conv∈[3.3405252483,3.3405252559]`, ratio `~1.003522` (w4
  `1.00352197`, diff `2.2e-9`), vs actual `D_{3/2}=3.3376395`;
- S65: `D_conv∈[3.3297293994,3.3297294069]`, ratio `~1.0811578`;
- crystals .70–.95: ratios `.490878, .492454, .492481, .491213, .488867,
  .485627` all fail, match w4 `<2e-5`.
`D_conv` is a valid proved upper bound on `D_{3/2}`, ~0.1% weaker than actual
`D_{3/2}` at p*/S62; the sufficient sublemma `D_conv<=8nDelta` holds at all
window points but is unproved and fails at crystals. No proof of TRMI/RENYI.

---

## 5. Sharp values, exact brackets and certified-global points

**Phase-2 TRMI brackets re-verified exactly:**
- n=2 S16 root `s≈0.6594985657972391`, exact rational KKT endpoints
  `left=2060933/3125000=0.65949856` (`G>0`), `right=65949857/100000000=
  0.65949857` (`G<0`), width `1e-8`, both rigorously certified.
- n=3 continuation support87 root `s≈0.6154724588237206`, endpoints
  `1538681/2500000=0.6154724` (`G>0`), `246189/400000=0.6154725` (`G<0`),
  width `1e-7`; support87 independently relocated by our FISTA+polish;
  rigorous certificates; global OPEN interior.

**RENYI(3/2) thresholds independently refined (exact rational KKT endpoints +
rigorous interval signs):**
- n=2 S16 root `s≈0.6586512840491024`; bracket
  `[8233141/12500000=0.65865128, 65865129/100000000=0.65865129]` width `1e-8`;
  left ratio `[1.0000000025,1.0000000376]>1`, right `[0.9999999534,
  0.9999999886]<1`. Exact rational KKT on S16.
- n=3 continuation support87 root `s≈0.6150034981548654`; bracket
  `[61500349/100000000=0.61500349, 1230007/2000000=0.61500350]` width `5e-8`;
  left ratio `[1.0000000911,1.0000001261]>1`, right `[0.9999999582,
  0.9999999933]<1`. Both endpoints exact rational KKT on support87; global
  OPEN interior. (Our own wider bracket `[615003/1000000,153751/250000]`
  width1e-6 was also certified.)
- w4 `exact_brackets.json`: n=2 brackets match ours exactly; n=3 support87
  matches our independently found support; w4 n3 RENYI bracket width5e-8
  independently re-certified with exact rational KKT + rigorous signs. w4
  n3 TRMI width-2.5e-8 endpoints are exact rational KKT; low endpoint `G>0`
  certified, high endpoint `G∈[-1.36e-8,+7.3e-11]` sits at the boundary of our
  18-digit interval-log precision so not claimed rigorous here; our wider
  width-1e-7 exact bracket remains rigorously certified.

**Certified-global points (only Stage-30 receipts):** six n=2 crystal points
`s=7/10,3/4,4/5,17/20,9/10,19/20` re-verified exactly: `m=1/(9+4/(1+s)^2)`
(`289/3001,49/505,81/829,1369/13921,361/3649,1521/15289`), weights `m` on 9
isolates and `m/(1+s)^2` on K4 `{0,1,7,8}`, exact `exact_inv_m2` and `Lambda2`
match `s30_1_receipts.json` to `<1e-10` (global certification cited from
Stage-30 Parrilo-K1 SDP + exhaustive KKT-MILP; not re-run here). Both TRMI
`G<0` and RENYI `G_R<0` rigorously at all six; RENYI ratios
`.48563–.49248`, TRMI ratios `.06071–.06163` (outside window). **No new
certified-global point was produced in phase 4** (K1 n=3 incomplete, KKT-MILP
time-limited, case A H40 not ruled out).

---

## 6. Positive and negative steps

**Positive (verified):**
- Full independent reconstruction/verification of w2 rational K1 n=2
  certificate: symmetry/invariance, exact 49-pivot LDL^T, all 20,825 monomial
  coefficients, exact `m_K1=92765173/1e9`.
- Rigorous RENYI(3/2) certificates at S62/S65/p*/11 n2 KKT/9 n1 rows/6
  crystals; alpha=2/S8 signs; S62 alpha threshold exact rational bracket;
  RENYI(3/2) thresholds refined to exact rational KKT brackets width1e-8 (n2)
  and 5e-8 (n3 continuation).
- Re-verified phase-2 TRMI brackets, w4 n2 brackets/support and n3 RENYI
  bracket; w4 `D_conv` convexity bound independently reproduced.
- w1 conditional-Rényi and cap+collision bounds independently reproduced;
  w3 W_t PSD/entrywise/local-scan claims verified; w2 K1 n3/MILP/caseA status
  audited; Stage-30 certified-global crystals re-verified.

**Negative / obstructions:**
- No all-n proof of RENYI(3/2) or TRMI(1/8); no certified-global counterexample
  inside window. `W_t` PSD + entrywise `D15<=L` yields only `H>=(9/8)L`, which
  fails S62; `D_conv` convexity bound is strictly weaker than `D_{3/2}` and
  its sufficient inequality `D_conv<=8nΔ` remains unproved.
- S62 is the sharp local-KKT wall: RENYI(3/2) ratio only `1.0043896`; alpha
  threshold `1.69341496`; S8 alpha2 ratio `.993988` fails; conditional-Rényi
  short `-0.064465`; cap+collision short `-.053780`; stronger-H short.
- K1 n=2 rational lower bound `.092765173` vs candidate `.093257070` leaves
  gap `.000491897` (0.52746%); real SDP dedup values are scalar only. K1 n=3
  `incomplete_no_valid_bound` (1536 H-orbits, 564 constraints); translation-
  invariant ansatz is only DNN. KKT-MILP n=2 time-limited in all cases
  (04 and 04b), w4 tight MILP no results; caseA H40 DNN LB below threshold.
  No global certificate for n=2 `s<1`, n=3 or n=4.
- RENYI(3/2) fails outside window on n2 local branch for `s>~0.65865128`, n3
  continuation for `s>~0.61500350`; Stage-30 crystals `s>=.70` and s=1 codes
  fail both TRMI and RENYI. No finite-only Theta claim; EOH out of scope.

---

## 7. Remaining gaps

1. **All-n RENYI(3/2):** `8 n Delta_n(s;p) >= D_{3/2}(q||p⊗p)` for all
   `n>=1, s∈[u1,3/5]`, all global minimizers (or TRMI(1/8) directly). No proof.
2. **Global certification:** n=2 `s<1` candidates have only K1 lower bound
   `.092765173` (gap .527%); K1 n=3 no bound; KKT-MILP incomplete;
   caseA H40 not ruled out; p*, n=3 continuation, n=4 global open.
3. **KKT/SOSC obstructions:** S62 blocks all stronger candidates tested
   (S8/alpha2, stronger-H, waterfill, conditional-Rényi, cap+collision);
   `alpha>1.69341496...` fails RENYI-alpha at S62; `D_conv` upper bound alone
   cannot improve this. Any proof needs genuine global minimality or new
   structure beyond these bounds.
4. **Sharp local boundaries:** n=2 S16 TRMI root `.6594985658`, RENYI root
   `.6586512840`; n=3 continuation support87 TRMI root `.6154724588`, RENYI
   root `.6150034982`; all strict-local branches (global open).
5. No certified-global TRMI/RENYI failure inside `[u1,3/5]`; certified-global
   failures only n=2 crystals `s>=.70` and s=1. Finite data are never a
   `Theta(C7)` bound.

---

## 8. Provenance

Read-only inputs: phase-4 `PHASE4_BRIEF.md`, `PHASE2_SYNTHESIS.md`,
`PHASE3_SYNTHESIS.md`; phase-0/1 outputs (`n3_pstar_exact.json`, Stage-30
`s30_1_receipts.json`, `W6_C1.md` S62/S65 supports); phase-2 w2
`outputs/04_k1_n2_rational_cert.json`, `scripts/k1_lib.py`, phase-2 w5
harness outputs; phase-4 w1 outputs (`renyi_alpha_tests.json`,
`renyi_alpha_threshold.json`, `renyi_alpha_window_scan.json`,
`conditional_renyi_bound.json`, `cap_collision_bound.json`,
`spectral_candidate_tests.json`), w2 outputs (`01_k1_n2_replay.json`,
`02_k1_n2_dedup_clarabel.json`, `03_k1_n3_status.json`,
`04_kkt_milp_n2.json`, `04b_kkt_milp_n2_lb.json`, `05_caseA_H40_dnn.json`,
`06_k1_translation_ansatz.json`, `phase2_k1_n2_rational_cert_source.json`),
w3 outputs (`01_renyi_probe.json`, `03_local_kkt_renyi_scan.json`), w4 outputs
(`renyi32_calibration.json`, `roots_sharpened.json`, `exact_brackets.json`,
`renyi_convexity_bound.json`, `caseA_H40_probe.json`, `n3_trmi_boundary.json`,
`milp_tight_*.log`, `README.md`). All files outside this member directory were
read-only; no writes outside this dir, no git, no installs, no network, no
pycache. Both scripts pass under pinned `-B -W error`.
