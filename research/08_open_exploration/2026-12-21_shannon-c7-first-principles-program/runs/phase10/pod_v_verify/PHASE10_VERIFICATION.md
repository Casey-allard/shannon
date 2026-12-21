# PHASE10_VERIFICATION — Pod V independent audit (Phase 10 / goal round 9)

**Campaign:** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`
**Phase:** 10 · **Pod:** `pod_v_verify` (lead `c7-pod-v`, same workers `c7-v-w1`…`c7-v-w5`, headcount 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-99` (`solve-p10-v`)
**Date:** 2026-12-21. All Phase-10 Pod V writes under `runs/phase10/pod_v_verify/`; earlier phases/other pods read-only; no git/installs/protected paths; no Pod V pycache; Python under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Companions: `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`.

---

## 0. Bottom line

**Does any complete proof of the Shannon capacity of C7 exist in Phase-10 material? NO.** Certified corridor unchanged:

`3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.

**Phase-10 grand proof sprint (entropy-gap / weak-TRMI / PZ second moment) produced NO proof and NO certified-global counterexample.**
- No proof of any uniform `β>0` TRMI, `H≥L_n+c n` (`c>0`), the PZ second-moment condition `E_q[a²]≤E2max=(nΛ)²/(1−m_n^{1/16})` (or LP E2max), `H≥(17/16)L_n`, or `H≥(2/3)n ln7` for all window global minimizers.
- No certified-global counterexample found in Pod E/S/A or our audits.
- Carried exact finite `α(Q_H²)=21` remains valid (four independent kInfeasible runs; finite only). `θ(Q_H)=5.216754752740535` and theta-tightness remain OPEN. **No Θ(C₇) bound or corridor movement.**
- **Ledger: 38 entries, 0 solution claims** = 5 lead-curated + w2 6 + w3 9 + w4 12 + w5 6 (w1 audits in `P10-W1-REPRO`); classes `VALID_FRAGMENT=22`, `OPEN=5`, `CONDITIONAL=5`, `PROVED_FRAGMENT=2`, `PRIOR_ART=2`, `REFUTED=1`, `OVERCLAIM=1`.

---

## 1. Audited Pod E/S/A results

### 1.1 PZ/E2 table and extremal obstruction (valid fragments; PZ unproved)
- All **28 known window candidates** pass actual-E2 Paley–Zygmund and two-moment LP target `q_x≤m_n^{1/16}`; trivial mean-only `q_x≤1−Λ` fails **11/28**.
- Tightest PZ margin `+.042234` at S62 (PZ bound `.758802` vs target `.801036`, LP `.755427` margin `.045609`; E2maxPZ `1.280288`, LP `1.329761`); H×H `.043861`; S65 `.049895`; H `.053376`; p* `.053381`. Outside n2 crystals s=.70–.95 fail PZ/LP (s=.70 PZ margin `−.058321`, E2 deficit `−.066419`, LP margin `−.048905`); s=1 fails.
- Chain: PZ ⇒ `q_x≤m_n^{1/16}` ⇒ `H2≥(17/16)L_n` ⇒ `H≥(17/16)L_n` ⇒ `nΔ≥L_n/16≥I_q/16` ⇒ TRMI(1/16) ⇒ conditional `Θ≤3.3141480544`; does **not** imply strong `H≥(2/3)n ln7` or TRMI(1/8). Hdef passes PZ/H gap/TRMI(1/16) but is non-global and fails TRMI(1/8).
- **Extremal obstruction:** H, Hdef, p1 realize `a∈{0,n}`, `D=nE−E2=0`, `E2=nE` exactly; for `a∈{0..n}` fixed mean `E2≤nE`, max attained by two-point `{0,n}`. No universal `E2≤c nE` (`c<1`) or `D>0` from a-range+mean alone; pure mean/moment bounds cannot prove PZ. Interior-a S62/S65/p* need `E2<nE` (trivial bound fails).
- p1 n=1: `a∈{0,1}` ⇒ `E2=E=nE=.234113`; correct PZ E2max `.758983>actual .234113`; PZ/LP pass. Phase-9 `.054809` LP threshold was an n=1 infeasibility artifact; phase-10 root/w4/w5 correctly diagnose (phase-9 root exception error fixed for phase10).

### 1.2 Envelope derivative correction (important)
- Fixed-p `m_p(s)=Σc_a s^a`: `E=s m_p'/m_p`, `E2=E+s²m_p''/m_p` valid (p_H .6: `m=179/6125, m'=54/1225, m''=36/245`, `E=162/179, E2=486/179` exact).
- **Total-envelope second-derivative formula is FALSE when p(s) varies:** only `E_q[a]=s m_n'/m_n` survives (Danskin); `E2=s m_n'/m_n+s²m_n''/m_n` is not universal. Exact w5 n=1 BranchA s=3/5 counterexample: `m=31/101, m'=1200/10201, m''=−221500/1030301`; `s m'/m=720/3131=.229958=actual E2` (a∈{0,1}); total formula `−7020/316231=−.02219896` negative impossible; diff `−79740/316231`.
- w1 `log m_n(s)` numerically CONCAVE in `t=ln s` on tested branches (n1 exact `D_t²lnm=−.0750798645` at .6; n2 −1.602..−.024; n3 −3.003..−.891; p* −1.702..−3.886) — **numeric observation only, no theorem**; slopes E decrease. Coefficient positivity gives only lower bounds `Var≥0,E2≥E²,E2≥E`, no upper. LSI/SDPI eigenvalue-1 multiplicity 2/3/2/3/6 ⇒ spectral gap0; standard unavailable.

### 1.3 Searches and Pod S structural results (negative coverage/fragments)
- w4 n3 12-start FISTA s=.6 best local `m=.028734677425` support73 > global p* `m=.028437990688`; `H=4.099, c=.183125`, gaps `.327522/.207206`, `norm²=.0185746, qx=.646418, E=.535108, E2=.972431, D=.632893, PZmargin=.095491`; passes PZ/LP/H but NOT global. w2 quadratic FW norm ascent n2 best `.06108908<.07467971`; n3 `.01560848<.02040816`. w3 25 distinct random n3 LP vertices all support125=5³, H∈[4.492678,4.547828]>ln49, norm²∈[.012335,.013481]<1/49; no low-support<49 vertex found (evidence only).
- **Pod S structure:** n3 exactly **8 allowed projective Fourier lines** `(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)` and **0 allowed planes**; uniform subgroup-code minimizers exactly **56 affine hyperplane cosets** support49, all H=ln49, collision=1/49 equality; mixtures collision≤1/49, H≥ln49, span at most **55-dimensional subpolytope of the 218-dimensional face** — P_n much larger than linear-code sector (nonlinear vertices p1 T5, p2 T21 etc.).
- **p_H isolation:** all `49×294=14406` single-swap supports `(H\{x})∪{y}` infeasible nonnegative; removing points from H alone infeasible since rank A_H=49 ⇒ p_H isolated among size-49 supports under single exchange.
- **Max-atom LP n3:** max p0=`θ^{-3}=.02738429342` attained support125 vertex `H=4.5090215`, collision `.01282238<1/49=.020408163` ⇒ pointwise `p_x≤1/49` is **false at n3** (only `p_x≤θ^{-n}` true); still passes collision/entropy floors. Max-atom n2 max p0=`θ^{-2}=.0908519723` support24 `H=2.9744604`, collision `.05710253<target .0746797`.
- **n2 max-atom fill-entropy bound:** `M=θ^{-2}=.090851972282`, k=11, r=.0006283048955 ⇒ `H≥2.401648939352>L2=2.398523775160` margin `.00312516`; rigorous via analytic `p_x≤θ^{-2}` (w3 labels up-to-LP; no exact dual needed). But `< (17/16)L2=2.5484315111` gap `−.14678` and `< floor 2.59455`; max-atom alone cannot prove weak gap (distributions with θⁿ atoms at θ^{-n} plus infinitesimal tail have `H→n lnθ`); finite n2 u1 only, no uniform c/beta.
- **Copositive/SOS:** literal direct S+N max-c formulation is unbounded/trivial (`M=−λbbᵀ, S=0, N=−I+λ11ᵀ, c=λ`); lead CLARABEL errors/unbounded artifacts. Meaningful minimal-c SDP `(A rows ones+cos/sin for B² nonzero, N=49,m=25,rank25,b=e0; Ap=b; S⪰0,N≥0,S+N=−I−AᵀMA,bᵀMb=−c)` gives SCS min `c=.0908519722814`, CLARABEL `.0908519729058` ≈`θ^{-2}=.0908519722822` >> target `.0746797084` (gap `.0161723`); targets `.0746797084` and `.09` infeasible in SCS (CLARABEL errors low c). No valid copositive certificate below target; relaxation no stronger than weak θ^{-2}/level1/autocorrelation. Naive degree-2 PSD/SOS impossible on `ker A` (`7^n−5^n` dims; `vᵀ(−I)v=−||v||²<0`). Level1 SDP `.0908520328`, autocorr LP `.0908519723`, pair majorization `.0907952843`, Pod A Delsarte LP `.0908519723`(n2)/`.0273842934`(n3) all > targets.

### 1.4 Pod A results
- **New CE identity/nonlinear lower bound (w3):** KKT gives Gibbs coupling marginals p; `M_xx=1` ⇒ conditional atom `q(x|x)=p_x/m=t_x`; entropy with atom t ≥ h(t); identity `H(Y|X)=H(p)−L_n+nΛ_n ln(1/s)` gives `H(p)−L_n ≥ Σ_x p_x h(p_x/m_n) − nΛ_n ln(1/s)`. At u1 H n3: `t=.745250679, h2(t)=.567492909, nΛln(1/s)=.450037047`, RHS=`+.117455862>0`; actual gap `.294034635>RHS`. Valid pointwise; **uniform positivity for all global minimizers UNPROVED**; max-atom cap alone insufficient (concentrating at p_x=m makes sum p_x h small). No all-n proof/counterexample.
- **n=1 exact global minimizer:** unique support `{0,1,2,3,5}`, `m1=(1+s−s²)/(5−s−s²)`, `D=1+s−s²`, `p=[m/D, m(1−s)/D, m(1−s)/D, m/D, m]`; e.g. `m1(.6)=31/101,.58=3109/10209,.56=779/2579,u1=.3014166092`; `c=H−L1` .32838–.33053, gap17>0.
- **n=2 non-product minimizers exact rational KKT:** `m(.56)=.091162998<m1².09123726`, c=.215676, gap17=.281657; `m(.58)=.092265388<.09274170`, c=.197340, gap17=.245738; `m(.60)=.093257070<.09420645`, c=.181535, gap17=.214796; global n2 NOT certified (DNN/copositive bracket ~.09085 gap~3e-4). w4 independent audit confirms CE pointwise PASS, n1 exact global minimizer and rigorous Fraction interval n1 lower gaps H−17/16L≥.11134, H2−17/16L≥.070474 on window; n1 only. No violation for n1–5, s∈[u1,.6]; minimum window c remains `.0980115451` at u1 hyperplane n3. Delsarte LP bounds n2 norm²≤.09085197228 vs target .07467970837; n3≤.02738429342 vs .02040816327: insufficient. Nonlinear p2 support21 H2.846534, norm².063173<target; sparse reweighted-L1 no violation (n2 norm .054632,H3.008276; n3 norm .012202,H4.564556). No proof/counterexample.

### 1.5 Carried status
- **α(Q_H²)=21 exact finite** (Phase 9 four independent kInfeasible runs; α(G′)=20; no 22-set); `θ(Q_H)=5.216754752740535`; theta-tightness OPEN; no all-n theta-rate family; no strict multiplicative upper below θ(Q); one-way implication only. Finite consequences only (α(Q³)≥84, α(Q⁴)≥441, Θ(Q_H)≥√21, 1029-word lift rate 3.177380524, δ₂=.2283533875). **No Θ(C₇) bound/corridor movement.**
- H3 route dead (exact ρ₂(Q) U1/U2 certs; universal C open; Paley13 rigorous lower C≥1.444393); G_p `p≥.1238182048518635` proved, rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly `(u1,.6]` open; stationary theorem; Phase-7 conditional weak-TRMI bounds conditional only; linear K⊥ only proved subclass ratio≥.081726557.

---

## 2. Corrections register (`P10-CORR-REGISTER`)

1. **Envelope second-derivative E2 identity false** for total `m_n(s)` when p(s) varies (exact n=1 BranchA counterexample total −7020/316231=−.02219896 vs actual E2=720/3131=.229958). Only fixed-p identity and `E_q[a]=s m_n'/m_n` hold. `log m_n` numerical concavity in ln s is observation only, not theorem; no upper E2 bound; LSI spectral gap0.
2. **Pod E root numeric typos:** p1⊗p2 `E=.6365,E2=1.5808` wrong; actual u1 p1xp2 `E=.622181392,E2=.970704794,D=.895839383`; n4 S20² `E=.9193` wrong; actual `.599617508,E2=.991835622,D=1.406634411`. D values correct; correct values in w4 pz_table/w5. Other root numbers H/Hdef/S62/S65/p*/S20/p1³/outside verified.
3. **p1 E2 threshold:** phase10 root/w4/w5 correctly call phase-9 `.054809` an n1 infeasibility artifact; correct E2=E=nE=.234113, PZ E2max .758983; PZ/LP pass. Phase-9 root exception error fixed for phase10.
4. **PZ table:** 28/28 pass PZ/two-moment LP; trivial mean-only 11/28; tightest PZ margin +.042234 S62; tightest E2 deficit +.160019 p*; outside crystals fail; H/Hdef/p1 D=0 extremal two-point; no universal D>0/E2<c nE from a-range+mean alone; PZ unproved.
5. **Pod S:** 8 allowed lines/0 planes; 56 affine hyperplane cosets equality, span ≤55-dim of 218-dim face; p_H isolated all 14406 single swaps; max-atom n3 θ^{-3}>1/49 so p_x≤1/49 false (only θ^{-n}); max-atom n2 fill bound H≥2.40164894>L2 by .003125 but <(17/16)L2 gap .14678/<floor; finite n2 only, analytic cap suffices, no exact LP dual needed. Literal max-c copositive S+N unbounded/trivial `M=−λbbᵀ`; lead CLARABEL errors; meaningful min-c SDP ≈θ^{-2}>>target, no certificate below target; naive degree-2 SOS impossible on ker A.
6. **Pod A CE identity** valid pointwise, uniform positivity open; n1 exact global minimizer; n2 non-product KKT not global certified; Delsarte/level1 relaxations >target insufficient; n3 FISTA local not global; no violation n1–5. No proof/counterexample.
7. **Carried alpha=21** exact finite (four independent kInfeasible runs), theta-tightness open, no Θ(C₇) bound. Pod T/L phase10 dirs absent; Pod E/S/A roots complete (PHASE10_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER); w1/w2/w3/w5 submissions present; w4 README.md/submission.json/submission.md (12 candidates) present at final validation; its Pod A audit integrated; no Pod V pycache. **No entropy-gap/weak-TRMI proof or certified counterexample; no Theta(C7) bound; corridor unchanged.**

---

## 3. Open obligations after Phase 10

- **Entropy/weak TRMI:** prove any uniform β>0 TRMI, `H≥L_n+c n` c>0, PZ E2 condition, `H≥(17/16)L_n`, or `H≥(2/3)n ln7` for all window global minimizers; no proof/no certified-global counterexample. PZ pure moment bounds obstructed by D=0 extremals; envelope second derivative no E2 identity; copositive/SOS/LSI insufficient; nonlinear u1 face and s>u1 global minimizers open; any positive c proof implies Θ<θ conditionally.
- **Q_H:** exact finite `α(Q_H²)=21` carried; `θ(Q_H)=θ(Q_H)` theta-tightness OPEN; no all-n theta-rate family; no strict multiplicative upper below θ(Q); fractional Haemers `[√21,6.125]`; θ(G′) SDP/H_f(Q_H) unknown; one-way implication only.
- **Carried:** H3 route dead/universal C open/Paley13 lower; G_p `p≥.1238182` proved, rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly `(u1,.6]` open. **No complete proof of Θ(C₇); corridor unchanged.**

---

## 4. Worker inventory (Phase 10)

| Worker | Deliverables | Key verdicts |
| :--- | :--- | :--- |
| **c7-v-w1** | 79 files README/submission/scripts/outputs; manifest sha256 `cc5dc65b…` 75 files; ALL_PHASE10_SELFTESTS_PASSED, PHASE10_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK | Entropy/PZ no proof/no counterexample; envelope derivative correction; Pod S/A checks; carried alpha=21 finite only |
| **c7-v-w2** | 6 candidates +3 doc issues, README/submission/scripts/outputs, Pod E snapshot | PZ/E2 table 28/28 vs11/28; D=0 extremal obstruction; envelope derivative correction; root E/E2 typos; p1 artifact diagnosed; no proof/counterexample |
| **c7-v-w3** | 9 candidates, README/submission/scripts/outputs | Pod S 8 lines/56 cosets/isolation/max-atom/copositive min-c; n2 fill bound weak; Pod A CE identity pointwise/n1 exact/n2 KKT; no proof/counterexample |
| **c7-v-w4** | 12 candidates, README/submission.json/md, scripts/outputs | Pod A entropy-gap audit: CE identity pointwise PASS, n1 exact minimizer + rigorous Fraction interval n1 gap H−17/16L≥.11134/H2 gap≥.070474, n2 nonproduct KKT global open, LP/searches negative, root honest; no proof/counterexample |
| **c7-v-w5** | 7 candidates, README/submission/scripts/outputs | Exact n1 BranchA envelope counterexample; PZ table; extremal obstruction; copositive min-c correction; Pod A CE identity; carried alpha=21; no proof/counterexample |

All five workers' submissions integrated (w4 final arrived before rebuild). No Pod V `__pycache__`/`.pyc` remained at final check.
