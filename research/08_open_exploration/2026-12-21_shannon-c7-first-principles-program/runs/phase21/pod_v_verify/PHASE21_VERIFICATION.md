# PHASE21_VERIFICATION — Pod V independent audit (Phase 21 / goal round 20)

**Campaign:** research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/ · **Phase:** 21 · **Pod:** `pod_v_verify` (lead `c7-pod-v`, same workers `c7-v-w1`…`c7-v-w5`, headcount 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-133` (`solve-p21-v`)

All Phase-21 Pod V writes under `runs/phase21/pod_v_verify/`; earlier phases/other pods read-only; no git/installs/protected paths; no Pod V pycache; Python under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Companions: `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`.

## 0. Bottom line

**Any complete proof of Shannon capacity of C7 in Phase-21 material? NO.** Certified corridor unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.

### 1. Full 586-orbit degree≤3 Handelman orbit-sum LP — numerically infeasible on sampled P3; Farkas verified
- **Orbit counts independently verified:** G=F7³⋊(C2³⋊S3) order16464=343·48; raw monomials deg0..3 `[1,343,58,996,6,784,540]` = C(343+d−1,d); orbit counts `[1,1,20,564]=586`; orbit-size sums match raw; cumulative raw C(346,3)=`6,843,880`.
- **w2 saved A140×586,q140:** 140 random positive affine-face P3 points p=u+αQz, min p≥1e−5/1e−4; rank137; A≥0 min9.65e−6; q=L_C0*(p) actual range `[1.2514463017588375,1.2658222974420497]` all positive (w2 README earlier q range stale vs saved actual). LP `min 0·c s.t. Ac=q,c≥0`: HiGHS **INFEASIBLE status2/model8**.
- **Farkas raw y:** q·y=`−.001307884884198529<0`, min Aᵀy≈`−8.673617e−19`≈0, max `.00593680533`, |y|≤1.
- **Rounded y_num/1000:** q·y=`−.0012239837042946622<0`, **min Aᵀy=`+1.1843951790732696e−09>0`**, max|y|=1: strict numerical Farkas dual for the saved numeric sampled system. w1/w4/w5 independent loads reproduce all signs/rank; rank A=rank[A q]=137; rhs perturbations +1e−10/+1e−8/+1e−6 still infeasible. Contradiction if c≥0,Ac=q: 0≤cᵀAᵀy=q·y<0.
- Thus no c≥0 orbit-sum identity equals Q_C0* at those actual P3 samples; any global degree≤3 Handelman orbit-sum representation would have to match samples ⇒ numerically obstructed.
- **w1 independent M_train180 full586** (M_test40,rank137,sv19.0567/1.68e−17): HiGHS infeasible status2; Farkas min bᵀy=`−.0028355548268450548<0`, min Aᵀy≈`−1.735e−18`, y_norm11.826. **w2 degree2** 22 vars,39 sampled P3: infeasible; Farkas q·y=`−.8695269575618346<0`, min Mᵀy≈`−3.9e−18`; sampled-only degree2 not global degree3. **w4 600 random P3** rank137 tol1e−10 (121 tol1e−7), svmax34.7926/svmin1.71e−19; unconstrained LS residual7.3e−14 but coefficients range `−209.296..+195.245` with296 negative/290 positive — signed approximate representation exists, NOT nonnegative certificate. w2 04: max underfit t=1.251446≈q_min; exact slack t=`−.361498095487`; minimax residual s=`2.181555022e−05` positive; overfit unbounded; consistent.
- **Error-margin caveat:** w3 reports eps_q<`1.13053378e−5`, eps_A<`1.09396780e−11`, ||y||_1=108.266. Worst-case rounding contributions eps_q||y||_1≈`1.2240e−3` comparable to |q·y|=`.001223984`, and eps_A||y||_1≈`1.184e−9` comparable to min Aᵀy=`1.184395e−9`; margins are **not comfortably larger than worst-case error bounds**, so rigorous interval/exact-sample infeasibility is **not** certified. Pod S root states no exact rational/algebraic/interval proof yet, while verdict wording “does not exist” is stronger than established; strongest honest statement is **robust numerical evidence/numerical obstruction of the degree≤3 orbit-sum ansatz**, conditional on float sample accuracy.
- **Not Q<0 counterexample and not Q≥0 proof.** No PSD/Gram/SOS SDP run, no PSD matrices, no global primal/dual SDP gap, no degree4/higher Handelman, no other multipliers/denominators/C0. Open.
- **Invalid/stale evidence:** w1 restricted41-variable LP (const+20 pair orbits+1 cube+19 ordered offdiag; rank21<41) infeasible but points pH+Bz off-simplex p not≥0 — NOT valid P3 Handelman test/evidence; do not cite; dual extraction crashed matmul. Pod S lead M300 full586 HiGHS status4/15 Unknown/primal Infeasible solver artifact no certificate/dual; ignore as proof. w2 degree2 sampled only.

### 2. Q_C0* counterexample search — finite negative only; global open
- Known Q_C0*: H/p_outer `+.002224761133` tie, H×H `+.150591718695`, uniform3 `+.85671836349`, uniform6 `+.03989162`, p1 `+.013350214758`, p2 `+.161684483225`, p1³ `+.607570691353`, p1⊗p2 `+.463269210799` — all positive. H first-order tangent LP min `∇Q(H)·d=+2.514626657775>0` carried.
- w3 SLSQP at C0*: H stays H Q `.002224761133` success nit5 minp0 Rfull `.08125121`; from uniform stationary `.85671836349` nit1 minp `.002915`; random vertex1 descends `.492947→.2708332542` nit20 minp0 Ares2.5e−13 Rfull `.276956279`; other starts not completed; one infeasible diverged run ignored. **No Q<0/no separating direction/no below-H point found; H remains sampled min; finite/local/random only; no full Hessian/global B&B/SOS proof; global open.** At C0=C_H p_outer Q negative only C0-choice failure (R_full2.18475>0).

### 3. Status / hygiene / carried
- Phase21 only Pod S and Pod V dirs; no Pod E/A/L/T. **Pod S root now present18:21** (`PHASE21_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `POD_REPORT.md/json`, `README.md`, `ROSTER.json`); all Pod S worker outputs present. Pod V w1/w3/w4/w5 submissions present/integrated; **w2 submission absent at final build** — its audit results covered via interim message and `outputs/260_handelman586_farkas_check.txt`.
- Hygiene (Pod S scope, not Pod V): w2 `.npy` binaries `handel586_A140.npy`/`handel586_q140.npy`; w3 `slsqp_best.npy`; w4 orbits gzip members ~22.9MB — flagged; no Pod V pycache.
- Carried: corrected Phase20 mixture R_full `.403201620267`, R_rep `.502365052926`, per-n `.067200270>c_H`, roots cH A `.711868`/B `.786078`; old `.11489899/.01914983` retracted; c_H stands H tightest. Bellman finite-DAG equivalence only, no strict V/ρ proof. Phase15 support bound refuted global H×H; Phase16 E[Z] identity false p2; R_full/R_J/R2/Rφ positive tested H min `.0812512111`, H×H `.16250242`; m4 Q_H² product225 best/no code≥226/α∈[225,299] open (no Phase21 update); α(Q_H²)=21 old Q3 exact; m4 Phase13 alpha valid; α(C₇⁴)=108 never upper (authority108–112,Lean114); Phase12 B&B LB1/16 invalid true0; Phase11 rational lower `.0908519569864053` valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weak TRMI/collision/PZ open/unrefuted. **No θ-tightness/Θ(C7) bound; NO complete proof.**

**Ledger: 20 entries, 0 solution claims** = 6 lead-curated + w3 4 + w4 6 + w5 4 (w1 audits in `P21-W1-REPRO`; w2 submission absent final build). Classes `VALID_FRAGMENT=12`, `OPEN=3`, `OTHER=2`, `OVERCLAIM=1`, `CONDITIONAL=1`, `PRIOR_ART=1`.

## 1. Corrections register
- Main result: full586 sampled degree≤3 Handelman orbit-sum LP numerically infeasible; raw/rounded Farkas values; error margins comparable to strict margins ⇒ no rigorous interval/exact certification; robust numerical obstruction only, not “does not exist” proof, not Q<0/Q≥0 proof.
- Orbit counts/raw counts exact; w2 README stale q range vs saved actual; w1 restricted41 off-simplex not valid P3 evidence; Pod S lead M300 status4 alias ignore; w2 degree2 sampled only.
- Q search local/finite negative only; no counterexample; no global proof.
- Pod S root landed; Pod V w2 submission pending; Pod S binary/gz hygiene flags not ours; carried Phase20 corrections stand.

## 2. Worker inventory (Phase 21)

| Worker | Deliverables | Key verdicts |
| :--- | :--- | :--- |
| **c7-v-w1** | 117 files README/submission/scripts/outputs; manifest `5e692979…` 113 files; ALL_PHASE21_SELFTESTS_PASSED, PHASE21_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK | Orbit counts586/raw; full586 M180 infeasible Farkas; restricted41 off-simplex invalid evidence; no Q<0/SOS/global cert; no proof |
| **c7-v-w2** | submission absent final build; outputs/260 independent Farkas check present | Independent A140×586/q range/Farkas raw+rounded check; error caveat; no exact rational/interval cert; no proof |
| **c7-v-w3** | 4 candidates, README/submission/scripts/outputs | Sampled infeasible numerical Farkas; eps_q/eps_A; Q search no negative; no exact/global proof |
| **c7-v-w4** | 6 candidates, README/submission/scripts/outputs | Full586 Farkas raw+rounded independently verified; LS signed not certificate; Q local only; no proof |
| **c7-v-w5** | 4 candidates, README/submission/scripts/outputs | Independent orbit/Farkas/Q audit; numerical obstruction only; hygiene/prior art; no proof |

w1/w3/w4/w5 submissions integrated; w2 submission not present final build. No Pod V `__pycache__`/`.pyc` remained.
