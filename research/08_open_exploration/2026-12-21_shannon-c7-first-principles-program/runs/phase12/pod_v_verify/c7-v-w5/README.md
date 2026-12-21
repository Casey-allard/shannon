# c7-v-w5 (Phase 12) — wildcard audit: Fourier-width REFUTED, Gibbs upper-bound, m=4 quotients, n2 B&B, alpha carried

| Field | Value |
| :--- | :--- |
| Agent | `c7-v-w5`, direct worker of Pod V (`c7-pod-v`) |
| Tree / shared task | `tree-6be26c8968d658d3` / `task-108` |
| Write scope ONLY | `runs/phase12/pod_v_verify/c7-v-w5/` (phase0–11 read-only) |
| Status | FINAL (16:56 ET); phase12 dirs A/E/L/S/V present; **no Pod T phase12 dir at final poll**; Pod E root PHASE12_RESULTS16:52; Pod L/A/S root docs may appear later (worker reports present) |

Deliverables: `README.md`, `submission.json`/`submission.md` (6 candidates),
`scripts/{common.py,prior_art_phase12.py,build_submission.py}`,
`outputs/{prior_art_phase12.txt,fourier_width_probe.txt}`. Pinned env; only
in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line

- **No complete proof of Θ(C7); corridor unchanged** `3.258840745 ≤ Θ(C7) ≤
  3.317667207`; Θ(C7) open.
- **Wildcard Fourier-width lemma / lower quartic inequality is REFUTED for
  every n≥1.** At u1: p1 n1 exact global `H2(q)=.78615230 > .64863672`
  (excess+.1375); p2 n2 nonlinear vertex `1.80688767 > 1.29727343`
  (+.5096); p1³ n3 `2.35845689 > ln7=1.94591015`; p1⊗p2 `2.59303997>ln7`;
  tensor powers p1^⊗n give `n*.78615230 > n*.64863672` all n; p2^⊗m worse.
  My independent DFT check (`outputs/fourier_width_probe.txt`) confirms p2
  H2q=1.806887669 vs target1.297273433; hyperplane H q uniform7 H2q=ln7
  equality; uniform0. Pod E root16:52 confirms all n; n3 LP vertices all
  fail (Pod E w4 70 unique maxH2q2.9821,min quartic ratio.3548; Pod A w3
  explicit R=.424600,H2q2.80251772,support125; 120 random LP vertices
  R<1 .3722–.4973). **Rényi-2 uncertainty H2(p)+H2(q)≥nln7 still holds; true
  collision bound passes and remains open/unrefuted. Lower quartic
  `Σ|p̂|⁴≥7^{5n/3}||p||⁴` false; Fourier-width route dead.** Hyperplane
  equality and uniform do not rescue. Pod A w3 stale note initially said
  no counterexample while its data n_R_below1=120 and explicit counterexample
  valid; updated at16:51:22 to REFUTED; cite counterexample. Pod E root p1
  collision target typo .396850 vs correct 7^{−2/3}=.273276; claim true.
- **Gibbs variational dual wildcard is an UPPER bound, cannot certify an
  entropy lower bound.** `D_f(p)=E_p f+lnZ_f=H(p)+KL(p||q_f)≥H(p)`. For
  fixed f, `U_min(f)=min_{P_n}D_f≥min H`; minimizing over local f gives best
  upper envelope; only an explicit `D_f(p)<target` would be a counterexample.
  Local 1/2-body best n3 ≈4.5732 (full12),4.5829(ti1),4.6227(ti12),
  4.7107(ti2), all >ln49=3.891820298; at p_H every local class gives
  `D=ln343=5.83773045` gap ln7; n2 best 3.00189–4.58>floor2.594547;
  full12 tight at sparse p2(.56) `D=H=2.82645729` (above floor); p1³ D=H
  4.582913, p2⊗p1 4.354095, >ln49. No D<target; no counterexample; no lower
  certificate. Pod A w1 README explicitly corrects Pod A STATUS phrasing
  "inf U=ln49 squeeze" — maximizing U_min invalid, local min ≥target gives
  no proof.
- **m=4 quotient wildcard: actual 8 signed-permutation line orbits, not 5;
  6 theta-tight, not five.** Lines400, independent360, hit40; orbit sizes
  [24,32,32,32,48,48,48,96]; theta-tight `theta=θ(C7)^4/7=
  17.307456172184565`: [0,1,1,2] deg68, [0,1,2,3] deg80, [1,1,1,2] deg72,
  [1,1,1,3] deg78, [1,1,2,2] deg76, [1,1,2,3] deg80; non-tight
  [0,0,1,2] theta11.006915699, [0,1,1,3] theta16.576864043. Pod L w1
  orbit5 reported15.367024989 is theta' mislabel; w2/PodVw3/PodS w5 agree
  16.5768640. Pod S w3 and Pod L w5 analyzed only 5 A–E, missing tight
  [0,1,1,2] and 2 non-tight. **Exact α:** only non-tight type0 [0,0,1,2]
  α=10 HiGHS kOptimal1.3s witness valid (Pod L w4). Tight types not solved:
  Pod S w3 A_0123 time limit60s incumbent14 dual19 gap.357; Pod L w3
  [1,1,2,3] time limit120s incumbent15 dual−18 gap.2; Pod L w4 [0,1,1,2]
  time limit31.6s incumbent14 upper14.0?; no exact alpha for six tight
  types; **no α(Q_H²)≥300 or Θ(Q_H)=θ proof**. New finite lower: independent
  sets size15 verified in [1,1,1,2] and [1,1,2,3] (Pod L w5; w1 ILS also
  15 in multiple types), lifts105 in C7^4 verified, rate
  **105^{1/4}=3.2010858729436795**; other tested types size14 lift98
  rate3.1463462836. New finite C7 lower but **below carried lower
  3.2588407547461085**; no corridor movement/all-n theta proof.
- **n2 interval B&B wildcard: rigorous but far too weak; no certificate.**
  Pod A w2 exact rational KKT upper candidates (Phase11) and rational
  monotone box LB: entrywise nonnegative A=W_s⊗W_s, d=p−l, q≥lᵀAl+2min
  knapsack(Al). 60 nodes/s gives certified LB **1/16=.0625** only, gaps
  .028663/.029765/.030757 to candidates .091162998/.092265388/.093257070;
  naive box needs all49 coords shrunk, impractical exponential active dim.
  K1 brackets lower .09108036/.09195460/.092765173 with gaps
  8.26e−5/.000311/.000492; K1 .56/.58/DNN numeric not interval-certified;
  global n2 OPEN; no counterexample.
- **α(Q_H²)=21 carried exact finite**; no Pod L alpha claim change; α(G′)=20,
  no22-set; finite Θ(Q)≥√21=4.582575695, lift1029 rate3.1773805237,
  α(Q³)≥84, α(Q⁴)≥441, δ₂=.2283533875; θ(Q)=5.216754752740535 and Θ(C7)
  open; no asymptotic bound. No Pod T phase12; carried tensor unchanged.

## 1. Fourier-width details and refutations

DFT unnormalized; qξ=|p̂|²/Σ|p̂|²; H2(q)=−lnΣq²; target (n/3)ln7. Pod E
root: p1 n1 T5 exact H2q.78615230 vs .64863672; p2 n2 T21 1.80688767 vs
1.29727343; p1² 1.57230459 vs1.29727343; p1³ 2.35845689 vs ln7;
p1⊗p2 2.59303997 vs ln7; p1⁴3.144609 vs2.594547; p2²3.613775>2.594547.
Rényi sum holds e.g. p2 4.5688≥3.8918; p1 2.2521≥1.9459. Quartic ratios p1
.87152,p2 .60073,p1³.66196,p1⊗p2 .52355,LPvertex7 .35480; lower quartic
requires≥1. Tensor p1^⊗n refutes all n. Pod E w2 136 points: 56 cosets
equality, 80 random LP fail maxH2q2.923128; Pod E w4 70 unique LP all fail
maxH2q2.98210298/quartic ratio.3548029/norm.01361386≤1/49; 150 mixtures
74/220 fail; Pod A w3 120 random LP all R<1 plus explicit support125 vertex
R=.424600,H2q2.80251772,H2p4.39515891; sum7.1977≥ln3435.83773; residual
5.3e−12. Both quartics: upper from Rényi true; wildcard lower false. My
independent check matches p2/H/uniform.

## 2. Gibbs dual, m4 quotients, n2 B&B, alpha carried — details

Gibbs: D_f upper bound; see Pod A w1 README§1; local tests min U at n3
4.5732>ln49, at pH ln343 gap ln7; n2 min3.00189>floor; full12 at p2 .56
tight D=H; no D<target; no proof. m4: 8 orbits/6 tight; Pod S w3 5 reps
A–E [0123,1112,1113,1122,1123]; missing tight [0,1,1,2]; Pod L w5 tested
same5; no α(Q_H²) computation completed; no theta equality for non-tight;
alpha type0=10 exact; new lift105 rate3.201 below carried3.25884. n2 B&B
LB1/16 after60 nodes; K1 brackets/gaps as above; global open. α=21 carried
Phase9 independent validation (binary MILP kInfeasible204.55s/nodes18038,
w3 402.92s/17697,w1 247.42s/18038; max-a kOptimal a3; fixedW a1–3 all
kInfeasible); phase12 no change. Prior art: wildcard proposals only;
classical Rényi/Fourier uncertainty, Gibbs variational principle, copositive
K1/DNN internal, rational B&B standard; no new external hit. Hygiene:
Pod A w3 stale note corrected; Pod E root p1 target typo; Pod L w1 orbit5
theta mislabel; Pod S w3 wrote `.npy` binary outputs (A_*.npy,ind_*.npy)
and Pod L built `.bin` binaries in member dirs (aut_d4.bin,qgraph_m4.bin);
binary discipline flags; no `.npy` from me. Pod E root present; Pod A/L/S
root docs absent at final poll (worker reports present); no Pod T; no
pycache from me. **No complete proof; no corridor movement.**

## 6. Late root cross-check (16:56 ET) + Gibbs direction overclaim flag

Pod E root PHASE12_RESULTS appeared16:53:38, Pod A root PHASE12_RESULTS
16:53:53 (both appear at16:53:38/53 in poll). Pod E root matches Fourier-width
REFUTED all n via p1^⊗n; LP vertices fail; true collision open. Pod A root
matches Gibbs numerical tests, Fourier-width LP counterexample (notes w5
recompute differs R=.3722/H2q2.9342 vs w3 stored .4246/2.8025 from saved
vector; both R<1/H2q>ln7) and B&B LB1/16; no n2 global cert.

**Audit flag on Gibbs direction:** Pod A root §0 states "if inf over local f
equals ln49, that would certify minH=ln49 (squeeze)". That is still wrong in
the stated upper-bound framework: D_f(p)≥H(p), U_min(f)=min_pD_f≥minH; if
inf_local U=ln49 then minH≤ln49 (already known from p_H), not minH≥ln49.
Inf over all f equals minH, so local inf≥minH; finding a local f with
U<ln49 is counterexample; finding U=ln49 or >ln49 is no lower certificate.
Pod A w1 README§1 correctly says local min≥target gives no lower-bound
certificate; root's parenthetical squeeze sentence overclaims/sign-confuses
and must not be used. My candidate P12-GIBBS-VARIATIONAL-DUAL uses w1's
correct direction. bnb root says w5 reproduced LB=1/16/open boxes12 (worker
w2 had61 open at60 nodes); minor count/reproduction discrepancy not material
to LB=1/16 far below candidate. No complete Θ(C7) proof; no corridor move.
