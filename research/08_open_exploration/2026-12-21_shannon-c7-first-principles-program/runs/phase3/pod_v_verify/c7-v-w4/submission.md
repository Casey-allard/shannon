# c7-v-w4 — Phase-3 independent Q_H-focused audit (Pod L root + other phase3 pod material)

**Auditor:** `c7-pod-v/c7-v-w4` · **tree** `tree-6be26c8968d658d3` · **shared task** `task-65`
**Window:** 2026-12-21 14:17–14:30 EST. Write scope: `runs/phase3/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 19 candidates (`L3-01..L3-18`, `E3-01`).

## 0. FINAL ANSWER — any complete proof / equality / strict bound?

**NO.** Phase 3 produced **no complete proof**, **no equality** `Theta(Q)=theta(Q)`, and
**no strict upper bound** `Theta(Q)<theta(Q)` (nor `Theta(C7)<theta(C7)`) in the audited
Pod L/other phase-3 Q_H material. Corridor unchanged:
`3.2588407547461085 < Theta(C7) <= theta(C7)=3.3176672073940954`.
`Q_H` theta-tightness remains **OPEN**. Pod E phase3 is empty; TRMI(1/8) status is
unchanged from phase 2 (open; EOH not revived; weighted-C5 not revived).

**New rigorous finite progress (phase 3):**
- **`21 <= alpha(Q_H^2) <= 23`** (was `[20,27]` in phase 2; exact value open in `{21,22,23}`),
  equivalently **`alpha(G') in [20,22]`**.
  - Lower **21**: w1 verified 21-point independent set in Q² (G'-size 20 + fixed origin);
    I independently decoded the G' indices and checked 21 distinct points, 210 pairs,
    **0 conflicts**.
  - Upper **24**: w3 row-fibre lemma + 8-clique orbit (49 cliques, each vertex covered
    8 times; or 294 affine images coverage 48): `8|S|<=49*4=196 -> |S|<=24.5 -> <=24`.
    Independently verified by me (ω(Q)=8 by MILP + witness; affine group 294; coverage 48).
  - Upper **23**: Pod V `c7-v-w5` integer row-fibre ILP over **all 1379 maximal cliques**
    of Q (49 size-8 + 1330 size-7); LP max 24.5, integer max **23**; reproduced by Pod L
    lead and independently by me (Bron–Kerbosch 1379 cliques, all cliques & maximal;
    HiGHS ILP optimum 23, dual bound −23.000000000000252).
- **New verified lifts/codes (all exact zero-conflict, all below corridor):**
  - 21-set in Q² lifts to **1029-word code in C7^6**, rate `1029^{1/6}=3.177380523663`
    (improves phase-2 980-word/3.151647804529; still below B by .08146 and theta by .14029).
  - 84-set in Q³ (21×4) lifts to **28812-word code in C7^9**, rate
    `28812^{1/9}=3.129739248837` (improves phase-2 27440-word/3.112818433934).
  - `sqrt(21)=4.582575694956 <= Theta(Q) <= theta(Q)=5.216754752740535`;
    `alpha(Q^3)>=84`, rate `84^{1/3}=4.379519139888`; best all-n product rate `sqrt(21)`.
    Threshold to beat certified C7 checkpoint via lift `B^3/7~4.9438`; not reached.
- **Retraction:** Pod L lead's early `exact_alpha_q2_milp.{json,txt}` claimed objective 24
  / "alpha(Q²)=24" from a 24-point S. It had only 98 row/column fibre inequalities for the
  49 size-8 cliques and **no Q² conflict-edge constraints**; S has **76 conflicting pairs**
  and is not an independent set. **REFUTED and RETRACTED** at 14:22:47; JSON now
  `{RETRACTED:true, rigorous_interval:[21,23], do_not_cite:[...]}`. Objective 24 is only
  the fibre relaxation upper bound. Not a code and not a lower bound.
- **Conditional logic:** valid one-way `Theta(Q)=theta(Q) => Theta(C7)=theta` and valid
  contrapositive `Theta(C7)<theta => Theta(Q)<theta(Q)` (equiv. `Theta(Q)<=Theta(C7)^3/7`).
  The converse `Theta(C7)=theta => Theta(Q)=theta(Q)` is **not established**; nor is
  `Theta(Q)<theta(Q) => Theta(C7)<theta`. Final Pod L root P3-12 (updated 14:28:11) states
  one-way + contrapositive + "converse not established"; an earlier 14:27 draft had `<=>`
  and was corrected. Flag resolved.
- **No strict upper bound:** theta, Schrijver theta'(all powers), Delsarte LP equal theta(Q);
  fractional Haemers survey only `sqrt21 <= Theta(Q) <= H_f(Q)<=H(Q)<=49/8=6.125`,
  no `(n,d)` representation with `n/d<5.21675475` found (general d>=2/non-symmetric minrank
  open); θ(G') block SDP (27 PSD blocks, 42816 vars) unsolved; `omega(G')=64` gives
  fractional clique cover >=26.125>26.
- **Finite-level only:** `alpha(Q²)<=23<theta(Q²)=27.21453` gives `delta_2>=1-23/theta(Q)^2
  =0.15486>0` uniformly for independent sets in Q²; this does **not** imply
  `Theta(Q)<theta(Q)` because alpha is not submultiplicative. Root states this caveat.

## 1. Independent receipts (my scripts; `outputs/`)

| check | result | artifact |
|---|---|---|
| Build 20-set, 4-set, 80-set in Q²/Q; lifts | PASS: all independent; 980 words C7^6 and 27440 words C7^9, distinct, **0 conflicts**; rates 3.151647804529 and 3.112818433934 | `outputs/audit_lifts.out` |
| w1 phase3 21-set in Q² (G' indices decode) | PASS: 21 distinct, all pairs 0 conflicts | `outputs/audit_q2_21set.out` |
| 1029-word C7^6 lift of 21-set | PASS: 1029 distinct, 0 conflicts; rate 3.177380523663; minus B = −.0814602311; minus theta = −.1402866837 | `outputs/audit_lift1029.out` |
| 84-set Q³ and 28812-word C7^9 lift | PASS: 84 independent; 28812 distinct, 0 conflicts; rate 3.129739248837; minus B = −.1291015059 | `outputs/audit_lift28812.out` |
| w3 α(Q²)≤24 certificate | PASS: ω(Q)=8 (MILP) + clique witness; affine group 294; 294 images coverage 48 per vertex; 48·|S|≤1176 ⇒ |S|≤24 | `outputs/audit_alphaQ2_bound.out` |
| all-maximal-clique row-fibre ILP upper23 | PASS: 1379 cliques (49 size8 + 1330 size7), all cliques & maximal; ILP objective 23, dual −23.000000000000252; LP 24.49999999999999; returned m is 0/1 with 23 ones satisfying all 1379 constraints | `outputs/audit_alphaQ2_23.out` |
| Lead's exact-24 S | **REFUTED**: 24 distinct, **76 conflicts**; only 98 fibre constraints; retraction files & JSON confirmed | `submission.md` §3; lead `RETRACTED` files |
| Quotient reduction & logic | PASS: kernel H size7; 49 fibers size7; S=π(B3\{0}), |S|=26; B2 mod7 ⊂ S_H true; θ identities diff 0.0; valid one-way conditional only | `outputs/audit_reduction.out` |

Arithmetic: `B=3.2588407547461085`; `theta=3.3176672073940954`;
`theta(Q)=theta^3/7=5.216754752740535`; `theta(Q^2)=27.214530150240957`;
`sqrt21=4.58257569495584`; gaps `theta(Q)-sqrt21=0.634179057785`.

## 2. Verdict table (19 candidates)

VF = valid/proved fragment; C = conditional; R = refuted; O = overclaim; P = prior-art/compliance; OPEN.

| id | object | verdict |
|---|---|---|
| L3-01 | α(Q²)≥21 via w1 21-set | **VF exact verified** (independently 21 pts, 210 pairs, 0 conflicts) |
| L3-02 | α(Q²)≤24 via row-fibre + 8-clique orbit | **VF proved/computer-assisted** (independently verified; superseded by 23) |
| L3-03 | α(Q²)≤23 via all-1379-maximal-clique row-fibre integer LP | **VF exact integer upper-bound certificate** (independently reproduced; new) |
| L3-04 | final interval 21≤α(Q²)≤23; α(G')∈[20,22]; Θ(Q)∈[√21,θ_Q]; exact open | **VF rigorous finite bracket / OPEN asymptotic** |
| L3-05 | lead exact-24 MILP claim | **REFUTED / RETRACTED** (S 76 conflicts; relaxation only; JSON RETRACTED) |
| L3-06 | 1029-word C7^6 lift (21-set) | **VF exact verified code lift**; rate 3.17738<B; best Q_H-derived only |
| L3-07 | 84-set Q³ / 28812-word C7^9 lift / √21 all-n | **VF exact verified lower bounds** (all below B/θ) |
| L3-08 | exact-search negative status (B&B/ILS/ILPs/LP24/Delsarte timeout) | **VALID negative search / honest open** |
| L3-09 | G' structure (1672/444588, 45 orbits, K72, 42816 pairs, ω=64, θ(G') bounds) | **VF computer-assisted structure + OPEN θ(G')** |
| L3-10 | no strict multiplicative upper; fractional Haemers √21≤Θ(Q)≤H_f≤6.125; θ(G')<26 not proven | **VALID negative / conditional, open** |
| L3-11 | finite-level δ₂≥1−23/θ(Q)²=0.15486>0 | **VALID finite-level statement / OPEN asymptotic** (not a Θ upper bound) |
| L3-12 | conditional theorem one-way + contrapositive; earlier `<=>` corrected; converse not established | **VALID conditional + corrected wording** |
| L3-13 | quotient reduction κernel/fibers/B2⊂S_H/lifts | **VF proved structural reduction** |
| L3-14 | overall Pod L phase3: [21,23], no Theta decision, corridor unchanged | **OPEN / honest negative** |
| E3-01 | Pod E phase3 directory empty; TRMI/EOH unchanged (TRMI open, EOH not revived) | **PRIOR_ART / compliance** |
| L3-15 | weighted-C5 not revived; finite-only caveat explicit; EOH untouched | **COMPLIANCE confirmed** |
| L3-16 | other Pod V phase3 Q_H material (c7-v-w5 upper23; c7-v-w1/w2/w3 audits) | **VALID corroboration** (upper23 independently confirmed) |
| L3-17 | final Pod L root/doc completeness; retraction recorded; P3-12 corrected | **VALID root completeness** (minor stale worker [21,24] only, superseded) |
| L3-18 | **FINAL: no complete proof, no equality, no strict upper bound** | **OPEN / explicit NO complete proof** |

## 3. Key audit findings / corrections

1. **Upper 23 is rigorous and new.** For independent S⊂Q², row counts m_x=|S_x| ∈{0..4}
   satisfy Σ_{x∈C}m_x≤4 for every clique C of Q. Also for maximal cliques suffice since
   nonnegative m and every clique extends to a maximal one. Independent Bron–Kerbosch on
   49-vertex Q gives 1379 maximal cliques (49 size8, 1330 size7), all cliques and maximal.
   Maximising Σm_x over integer m∈[0,4] gives **23** (HiGHS optimal, dual −23), LP 24.5.
   Any code gives feasible m, so α(Q²)≤23. I independently reproduced every step.
2. **Upper 24 is valid but weaker.** w3's orbit of one 8-clique: 49 distinct cliques,
   each vertex covered 8 times (294 affine images with multiplicity, coverage 48).
   `8|S|≤196 ⇒ |S|≤24`. My independent MILP ω(Q)=8 and explicit witness confirm.
3. **Lower 21 is valid and new.** Decoded w1's G' set through `allowed`: 21 distinct Q²
   points, all 210 pairs nonconflicting. w4/lead/Pod V agree. This supersedes 20.
4. **Lead's exact-24 artifact is invalid.** The model had 98 constraints = row/column
   sums over the 49 size-8 cliques only (no edge constraints); reported S has 76 conflicts
   (e.g. points `[0,3,1,0]` and `[3,0,5,5]`). Its objective 24 equals the fibre relaxation
   upper bound. It cannot prove lower 24 (which is false given valid upper23) and is not a
   code. Lead retracted 14:22:47; JSON/RETRACTED text verified; final root does not cite it
   as a bound.
5. **New lifts verified with exact coordinates.**
   - For H=<(1,2,3)>, π(x0,x1,x2)=(x1−2x0, x2−3x0). Preimage of u=(u0,u1) is
     `{(t,u0+2t,u1+3t): t∈Z7}`. Lift each Q coordinate, concatenate.
   - 20-set → 980 words C7^6, zero conflicts, rate 3.151647804529.
   - 21-set → 1029 words C7^6, zero conflicts, rate 3.177380523663; improves 980 lift;
     still below B by .08146 and below theta by .14029; best Q_H-derived only.
   - 80-set (20×4) → 27440 words C7^9, zero conflicts, rate 3.112818433934.
   - 84-set (21×4) → 28812 words C7^9, zero conflicts, rate 3.129739248837.
   All C7 lifts are below certified checkpoint B; **no corridor improvement**.
6. **No strict upper bound found.** theta/theta'/Delsarte equal theta(Q); fractional
   Haemers only gives interval [sqrt21,6.125] (no representation below 5.21675); theta(G')
   exact not solved; ω(G')=64 blocks a fractional clique cover <26; `θ(Q²)=27.2145` is
   finite-level. Paths to Theta(Q)<theta(Q) remain open.
7. **Conditional theorem wording.** Valid: `Theta(Q)=theta(Q) ⇒ Theta(C7)=theta`
   (because Theta(C7)≥(7Theta(Q))^{1/3}=theta), equivalently contrapositive
   `Theta(C7)<theta ⇒ Theta(Q)≤Theta(C7)^3/7<theta(Q)`. Invalid/unproved converses:
   `Theta(C7)=theta ⇒ Theta(Q)=theta(Q)`, and `Theta(Q)<theta(Q) ⇒ Theta(C7)<theta`.
   Earlier Pod L draft (14:27) wrote `⇔`; final root updated 14:28:11 has P3-12 one-way
   with "converse not established". My `audit_reduction` independently checks algebra.
8. **Finite-level caveat explicit.** `α(Q²)≤23<theta(Q²)` gives uniform finite defect
   `δ₂≥1−23/27.21453=0.15486`, but does not prove `Theta(Q)<theta(Q)`; alpha is not
   submultiplicative and larger powers may delocalize. Root says this.
9. **Compliance.** Weighted-C5 remains NOT A PROOF ROUTE (PV-CORR-WC5-01); not revived in
   Pod L phase3. No EOH revival. No finite-only Theta claim. Pod E phase3 directory empty;
   TRMI(1/8) remains open as in phase 2 (RENYI(3/2) unproved; K1 n=2 rational lower bound
   .092765173 gap .527%, no global cert; EOH out of scope).
10. **Doc staleness only.** w2 phase3 README still prints `[21,24]` and attributes
    G'≤23/row-fibre to w3 with Q²≤24 (final bounds `[21,23]`, `α(G')∈[20,22]`); root
    14:28 report is authoritative and notes supersession. No claim conflict.

## 4. Coverage
Polled phase3 dirs 14:17–14:30; Pod L final root `PHASE3_RESULTS.md` 14:28:11, `BLOCKER.md`,
`LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, lead README and w1/w2/w3/w4/w5
README/submissions present by ~14:28; Pod E phase3 empty throughout. Other phase3 Pod V
Q_H material inspected. Content later than 14:30 not audited.
