# c7-v-w1 — Phase-9 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 9. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-95. **Write scope:** only
`runs/phase9/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase8_baseline.md`, `submission_phase8_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(Q_H²)=21 EXACT (independently reproduced; α(G′)=20 per Pod L finite
relation); no size-22 code.** Finite only: Θ(Q)≥√21 finite, θ(Q)=5.21675
unchanged, no Θ(C7) bound. Θ(Q_H)=θ(Q_H) equality/theta-tightness OPEN.

## 1. Entropy-floor / weak-TRMI status (no proof, no counterexample)

* Pod E Phase9: no proof of H≥(17/16)L_n, collision ||p||²≤m^{17/16}, or any
  H≥L_n+cn (c>0); no certified-global counterexample. Tightest u1 hyperplane
  n3 c=.0980115451, gap17+.06917303; outside crystals min c=.0698886.
* Pod E w2 vertex search n1=7,n2=825 unique,n3 extra149: 0 violations;
  n2 maxnorm2 .061334<target .0746797, minH2.89899>floor2.59455; n3
  maxnorm2=1/49 target equality, minH=2ln7.
* PZ second-moment (Pod E w1/w3): PZ bound ≤target17 for 16/16 tested points,
  trivial mean-only 11/16; sufficient lemma E_q[a²]≤μ²/(1−m_n^{1/16})
  unproved; no universal E2 bound; PZ alone fails strong floor bound on3/16
  though actual qx passes; p1 E2 threshold exception retained. Candidate only.
* Pod S: no proof/no certified counterexample n≤4; n1 analytic bound
  (1+2u1²)/7=.2308510081<7^{-2/3}=.2732758833; n2 1500 vertices maxcollision
  .0631731563<target .0746797084, minH2.8465343; n4 target7^{-8/3}=
  .00557705884; n2 relaxations ~.0908 too weak; SOS degree-2 obstruction;
  w5 audit pass true, discrepancies[], 13 checks. Hyperplane p_H norm²1/49,
  H=ln49 exact equality.
* Carried conditional weak-TRMI: intervals consistent, all conditional
  upper<θ; boundary β≤.093411091947; linear-K ratio≥.0817265571; ratio→0
  impossible linear, nonlinear open. No new proof.

## 2. Q_H histogram / max-twos — independently confirmed

Own `scripts/audit_histogram_phase9.py` → `outputs/histogram_phase9_audit.json`:
* known90 a histogram `{0:84,1:3,2:1,3:2}` recomputed; all entries∈{0,1,2},
  sums22, all1379 clique sums≤4; bad_indices[].
* Own W-orbit counts under stabilizer0: a1=1,a2=10,a3=198; Phase8 fixedW
  statuses: a1 1/1, a2 10/10, a3 198/198 all `HighsModelStatus.kInfeasible`
  (max times6.2s,2.8s,1.2s; any_valid false). Covers all a=1,2,3 patterns
  (198 stab0 reps redundant over full70 triple orbits but cover all).
* Own independent HiGHS MILP (own 1379 cliques; binary u,w; m=u+w; w≤u;
  sum22; clique≤4; maxΣw; time_limit300): **kOptimal, 60.88s, max_a=3,
  valid witness counts {0:30,1:16,2:3}** ⇒ a≥4 infeasible.
* Own check m0≥3 (m∈[0,4], sum22, cliques) infeasible + Q_H vertex-transitive
  ⇒ no row m≥3 ⇒ entries∈{0,1,2} exhaustive; a=#{m_x=2}. Combined with
  a1-3 infeasible ⇒ **only a=0 binary remained** (known84 binary orbits).
* No gap in Pod L w4 "70 orbits" note: full-Aut triples; lead 198 stab0 reps cover.
* **Own independent binary a=0 normalized MILP (own Q_H; own cliques1379;
  own Aut294; own normalized known binary images/cuts6763; 49 binary vars,
  sum22, u0=1,u1=0, clique≤4, 6763 cuts) returned HighsModelStatus.kInfeasible,
  time430.40s, nodes16511, primal0, dual0, has_x=false** — genuine
  infeasibility, not timeout; matches Pod L w1 kInfeasible247.4s/nodes18038.
  Receipts outputs/binary_a0_independent_result.json/.log.
* WLOG u0=1,u1=0 verified: |U|22 not divisible7 ⇒ some x∈U has x+e1∉U;
  translate x→0. Own normalized count6763 matches; all cuts binary sum22
  known images; no unsafe/missing cut. Own m0≥3 infeasible receipt
  outputs/m_ge3_infeasible_audit.json.
* Hence no size-22 row-fibre pattern; carried verified21-set gives
  **α(Q_H²)=21 exactly; α(G′)=20 per Pod L finite relation.** All known90
  lifts UNSAT carried audited. No 22-set.

## 3. Receipts

`outputs/selftest_phase9.json`, `outputs/phase9_claim_audit.json`,
`outputs/histogram_phase9_audit.json`, `outputs/entropy_floor_phase9_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.
