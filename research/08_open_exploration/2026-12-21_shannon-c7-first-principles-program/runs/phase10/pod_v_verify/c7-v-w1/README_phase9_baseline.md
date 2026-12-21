# c7-v-w1 — Phase-9 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 9 (goal round 8), shared task-95,
tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase9/pod_v_verify/c7-v-w1/`; phase0–8 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase8_baseline.md`, `submission_phase8_baseline.md`;
phase8 hash baseline `outputs/phase8_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-9 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.

**MAJOR EXACT PHASE-9 RESULT (independently reproduced): α(Q_H²)=21 exactly,
α(G′)=20 per Pod L's finite relation. No size-22 code exists (computer-assisted
MILP certificate chain independently confirmed; lower bound21 carried
verified). This is a finite exact value only: Θ(Q)≥√21 finite, θ(Q)=5.21675
unchanged, and no Θ(C7) bound follows. No finite-only number promoted to Θ.**

Phase-9 results:
* **Entropy floor/collision bound still UNPROVED; no certified counterexample.**
  Pod E: no proof of `H≥(17/16)L_n`, `||p||²≤m_n^{17/16}`, or any `H≥L_n+cn`
  (c>0); w2 vertex searches n1=7, n2=825 unique, n3 extra=149: 0 violations;
  w3 PZ second-moment sufficient lemma only tested on 16 candidates (PZ bound
  ≤target17 16/16; trivial mean-only 11/16), unproved; Pod S: no proof/no
  counterexample n≤4; n2 global relaxations ~0.0908 too weak vs target
  .07468; n1 analytic bound exact; Pod S w5 audit PASS (13 checks, 0
  discrepancies). Exact reductions PZ/two-moment not universal certificates.
* **Pod L nonbinary row-fibre patterns eliminated exactly, independently
  confirmed.** Own histogram recomputation: known90 a={0:84,1:3,2:1,3:2}, all
  valid. Own HiGHS MILP (independent formulation/clique list) on
  max a=Σw, m_i=u_i+w_i∈{0,1,2}, w_i≤u_i, sum22, all1379 cliques≤4:
  **status kOptimal, time60.88s, max_a=3, valid witness counts {0:30,1:16,2:3}**
  ⇒ a≥4 infeasible. Own check m0≥3 infeasible + vertex transitivity ⇒ no row
  m≥3 ⇒ entries∈{0,1,2}. Own W-orbit counts under stabilizer of0: a1=1,
  a2=10, a3=198; Phase8 fixedW outputs all kInfeasible (1/1,10/10,198/198;
  max times6.2s,2.8s,1.2s; any_valid false). Hence **only a=0 binary size-22
  patterns remain** (84 known binary orbits). No 22-set; no exact α=21 proof.
* **α(Q_H²)=21 EXACT (independently confirmed; updates earlier timeout snapshot).**
  Own full binary a=0 normalized MILP (own Q_H, own 1379 cliques, own
  Aut(Q_H)294, own 6763 normalized cuts, 8143 rows/49 cols) returned
  **HighsModelStatus.kInfeasible, time430.40s, nodes16511, has_x=false**
  (genuine infeasible, not timeout; matches Pod L w1 kInfeasible247.4s,
  nodes18038). Combined with own max_a=kOptimal3 (60.88s), own m0≥3
  Infeasible (⇒ entries≤2 by vertex transitivity), own W-orbit counts
  1/10/198 and fixedW a1-3 all kInfeasible, no size-22 row-fibre pattern
  exists. Lower bound21-set carried verified ⇒ **α(Q_H²)=21 exactly;
  α(G′)=20 per Pod L finite relation.** All known90 lifts UNSAT carried;
  no 22-set. Θ(Q)≥√21=4.5826 finite only; θ(Q)=5.21675 unchanged; no Θ(C7)
  bound/equality/strict asymptotic claim.

---

## 2. Independent histogram / max-twos audit

`scripts/audit_histogram_phase9.py` → `outputs/histogram_phase9_audit.json`.

* Own Q_H built (shannon_calib.quotient), own 1379 maximal cliques via
  Bron–Kerbosch; known90: num90, a histogram `{0:84,1:3,2:1,3:2}`,
  bad_indices[], all valid (sum22, entries0..2, all clique sums≤4).
* **Fixed-histogram statuses independently read:** a1 (1 entry) all
  kInfeasible max time6.2s; a2 (10) all kInfeasible max2.8s; a3 (198) all
  kInfeasible max1.2s; any_valid=False. Own W-orbit enumeration under
  stab0(order6): reps a1=1 covered1; a2=10 covered48 subsets; a3=198 covered
  1128 subsets. (Full Aut(Q) has 70 triple orbits; the 198 stab0 W reps are
  redundant over full orbits but cover every triple after translating a
  doubled row to0.) So all a=1,2,3 fixed-histogram cases are infeasible.
* **Own max-a MILP** (variables u_i,w_i∈{0,1}; objective −Σw; clique rows
  Σ(u+w)≤4; w_i≤u_i; Σ(u+w)=22; time_limit300; mip_rel_gap0):
  **HighsModelStatus.kOptimal, time60.88s, has_x true, max_a=3, valid true,
  witness counts {0:30,1:16,2:3}.** Entirely own run/code, not Pod L's.
  a≥4 infeasible. Fixed m_i≤2 is justified separately: own MILP with m0∈{3,4},
  m_i∈[0,4] (clique rows, sum22) returned Infeasible; Q_H is vertex-transitive
  by translations, so no row can have m_x≥3. Thus a=#{x:m_x=2} exhausts all
  row-fibre patterns, and formulation w_i=1⇔m_i=2 is exact.
* Combined: a≤3 and a=1,2,3 infeasible ⇒ **only a=0 binary remains.**
  Phase8 Pod L w4 note "70 orbits" refers full-Aut triple orbits; lead fixedW
  list's 198 stab0 reps cover them (our counts agree). No gap.
* Binary a=0 runs: w4 `phase9_final.json` completed:false, new_count0,
  any_lift_sat false, binary runs root kTimeLimit90.5s, branches u2=0,u3=0
  kTimeLimit27.1s, u2=0,u3=1 kTimeLimit26.8s, u2=1,u3=0 kTimeLimit26.1s,
  u2=1,u3=1 started/killed no result; w1 `p9_log_300s_partial` no status2;
  lead binary_u0u1_result kTimeLimit85.1s; w5 3 random-objective binary trials
  all6s time limits no primal solution, no new binary support. **No α=21
  proof; interval [21,22].**

### Own binary a=0 infeasibility (exact α(Q²)=21 confirmation)
After max a≤3 and a1-3 infeasible, only binary a=0 remained. Own script
`scripts/audit_binary_a0_phase9.py` (own Q_H, own cliques1379, own linear
stabilizers6 × translations49=294, own binary orbits84, own normalized
images/cuts6763) built 49 binary vars, sum=22, u0=1,u1=0, 1379 clique rows≤4,
6763 cuts `sum_{i∈im}u_i≤21` for all known normalized binary images. HiGHS:
**kInfeasible, time430.40s, nodes16511, primal0, dual0, has_x false**.
Receipts `outputs/binary_a0_independent_result.json`, `.log`. WLOG valid:
|U|=22 not divisible7 ⇒ some x∈U has x+e1∉U for generator index1; translate
x→0. Own normalized count6763 matches Pod L; all cuts binary sum22 known
images, no missing/unsafe/extra cut. Own m0≥3 MILP infeasible receipt
`outputs/m_ge3_infeasible_audit.json`. Lower bound21 carried. Therefore
**α(Q_H²)=21 exact; α(G′)=20 per Pod L finite relation.** Finite only; no
Theta improvement; corridor unchanged.

---

## 3. Entropy floor / collision / PZ audit

`scripts/audit_entropy_floor_phase9.py` →
`outputs/entropy_floor_phase9_audit.json`.

* Pod E Phase9 bottom line (PHASE9_RESULTS.md): **no proof** of entropy-gap
  H≥(17/16)L_n, collision ||p||²≤m^{17/16}, any H≥L_n+cn c>0; **no
  certified-global counterexample**. Tightest remains u1 hyperplane n=3
  c=.0980115451, gap17+.06917303. Outside-window n2 crystals min c=.0698886
  at s=.95 etc.
* Pod E w2 vertex search: n1 count7 maxnorm2=.2308510081 target .2732758833;
  n2 unique825, violations0, maxnorm2=.0613341677<target .0746797084,
  minH2.8989935>floor2.5945469; n3 extra149, violations0, maxnorm2=
  .0204081633 (=target1/49), minH3.8918203 (=floor2ln7). No violation.
* Pod E w1 second moment/PZ: PZ bound (16 rows) passes target17 16/16;
  trivial mean-only passes 11/16 (fails n3 s=.56,.58,.6,S62,S65); Pod E
  correction retained: p1 u1 has E2_actual .234113>threshold .054809 though
  PZ/LP qx bound passes; no universal E[a²] bound. w3 sufficient lemma
  E_q[a²]≤μ²/(1−m_n^{1/16}) unproved; PZ alone does not prove strong
  H≥(2/3)nln7 floor (passes13/16 as bound, fails p*,S62,S65 bounds though
  actual qx passes).
* Pod S: no proof/no certified counterexample n≤4. Own target check:
  n1 analytic bound (1+2u1²)/7=.2308510081<7^{-2/3}=.2732758833;
  n2 target7^{-4/3}=.0746797084, sampled best maxcollision .0631731563/
  minH2.8465343; n4 target7^{-8/3}=.0055770588 corrected (not .00557706?);
  n2 relaxations level-1 SDP .0908520, autocorr LP .09085197, pair maj
  .0907953 all >target (too weak, no global certificate); SOS degree-2
  obstruction (ker A negative directions) recorded; Pod S w5 audit pass true,
  discrepancies[], 13 checks. Hyperplane p_H exact equality norm²1/49,
  H=ln49=2ln7; vertex rank49; coset mixtures pass.
* Phase8 carried conditional weak-TRMI: rigorous conditional integration
  intervals (β=1/16,1/32,.05,.09,.081732,.005) all conditional upper<θ,
  verified consistent; boundary caps β≤.093411091947; linear-K ratio
  ≥.0817265571; positive β unproved, ratio→0 nonlinear open. No new proof.

---

## 4. Files / receipts

```
c7-v-w1/
├── README.md, README_phase8_baseline.md, submission.md,
│   submission_phase8_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase9.py, audit_phase9_claims.py,
│           audit_histogram_phase9.py, audit_entropy_floor_phase9.py,
│           audit_entropy_floor_phase8.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py
└── outputs/ selftest_phase9.json/txt, phase9_claim_audit.json/txt,
    histogram_phase9_audit.json/txt, entropy_floor_phase9_audit.json/txt,
    entropy_floor_phase8_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase8_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof of Θ(C7)/equality/strict asymptotic bound.
Entropy floors and positive weak-TRMI β remain unproved with no certified
counterexample; PZ second-moment is a candidate sufficient lemma only,
unproved. **α(Q_H²)=21 exactly (α(G′)=20 per Pod L finite relation) is now
independently confirmed**: own max_a=kOptimal3 (a≥4 infeasible), own m0≥3
infeasible (entries≤2), fixedW a1-3 all infeasible, own normalized binary
a=0 MILP kInfeasible430.4s nodes16511 has_x false; lower21-set carried
verified. No size-22 code. Finite exact α only; no Θ(C7) bound; θ(Q)=5.21675
unchanged; corridor unchanged.
