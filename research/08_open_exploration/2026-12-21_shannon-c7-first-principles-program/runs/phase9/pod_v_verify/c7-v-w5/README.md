# c7-v-w5 (Phase 9) — entropy/collision floors, cap-defect relaxation, Q_H histogram / max-a / fixed-W / binary a=0 audit

| Field | Value |
| :--- | :--- |
| Agent | `c7-v-w5`, direct worker of Pod V (`c7-pod-v`) |
| Tree / shared task | `tree-6be26c8968d658d3` / `task-95` |
| Write scope ONLY | `runs/phase9/pod_v_verify/c7-v-w5/` (phase0–8 read-only) |
| Status | FINAL (16:07 ET); phase9 dirs Pod E/L/S/V present; **no Pod T phase9 dir at poll**; Pod S root PHASE9_RESULTS appeared 16:05:27; Pod E/L root results docs absent at final poll |

Deliverables: `README.md`, `submission.json`/`submission.md` (7 candidates),
`scripts/{common.py,prior_art_phase9.py,u1_face_checks.py (phase8 copy not here),audit_max_twos.py,audit_fixedW.py,build_submission.py}`,
`outputs/` (`prior_art_phase9.txt`, `qh_histogram_audit.txt`,
`qh_w_orbit_counts.txt`, `audit_max_twos.json/.log`, `audit_fixedW_a{1,2,3}.json/.log`,
`known_union_all.json`, `cap_defect_check.txt`). Pinned env; only in-scope
writes; no git/installs/pycache; no background jobs left.

## 0. Bottom line

- **No complete proof; corridor unchanged.**
- **u1-face entropy/norm floors:** no proof, no counterexample. Phase9 Pod S/E
  samples n≤3/structured n=4 all pass; n2 moment SDP `.09085203`,
  autocorrelation LP `.09085197`, pair-majorization `.09079528` all exceed
  target `.074679708` (too weak). Hyperplane p_H n3 attains equality
  `||p||²=1/49=.0204081633`, `H=ln49=3.8918202981`.
- **Cap-defect example is a relaxation counterexample only.** n3 support49,
  36 atoms at `m=θ^{−3}=.0273842934`, one atom `.0141654368`, 12→0 has
  `H=3.6071230179 < ln49=3.8918202981`; max weight=m cap. I independently
  recomputed H. **It is NOT in P_n** (does not satisfy Fourier zeros) and is
  not a global minimizer; it refutes only "support≥49 + cap `p≤m` ⇒ entropy
  floor". Also `H≤ln T`, so a support *lower* bound gives the wrong entropy
  direction; box-kernel identity gives only `||p||²≥5^{−n}` (wrong direction).
  Pod E w3 labels this correctly; citing it as an actual u1-face counterexample
  would be OVERCLAIM.
- **Second-moment/PZ:** `q_x=Pr_q[a=0]≤1−μ²/E2` proved; passes the
  `q_x≤m_n^{1/16}` test at all16 tested window points (mean-only `q_x≤1−Λ`
  fails5); sufficient lemma `E2≤(nΛ)²/(1−m_n^{1/16})` is unproved; PZ alone
  is not enough for the stronger `(2/3)n ln7` floor (13/16 as bound, fails
  p*,S62,S65 though actual qx passes). No counterexample; no all-n proof.
- **Q_H histogram — main Phase9 result independently CONFIRMED:**
  - Known90 histogram `a=#{m_x=2}`: **{0:84, 1:3, 2:1, 3:2}**; all reps
    sum22, entries0..2; orbit_sizes sum23912.
  - **max-a MILP:** I rebuilt the model independently from `max_cliques.txt`
    (1379 cliques, known90 all clique-feasible): binary u=1[m≥1], w=1[m=2],
    m=u+w, w≤u, sum m=22, clique rows Σ_C m≤4, maximize Σw. HiGHS
    **kOptimal in50.55s, max_a=3**, valid witness counts {0:30,1:16,2:3}.
    Pod L w3 original kOptimal84.9s; Pod L lead independent kOptimal91.7s.
    ⇒ **no a≥4 row-fibre pattern**; no missed a≥4 counterexample.
  - **fixed a=1,2,3:** Aut order294, Stab(0) order6; W-support orbit reps
    `1,10,198` verified; I independently reran copied fixedW MILP (same
    cliques/known90, OUT redirected): **a1 1/1, a2 10/10, a3 198/198 all
    kInfeasible**, 0 feasible. Same row-fibre class; W normalization valid;
    cuts safe (all u fixed cardinality22−a, cannot cut a distinct superset).
    ⇒ **all nonbinary a≥1 row-fibre patterns excluded**. Only binary `a=0`
    remains.
  - **binary a=0 open:** lead MILP u0=1,u1=0,84 orbits,6763 cuts:
    `HighsModelStatus.kTimeLimit`85.1s; w4 root+branches kTimeLimit26–27s;
    w1 B&B incomplete; no new binary orbit; no22-set/lift SAT.
    **α(Q_H²) remains rigorously in {21,22}; no α=21 proof; interval unchanged.**
- **Pod T phase9 absent** at poll; carried tensor status unchanged.
- **Hygiene:** Pod S lead wrote binary `n3_best_sparse.npy` phase9 (plus
  phase8 .npy flags); binary `.npy` discipline violation, not used by me.
  Pod E w3 correctly labels cap-defect/entropy direction. Pod S root matches
  my findings. No overclaim in Pod L max-a/fixedW/binary outputs; all explicit
  kOptimal/kTimeLimit/open.

## 1. u1-face floors — phase9 evidence

P_n=kerR_n∩Δ; affine dims2,24,218; vertex criterion support T≤5^n, box
characters independent, unique positive solution; entropy concave min at a
vertex; nonlinear vertices exist p1 T5 H1.527638<ln5, p2 T21 H2.846534<ln21.
Targets n1 norm.273275883/H1.29727343; n2 .074679708/2.59454687; n3
1/49=.0204081633/ln49=3.89182030; n4 .00557705884/5.18909373.
Phase9 no violations: Pod S w5 n2 250 LP maxcollision.0613628/minH2.9121; Pod S
w2 n2 300 vertices maxcollision.0613342/H2.9022, n3 13 collision-ascent starts
best1/49 Hln49 at p_H; Pod S lead n3 60 sparse LP support125 minH4.452426/
maxcollision.0141511; Pod E w4 n2 FISTA s=.5552–.60 all margins positive,
300 mixtures minH4.4801 min gap17 .657416; my phase8 independent LP/FW (n1
maxnorm².230851/minH1.527638; n2 maxnorm².061394<.074680/minH2.88387; n3
maxnorm²1/49,Hln49; 0 violations). n4 structured products pass; n4 full face
dim1776 not enumerated. n2 relaxations above target; no proof. s>u1 not
attempted.

## 2. Cap-defect counterexample (relaxation only)

Pod E w3 `01_face_vertex_structure.json`; my independent
`outputs/cap_defect_check.txt`: m=θ^{−3}=.02738429342151754, q=36, rem=
1−36m=.014165436825368527, 12 atoms→0+; sum1, max weight=m cap;
H=−(36m ln m+rem ln rem)=3.6071230178775004 < floor3.8918202981106265 by
.2846972802. Not in P3; not global minimizer. Refutes only support+cap
sufficiency. Entropy direction correction valid: H≤ln T; support lower bound
is not entropy lower bound; nonuniform p1,p2 have H<lnT; box kernel gives
only lower norm bound5^{−n}. No overclaim in w3.

## 3. Second-moment/PZ

μ=E_q[a]=nΛ, E2=E_q[a²]; a≥0 integer ⇒ P(a>0)≥μ²/E2 ⇒
q_x=Pr_q[a=0]≤1−μ²/E2. Trivial a²≤na gives mean-only qx≤1−Λ; fails S62/S65
etc (5 of16). Pod E w3 16 window points: PZ/LP pass `qx≤m_n^{1/16}` all16,
incl hyperplane qx.74525068≤.79862674. PZ for stronger `(2/3)nln7` target
passes13/16; fails p*,S62,S65 as bound though actual qx passes (margin
positive). Universal improved E2 bound unproved; Var≤n²Λ(1−Λ) is trivial
a≤n. Sufficient lemma `E2≤(nΛ)²/(1−m_n^{1/16})` would give qx≤m^{1/16}⇒
H2≥17/16L⇒TRMI(1/16)⇒conditional Theta≤3.3141480544. Unproved; no
counterexample among tested.

## 4. Q_H histogram, max-a, fixed a=1,2,3, binary a=0

Model: m∈{0,1,2}^49, sum22, all1379 maximal-clique sums≤4 (49 size8+1330
size7). Known90 a histogram {0:84,1:3,2:1,3:2}; orbit_sizes sum23912
{294:73,147:16,98:1}. W-support orbits under Stab0: a1=1,a2=10,a3=198
(my `qh_w_orbit_counts.txt`; phase8 w4 noted k=3 has70 triple orbits while198
W reps cover all with redundancy).

**max-a independent:** `scripts/audit_max_twos.py` built from
`max_cliques.txt`; known90 all clique-feasible printed; variables u_i,w_i
binary; m=u+w; w≤u; sum(u+w)=22; rows C: u(C)+w(C)≤4; objective Σw.
HiGHS kOptimal50.55s max_a3 witness_valid; output audit_max_twos.json/.log.
w3 original kOptimal84.9s; lead verify_max_a kOptimal91.7s. ⇒ no a≥4.
Model sanity: w≤u means m=2⇒u=w=1, m=1⇒u=1,w=0, m=0 both0; sum and clique
rows exact row-fibre constraints; maximizing Σw=max a; exact MILP optimum
kOptimal, gap0. No missed a≥4 pattern.

**fixed a=1,2,3 independent:** `scripts/audit_fixedW.py` copies p8_fixedW logic
with OUT redirected to phase9 scope; reads same build_cuts/cliques/known90.
For each W orbit rep (doubled-row support), fix u=1 on W, sum u=22−a, clique
rows u(C)≤4−|W∩C|, no-good cuts for known same-a image supports with W.
a1 entries1 all kInfeasible; a2 10 all kInfeasible; a3 198 all kInfeasible;
0 feasible. No-good cuts safe: all u have fixed cardinality22−a, so a
distinct feasible u cannot properly contain known u. W normalization: any
W nonempty, Aut(Q) transitive on vertices (Stab(0)=6, |Aut|=294),
remaining W modulo Stab0 enumerated; counts1,10,198 match files.
**Combined ⇒ all nonbinary a≥1 excluded.** Binary a=0 remains; known84
binary orbits, raw binary images22589 per w3 README.

**binary a=0 / alpha:** lead p9_binary.py a=0,u0=1,u1=0,84 known orbits,6763
cuts: kTimeLimit85.1s no x; w4 root kTimeLimit26.8s and branches00,01,10
kTimeLimit~26–27s, fourth killed, no solution; w1 B&B incomplete; w4
phase9_final completed false,new_orbits[],new_count0,certified[21,22].
Normalization u0=1,u1=0 valid: |U|=22 not divisible by7 so some x∈U has
x+e1∉U; translate x→0 (vertex1=(0,1)). No new binary orbit, no22-set, no
alpha=21 proof. Any alpha=21 claim from timeouts/max-a/fixedW would be
OVERCLAIM; none made. α(Q_H²)∈{21,22}; θ-tightness open.

## 5. Prior art, hygiene, bottom line

Prior: u1-face entropy/vertex/PZ internal Pod E/S phase0-9; Alon–Füredi/
Jamison–Brouwer–Schrijver classical; Q_H histogram/row-fibre reduction and
max-a MILP internal Pod L phase8/9; no new external prior hit found.
Hygiene: Pod S lead `pod_s_spectral/lead/outputs/n3_best_sparse.npy`
(phase9) binary `.npy` violation (phase8 lead .npy flags carried); Pod E w3
cap-defect correctly scoped; w3 01_face_vertex_structure `H_below_floor:true`
is cap-defect NOT face; max-a agreement w3/lead/me; binary timeouts honestly
labelled; Pod S root PHASE9_RESULTS15:05:27 matches; Pod E/L root results
docs absent at final poll; no Pod T phase9 dir. No pycache from me.
**No complete proof; no new counterexample to actual face floors; Q_H only
remaining binary a=0; α stays [21,22].**

## 6. Late poll cross-check (16:07 ET)

Pod E `PHASE9_RESULTS.md` appeared 16:06:27 and matches my audit: no proof of
entropy-gap `H≥(17/16)L_n`, collision/norm, or ANY positive linear gap
`H≥L_n+c n`; no certified-global counterexample; all known window candidates
pass, tightest u1 H `c=.0980115451`; outside-window n2 crystals min c=.0698886
at s=.95, s=1 c=0. PZ bound 16/16 window points, mean-only 11/16; PZ not enough
for strong `(2/3)nln7` (13/16, fails p*,S62,S65 as bound; actual qx passes).
Sufficient E2 lemma and two-moment LP thresholds unproved. Pod E w1 note
"actual E2 below threshold all tested" corrected: p1 u1 E2_actual=.234113 >
threshold .054809, but PZ/LP qx bound still passes there (qx.765887≤.927786);
only note overstated, no bound violation. Cap-defect H_min≈3.607123 matches my
3.6071230178775; support/cap counting alone cannot prove floor. Pod E w2
vertex enumeration n2 825 unique vertices supports22–25 minH2.89899 maxnorm
ratio.78428, n3 470 vertices supports123–125,0 violations, BUT enumeration
missed known p2 (support21) and p3 hyperplane H (support49) ⇒ nonexhaustive;
rank criterion covers them explicitly. w1/w3 PZ/second-moment details agree:
16/16 PZ/LP pass, mean-only fails5; hyperplane a∈{0,n}, D=0 yet passes, so no
universal D>0. Pod S root already matched. Pod L root results absent at final
poll; lead binary_u0u1_result kTimeLimit85.1s, verify_max_a independent
kOptimal a3 91.7s. No Pod T phase9 dir. No complete proof.

## 7. FINAL ADDENDUM 16:17 ET — α(Q_H²)=21 EXACT (computer-assisted, finite only)

**Verdict: VALID as exact finite α(Q_H²)=21; α(G′)=20; no 22-set. No Θ(C7)
bound; corridor unchanged.** This supersedes the "binary a=0 open / α in
{21,22}" status above; all entropy/u1-floor "no complete proof" conclusions
are unchanged.

Full independent audit of the newly reported binary a=0 infeasibility:

1. **Normalization / WLOG:** binary support U |U|=22; if U invariant under
   +e1 then U union of 7-cycles so 7|22 contradiction; ∃x∈U with
   x+e1∉U; translation (Aut) sends x→0,e1→(0,1): u0=1,u1=0. Valid.
2. **Aut/cuts/cliques/CUT COUNT independently rebuilt without w1 cut code:**
   `scripts/audit_binary_a0_stats.py` → `outputs/audit_binary_a0_stats.json/.log`:
   v0=(0,0),v1=(0,1); B0=(1,2,3), S0 size27; GL2 stabilizer size6;
   translations yield exactly294 unique permutations; checked all294 preserve
   Q adjacency (all automorphisms). Known90 valid, binary84, raw binary
   Aut images22589, normalized images with u0=1,u1=0 **exactly6763 distinct**,
   all size22/u0=1/u1=0/clique-valid, all84 orbits have normalized image.
   Cliques w1 `qh_max_cliques.json` and w3 `max_cliques.txt` both1379 same set.
3. **Model:** 49 binary vars u; u0=1,u1=0; Σu=22; 1379 clique rows Σ_Cu≤4;
   6763 cuts Σ_{i∈S}u_i≤21 for each normalized known image S ⇒8143 rows.
   Cuts safe: all u fixed cardinality22, distinct feasible u cannot properly
   contain a known image. Matches w1 model/certificate.
4. **w1 solver:** `c7-l-w1/outputs/p9_result.json`:
   HighsModelStatus.kInfeasible, time247.424s, nodes18038, primal/dual0,
   has_x false; `p9_log.txt` shows HiGHS Status Infeasible, 244.31s MIP solve,
   18038 nodes; `p9_infeasibility_certificate.json` consistent.
5. **Independent solver confirmation:** Pod V c7-v-w3
   `outputs/audit_binary_a0_repro.json/.out` (script
   `scripts/audit_binary_a0_repro.py`, independent build via build_cuts):
   HighsModelStatus.kInfeasible, **402.92s, nodes17697**, primal/dual0,
   has_x false, binary84, normalized images6763, rows8143,cuts6763.
6. **My own rerun:** `scripts/audit_binary_a0_milp.py` with time_limit300s
   returned **kTimeLimit at300.1s, nodes12059, no x** (honest: slower under
   contention; not a counterexample, does not refute w1/w3 kInfeasible).
   Longer rerun launched (`outputs/audit_binary_a0_milp_long.log`, job
   bash-35ce88bc74ef47f5); w1+w3 two independent genuine kInfeasible runs
   already confirm.
7. **Full logic chain:** binary a=0 exhausted (kInfeasible) + my max-a MILP
   kOptimal max_a=3 (no a≥4) + my fixedW reruns a1 1/1, a2 10/10, a3 198/198
   all kInfeasible (no a1–3) ⇒ no size-22 row-fibre pattern ⇒ α(Q_H²)≤21.
   Carried Phase3 exact 21-set (210 pairs,0 conflicts) gives ≥21. Hence
   **α(Q_H²)=21 exactly; α(G′)=20; no 22-set.** All known90 lifts UNSAT
   (Phase7 w3/w5 exhaustive CSP) carried.
8. **Finite consequences only:** α=21 ⇒ Θ(Q)≥√21=4.582575695 (pure Q²
   product), lift1029 words rate3.1773805237, α(Q³)≥84, α(Q⁴)≥441,
   δ₂=.2283533875. θ(Q)=5.216754752740535 and Θ(C7) corridor unchanged;
   no asymptotic Θ(C7) proof. Pod L root PHASE9_RESULTS16:09:38 claim exact
   α(Q²)=21 computer-assisted; my verdict VALID as finite exact result
   subject to accepting exact HiGHS kInfeasible (independently run by w3).
   My own 300s rerun kTimeLimit noted; no overclaim of Θ(C7).

### 7.1 FINAL CONFIRMATION 16:20 ET

My longer independent rerun (`scripts/audit_binary_a0_milp_long.py`,
time_limit900) on the independently rebuilt model finished:
**HighsModelStatus.kInfeasible, time204.55s, nodes18038, primal_status0,
dual_status0, obj inf, has_x False, cuts6763, binary_orbits84, rows8143,
vars49** (`outputs/audit_binary_a0_milp_long.json/.log`, job completed exit0).
Thus binary a=0 infeasibility is independently solver-reproduced by three runs:
me c7-v-w5 (204.55s,18038 nodes), Pod V w3 (402.92s,17697 nodes), w1 original
(247.42s,18038 nodes). Earlier300s kTimeLimit due contention is superseded.
Full chain confirmed: normalization/cuts/perms/cliques/model validated, binary
a=0 exhausted, max-a kOptimal a3, fixedW a1–3 all kInfeasible, known90 lifts
UNSAT, carried exact21-set ⇒ **α(Q_H²)=21 exactly, α(G′)=20, no22-set**.
Finite only; θ(Q)=5.216754752740535 and Θ(C7) remain open; no Θ(C7) proof.
