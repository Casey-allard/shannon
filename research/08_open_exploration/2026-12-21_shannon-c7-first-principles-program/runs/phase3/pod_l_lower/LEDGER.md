# Pod L — PHASE 3 LEDGER: α(Q²) bracket, audio/retraction, theta-tightness

**Pod:** `c7-pod-l` (+ `c7-l-w1`..`c7-l-w5`); **tree/task:**
`tree-6be26c8968d658d3`, `task-64`. Earlier ledgers:
`runs/phase0..2/pod_l_lower/LEDGER.md` (still valid unless updated).

| id | claim / object | facts | checks | blocker | status |
|---|---|---|---|---|---|
| P3-01 | α(Q²) lower | verified 21-set in Q² (w1 q2_ils_cpp; 210 pairs 0 conflicts; lead/w4/PodV verified); non-product; lifts to 1029-word C7⁶ code rate 3.177380524 | exact pairwise verify | — | **EXACT verified lower** |
| P3-02 | Q³ / all-n | α(Q³)≥84 (21×4) rate 84^{1/3}=4.379519; Θ(Q)≥√21=4.582575695 via (W₂)^k | exact witnesses | threshold B³/7≈4.9438; θ(Q)=5.21675 | **EXACT lower** |
| P3-03 | α(Q²) upper24 | row-fibre lemma: for clique C of Q, Σ_{x∈C}|S_x|≤4 (fibres disjoint/union independent); 294 images of 8-clique (49 distinct, coverage48) weight1/48 ⇒ |S|≤24.5→24 | w3; lead/w4/PodV audit | superseded by23 | **PROVED valid** |
| P3-04 | α(Q²) upper23 | all1379 maximal cliques (49 size8+1330 size7); integers m_x∈[0,4], Σ_{x∈C}m_x≤4; LP max24.5, integer max23 | PodV `qh_fibre_ilp.txt`; lead Bron–Kerbosch+HiGHS reproduction | — | **EXACT computer-assisted (integer optimum)** |
| P3-05 | **α(Q²) interval** | **21≤α(Q²)≤23**; exact open in {21,22,23}; strict finite gap to θ(Q²)=27.21453015 | P3-01+P3-04 | exact α unknown; no asymptotic claim | **RIGOROUS interval** |
| P3-06 | G′ structure | 1672 vertices, 444,588 edges, complement952,368, degrees215..648, spectrum −117.33588..543.40682, inertia(557,1115,0); stabilizer order72, 45 vertex orbits, 42816 ordered-pair orbits; irreps 12×1d+15×2d; ω(G′)=64, fractional clique cover≥26.125>26; α(G′)∈[20,22], θ(G′)≤27.2145 unsolved | w2 `gprime_structure.json`, w3/w4 | θ(G′) SDP 27 PSD blocks/42816 vars unsolved | **EXACT structure; SDP open** |
| P3-07 | multiplicative upper <θ(Q) | none found: θ,θ′,Delsarte LP=θ(Q); fractional Haemers Θ(Q)≤H_f≤H≤χ_f(complement Q)=49/8=6.125; no d/s<5.21675 representation | w2 README | fractional Haemers/new functional open | **NEGATIVE search** |
| P3-08 | theta-rate family | none; best √21=4.582575695; Q²×Q 4.308869; (Q²)²×Q 4.373448; linear lines 0 in Q,112/400 in Q² (rate7^{1/4}=1.6266); hom C7²→Q gives pullback only | w1/w5 | no construction approaching θ(Q) | **OPEN** |
| P3-09 | retraction of lead alpha=24 MILP | `exact_alpha_q2_milp.py` had 98 fibre inequalities only, no Q² conflict edges; reported 24-set has 76 conflicts; objective24 is fibre relaxation; overwritten RETRACTED | PodV `c7-v-w1` flag; lead `exact_alpha_q2_milp.RETRACTED.txt` | do not cite | **RETRACTED** |
| P3-10 | scratch LPs | structural MILP all444,588 edges +5159 clique cuts: LP=24.0, MILP timeout; 2D fibre LP timeout; parity Delsarte integer feasibility M26 feasible/M27 timeout (necessary only) | lead `structural_milp_q2.txt`, `bonus_lp_status.txt`, `delsarte_integer_Q2b.txt` | not used as bounds | **SCRATCH/incomplete** |
| P3-11 | exact B&B/edge ILPs | w1 C++ BBMC timeout110s; w4 Tomita B&B 25/30s timeout best clique G′-size17/19; w5 MILP timeout; w1/w4 edge ILPs timeout | w1/w4/w5 outputs | no exact α proof | **TIMEOUT honest** |
| P3-12 | finite defect (w3) | δ₂=1−|S|/θ(Q)² ≥1−23/27.21453=0.15487; φ₂ bound via positive dual; finite only | w3 README | not asymptotic | **THEOREM finite** |
| P3-13 | `Θ(Q)=θ(Q)` ⇒ `Θ(C7)=θ(C7)` conditional via coset lift; contrapositive `Θ(C7)<θ ⇒ Θ(Q)<θ(Q)`; converse not established | Θ(C7)≥(7Θ(Q))^{1/3}; Θ(Q)≤Θ(C7)³/7 | Phase2 w5; retained | open | **PROVED conditional implication** |
| P3-14 | theta-tightness Q★ | no proof/no refutation; no multiplicative bound <θ(Q), no theta-rate code | all | main open | **OPEN** |

## Status summary

- **New rigorous:** `21≤α(Q²)≤23` (verified21-set; row-fibre integer
  optimum23 over1379 maximal cliques; w3's ≤24 superseded); lift1029-word
  `C7⁶` code; `α(Q³)≥84`; `Θ(Q)≥√21`.
- **Retracted:** lead `exact_alpha_q2_milp` (not an independent set / exact
  value; fibre relaxation only; 76 conflicts).
- **Open:** exact α(Q²)∈{21,22,23}; `θ(G′)` SDP; theta-tightness
  `Θ(Q)=θ(Q)`; fractional Haemers `<θ(Q)`; theta-rate family; uniform
  Fourier-defect gap.
- **Bottom line:** no finite-only Θ claim; conditional implication (not equivalence) retained.
