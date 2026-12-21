# Pod S — PHASE 19 RESULTS (task-127, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase19/pod_s_spectral/`. **Status:** Phase-19 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..18 inputs read-only.

**Task:** use tangent lower bound −ln C ≥ tangent to reduce R_full≥0 at n=3
(and n=6 block) to cubic polynomial inequality on P_n; attempt symmetry-reduced
SOS/moment SDP or interval B&B/dual separation; seek certificate or
counterexample.

**Verdict:** **No proof/certificate and no counterexample to R_full≥0.** The
correct tangent cubic is
`Q_{C0}(p)=m²(1−lnC0)−(1/C0)Σ_{x,y}p_xp_y²W_xy²−m ln(1/u1)Σ_{x,y}p_xp_yW_xy a(x,y)`,
normalized `Q/m²=1−lnC0−C_full/C0−target`, and `R_full≥Q/m²` for every C0>0.
At C0=1, H gives negative (`−.037884229785`; R1 fails); at C0=C_full(H)=.587847
Q(H)=R_full(H)=+.081251211. Over the five known benchmarks (H n3, uniform n3,
p1³, p1⊗p2, H×H, p_outer) individual C0 intervals intersect in
**[.402908845676,.405824366305]**; maximin **C0*≈.40488175–.40488177** gives
**min normalized tangent lower bound +.0022247611>0** (H and p_outer tie), and
Q/m²>0 at all known n3/n6 points incl H×H (.15059) and uniform n3 (.85672).
Random P3 LP vertices/mixtures/coset lines all have Q_{C_H}/m²>0 (min ~.319
vertices, .369 mixtures; H/C_H .08125). **No SOS/moment SDP certificate was
built** (degree/Gram size obstruction: cubic, ~59k degree-2 monomials in 343
variables, symmetry reduction incomplete, positivity constraints multipliers
missing); **no rigorous interval B&B/dual global lower bound** was obtained—
only exact pointwise intervals and finite scans. **No counterexample
R_full≤0; no point tested below H; no global cubic certificate.** w5 audit
pass true, discrepancies empty (formula ambiguity noted and correct formula
used).

---

## 1. Correct tangent cubic (w4,w5; w1/w3/w2 values agree)

Definitions: `m=θ^{-3}` (n3; `m6=m²` n6), `C_full=m^{-2}Σ_{x,y}p_xp_y²W_xy²`,
`target=(ln(1/u1)/m)Σ_{x,y}p_xp_yW_xy a(x,y)` where
`a(x,y)=#{i: |x_i−y_i|=1}` (adjacent coordinates); equivalently
`target=E_q[a] ln(1/u1)`. `−ln C ≥ 1−lnC0−C/C0` gives
`R_full=−lnC_full−target ≥ L_{C0}=1−lnC0−C_full/C0−target = Q_{C0}/m²`.
Multiplying by m²:
**Q_{C0}=m²(1−lnC0) − (1/C0)Σ p_x p_y² W_xy² − m ln(1/u1)Σ p_x p_y W_xy a**.
It is cubic in p (first collision term times 1/C0, energy term quadratic,
constant). **Note:** the literal formula in the original assignment
(`m²(1−lnC0)−(m²/C0)Σ−ln(1/s)Σ_energy`) is not the correct tangent line; w4
caught the normalization factor (should be `(1/C0)Σ` and `m ln(1/s)Σ`).
w5 verified the correct identity and `Q≤m²R_full` numerically.

At C0=C_full(p), Q_{C0}=m²R_full(p) exactly; tangent gap is
`ln(C/C0)+1−C/C0≥0`. At C0=1: Q/m²=1−C_full−target (R1); at H it is
**−.037884229785** (negative), so C0=1 cannot certify; at C0=C_H=.587847
Q(H)/m²=+.081251211=R_full(H). Q is not convex/SOS-like.

## 2. C0 intervals on known benchmarks (w3,w4,w5)

C0>0 such that L_{C0}≥0 at each known point; values normalized Q/m²:

| point | n | C_full | target | R_full | C0 interval |
|---|---:|---:|---:|---:|---|
| H |3| .587847182779 | .450037047006 | .081251211089 | [.402908845676,.905589637962] |
| uniform |3| .047829751776 | .929309178658 | 2.110798232355 | [.010292551840,1.024285287462] |
| p1³ |3| .357513840491 | .413581492738 | .614999710200 | [.140102727240,1.389832633636] |
| H×H |6| .345564310301 | .900074094011 | .162502422178 | [.205302241132,.648711131479] |
| p_outer |6| .017538288828 | 1.858618357316 | 2.184750497754 | [.003699281898,.405824366305] |
| p1 |1| .709737283274 | .137860497580 | .204999903400 | [.397906909942,1.453129932183] |
| p2 |2| .612973524595 | .228518858260 | .260914675613 | [.321629934702,1.392957766875] |
| p1⊗p2 |3| .435050164065 | .366379355839 | .465914579013 | [.189323613401,1.372520716762] |

Five-benchmark intersection (H,uniform,p1³,H×H,p_outer) = **[.402908845676,
.405824366305]**. **w4 maximin C0*=.4048817487** (w3 C0*=.404881769889;
difference numerical optimiser tolerance) gives **min L=+.0022247375 (w4) /
+.0022247611 (w3)**, attained at H and p_outer; other values at C0*:
H .0022247611, p_outer .0022247611, H×H .150591719, uniform3 .856718363,
p1 .013350215, p2 .161684483, p1³ .607570691, p1⊗p2 .463269211; all >0.
At C0=C_H=.587847, n6 uniform/p_outer fail Q≥0 (w1: uniform6 Q/m²≈−.33122,
p_outer≈−.35716); C0* avoids this on the known set. C0* is only a
known-benchmark maximin, not a proven global optimum.

## 3. Search/optimization on P3 and n6 (w1,w2,w3)

- w1: exact Q3 evaluator; analytic gradient; SLSQP minimizing Q_{C_H}/m² from
  uniform and H_eps=.99H+.01uniform: from H_eps returns H Q/m²=.081251211;
  from uniform stays uniform Q/m²=.520615 (with Cstar arbitrary midpoint
  .654249: H .075723, uniform .421851). 30 random LP vertices at C_H:
  Q/m²∈[.319363,.406396], all positive. Correct p1³ Q/m²=.509532 at C_H,
  .464236 at Cstar (reporting bug fixed; earlier mislabeled as uniform).
  No P3 Q<0 found.
- w2: 39 P3 candidates (H,uniform,p1³,30 random vertices,mixtures) all
  tangent LB positive; random vertices C_full∈[.298205,.356962],
  target∈[.571807,.654302], R_full∈[.451372,.575664]. C0 grid [.05,1]:
  best minimax C0≈.588, min tangent LB≈.081251177 at H; every sampled
  candidate tangent LB≥positive. No negative Q. **SOS/moment SDP NOT run**:
  Q cubic; direct SOS needs even degree; homogenize to quartic; degree-2
  Gram in 343 variables has ~59,340 monomials before affine elimination;
  translation F7³ (343) + coordinate hyperoctahedral (48) symmetry only
  partially reduces; p_x≥0 inequalities require Positivstellensatz/Handelman
  multipliers; no SDP objective/gap/PSD matrix/rational certificate claimed.
- w3: 15 random LP vertices at C_H: min Q/m²=.332495, no negative; 60 random
  mixtures: min Q/m²=.369073, no negative; H-coset lines min=.081251211 at
  endpoints H, interior barriers (Q/m² up to .4272 etc), no dip. C0 intervals
  after all samples still intersect [.402908846,.905589638] (n3 only; with n6
  known benchmarks intersection [.402908846,.405824366]). **Interval B&B/dual
  separation: no rigorous global lower bound**; only pointwise C0 intervals
  and finite scans; 02_dual_intervals records known intervals, C0* and sample
  min. No Q<0 candidate for tested C0.
- No R_full≤0 or below-H point; no cubic counterexample Q<0 found at tested
  C0 on P3; at C0=C_H Q<0 on n6 uniform/p_outer (C0 choice, not R_full).

## 4. n=6 block structure (w4,w5)

`C_full(p⊗q)=C_full(p)C_full(q)`, `target(p⊗q)=target(p)+target(q)`,
`R_full(p⊗q)=R_full(p)+R_full(q)` (H×H multiply/add verified to ~1e-13).
Thus a P3 proof of a C0 tangent inequality extends by additivity to all
tensor products incl H×H/uniform n6, but **not** to nonproduct P6 points like
p_outer; `L_{C0}` itself is not multiplicative, so products must be checked
separately (H×H passes at C0*: .15059>0; p_outer passes: .00222476>0).
No SOS on n6 attempted.

## 5. w5 audit

Pass true, discrepancies empty (formula ambiguity flagged). Independent
verification: target=E_q[a]ln(1/u1) identity residual<1e-12 all cases;
Q_{C0}≤m²R_full on C0 grid, equality at C0=C_full to <1e-12. Values:
H C0=1 Q/m²=−.037884229785, C0=C_full +.081251211089; p1 .152402219146/
.204999903400; p2 .158507617145/.260914675613; p1³ .228904666771/.614999710200;
p1×p2 .198570480095/.465914579012; uniform .022861069566/2.110798232355;
H×H C0=1 −.245638404313, C0=C_full .162502422178; p_outer C0=1
−.876156646144, C0=C_full 2.184750497754. C_full multiplicative/target
additive verified; best single C0 over five known points .40488175 min
+.00222474>0; H-only interval [.402908846,.905589638]. w1/w3/w4 match.
No global proof/finite-only Θ claim.

## 6. Status / gaps

**Established:** correct cubic tangent reduction; C0=1 fails at H; C0=C_H
works at H but fails some n6 known points; common C0*≈.404882 makes tangent
cubic positive on all known n3/n6 benchmarks with min normalized
+.00222476; random P3 vertices/mixtures/coset lines positive at C_H; no
counterexample R_full≤0/Q<0 at tested C0; n6 product additivity.
**Not established:** global nonnegativity of Q_{C0} on P3 dim218 (or P6
nonproduct); no SOS/moment SDP certificate (size/symmetry obstruction, not
run to primal/dual); no interval B&B rigorous global lower bound; no proof
R_full≥0 beyond tested points; no uniform c n bound. Sample limits only;
corridor unchanged; no finite-only Θ claim.

## 7. Files

`PHASE19_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_cubic_reduction/`,
`w2_sos_moment/`, `w3_bb_counterexample/`, `w4_tangent_theory/`,
`w5_phase19_audit/`.
