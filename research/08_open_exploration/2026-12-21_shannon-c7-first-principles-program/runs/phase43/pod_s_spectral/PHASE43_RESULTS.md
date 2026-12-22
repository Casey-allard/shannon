# Pod S — PHASE 43 RESULTS (task-198, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase43/pod_s_spectral/`. **Status:** Phase-43 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** construct P5 face vertices via structured/greedy supports or LP, and
local search/mixtures; evaluate R2/Rphi; seek lower/counterexample.

**VERDICT: NO drop below the explicit P5 product-vertex H×p2 (R2 .392719957157,
Rphi .584176013899) and NO counterexample.** Positive progress: **w3 proved
product-vertex theorem and constructed explicit P5 vertices**; **w4 evaluated
all 1,360 hitting-line crystals and found new line minima lower than the
reference line (best R2 1.286922578024 at line [0,1,3,2,2]; best Rphi
1.486162931279 at line [1,3,2,2,2]) but still far ABOVE product H×p2.**
**w1/w2 obtained NO new feasible P5 LP vertex** (w2 highspy final status
TimeLimit 51.2s,nit3580,no vertex; w1 basis product_vertex is INFEASIBLE
x_min−15.29,face residual.0137—its apparent low R2 .07366 is INVALID and NOT
counted; valid product eval only). **w4 kernel/coset local search426 tests all
strictly increased R2/Rphi; 15 distinct-line pair mixtures all humps worse
than endpoints.** Product H×p2 remains lowest tested P5 R2/Rphi. All float64;
no exact/interval cert; no all-n proof.

---

## 1. P5 setup and explicit product vertices (w1,w3; feasible validations)
A5=B5^⊗5 shape3125×16807,nnz759375,rank3125,N16807,kernel13682,RHS θ^-5=
.0024879170669000715; normalization implied. w1 `02_product_vertices.json`
valid feasible products (face residual1e−17, row residual~4e−15):
| P5 product | support | Ea | target | Cfull | RJ | R2 | Rphi | Rfull |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **H×p2** (and p2×H) | **1029** | 1.15231617465 | .678555905266 | .360334759551 | .315947742545 | **.392719957156914** | **.584176013899459** | .342165886701 |
| p1×H×p1 |1225|—|—|—|.491251017889|.609177263503966|.808404527346334|—|
| p1³×p2 |2625|—|—|—|.849696241657|1.103357824691234|1.415556147534837|—|
| p1⁵ |3125|—|—|—|—|1.319815131038283|1.639784660981710|—|
| H×uniform2 (=line) |2401|1.816343046713|1.069576499444|.077457449500|1.488450032658|1.4884500326586|1.6323564451156616|1.4884500326586|
w3 product-vertex theorem: if p_i vertex of P_{n_i}, tensor product is vertex
of P_{sum n_i}: support ∏|S_i|, W|_S=⊗W_{n_i}|_{S_i} injective by Kronecker
rank multiplication; verified component ranks p1 (n1)5/5,min eig.10206; p2(n2)
21/21,min eig.12810; H(n3)49/49,min eig.69202. ****H×p2 vertex certified:** support1029≤3125,p≥0,sum1,face residual1.084e−17; dense SVD of A5[:,S] (3125×1029) rank1029,min singular .012681327609,max9.149901835 ⇒ support columns independent, extend to full basis, unique representation ⇒ vertex. **Explicit P5 vertices: H×p2 support1029,R2.392719957,Rphi.584176014; p1⁵ support3125 (full rank)
R2 1.319815131,Rphi1.639784661; p1×H×p1; p1³×p2.** R2/Rphi additive under
products. w1 `01_basis_vertices.json` **INVALID candidate flagged:** support
basis3125, spsolve residual7e−16, but x_min−15.29375,x_max13.28973,
extra_abs_max15.29375,sum1,face residual.0137366 → p has negative entries
and is NOT feasible; its reported R2 .073664/Rphi.160790 NOT a P5 value and excluded from all verdicts; w1 flagged valid_p5:false and renamed vector INVALID_basis_product_vertex_negative.npy. w1 docs/submission/summary now present; valid line/product entries only (`H×p1×p1`,p4line×p1,p1³×p2,H×uniform2 also listed).

## 2. w4 local search/mixtures over hitting-line crystals/other P5 points
`01_p5_lines_cosets.json` (wall6.5s): enumerated all2801 projective F7^5 lines;
**1360 hitting lines**, all dim1 line crystals evaluated. Reference line
(1,2,3,0,0) D27,R2 1.488450032658552,Rphi1.632356445115540. **New line minima
below reference:** best R2 line **[0,1,3,2,2]**,D33: **R2=1.286922578023822,
Rphi=1.501033679799839,RJ=1.235223732406792,Rfull=1.406787399908458**,
E=2.315848214160,target=1.363716413939,Cfull=.062630442708; best Rphi line
**[1,3,2,2,2]**,D33: **Rphi=1.486162931279099,R2=1.306001904161253,
RJ=1.244529935736518,Rfull=1.451641301182553**,E=2.421208183428,target=
1.425758959985,Cfull=.056280888419,line=[1,3,2,2,2]. Both still far above
product H×p2 .392720/.584176.
**Kernel-direction/coset-simplex local search:** for reference,best-R2,best-Rphi
lines:142 tests each (6 cosets×7ε +100 random Dirichlet q over7 cosets)=
**426 tests**; **all mixtures strictly increased R2/Rphi; δ0 remains local
minimum along every tested coset direction** (best always baseline delta0).
`02_p5_line_pairs.json` (~47s):3 distinct top line pairs×5 t=**15 arbitrary-P5
evaluations** (support4459); all pair curves hump/worse than endpoints; best
pair [0,1,3,2,2],[1,3,2,2,2] t=.1: R2 **1.533828476836**,Rphi
**1.774618626074**,RJ1.485207066270,Rfull1.572823620917; endpoints/other
t≥1.53 etc. No negative/no drop below product. w4 docs present.

## 3. w1/w2 P5 LP vertex attempts (no feasible vertex)
- **w2 highspy:** early attempts with kModelEmpty due model-building bug (not
  real solves). Final repaired default dual presolve on,time_limit45:
  **HighsModelStatus.kTimeLimit**,success false,seconds**51.2**,nit_simplex
  **3580**,nit_ipm0,A_resid4.23,sum8727.99,minp0,maxp102.16,support_count1172;
  **vertices=[]**. 0 P5 LP vertices. `01_highspy_P5.json` records; README/
  submission pending→fallback.
- **w1 basis construction:** product support1029 extended to basis3125 solve
  gives invalid negative point (above); line support singular; no feasible
  new P5 vertex from basis. w1 `02_product_vertices.json` valid products listed above incl H×p1×p1,p4line×p1,p1³×p2; no further LP vertex; README/submission/summary present.
Thus P5 random/structured LP vertices beyond explicit tensor products remain
open; HiGHS P5 still expensive/time-limited.

## 4. w3 theory/methods
P5 rank3125,N16807,kernel13682; vertex criterion support≤3125,W_S injective,
unique solution≥0; generic vertex support3125. Hitting-line crystals
support2401 NONvertices (Phase42: disjoint K-cosets336–1176,rankW_H≤2065).
Product-vertex theorem above; explicit vertices H×p2,p1×H×p1,p1³×p2,p1⁵ with
R2/Rphi additive under products. Methods: face LP on H (2401 vars,rank≤2065,
BFS support≤2065); greedy basis/simplex from p0 uniform H+kernel directions
(disjoint cosets dim336–1176); random support solve rarely positive; coset/
tensor patterns; adjacent-vertex pivot ratio formula; mixtures may dip only
in principle (Phase37/38 n9 humps); no convexity theorem; no all-n proof.
Docs present.

## 5. Audit/open
w5 early audit pass:false predates outputs; re-audit requested incl product
vertices/line minima/local tests and invalid w1 basis flag; no confirmed final
pass at wrap (check w5 outputs). w4/w3/w1 docs present; w2 README/submission pending→fallback.
Open: no new feasible P5 LP vertex beyond tensor products; w2 P5 LP time-limited
no vertex; line/coset/pair mixtures all above product H×p2; kernel-direction
local tests around3 lines only; no full P5 vertex/minima distribution; no proof
product H×p2 is global P5 min; float64 only; no exact/interval cert; no all-n
proof; no R2/Rphi≤0; no drop below .392719957157/.584176013899; no finite-only
Θ claim; corridor unchanged.

## 6. Files
`PHASE43_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_P5_vertex_construct/`,
`w2_P5_LP/`, `w3_P5_vertex_methods/`, `w4_P5_local_search/`,
`w5_phase43_audit/`.
