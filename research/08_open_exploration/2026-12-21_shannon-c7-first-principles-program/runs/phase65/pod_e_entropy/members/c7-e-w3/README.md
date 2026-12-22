# c7-e-w3 — Phase 65: independent exact verification of K15_0 = D153 ⊕ line (rank5, bad0/16806, D459, Rphi/R2/RJ/Rfull); order/permutation/D invariance, hitting/rank constraints, search guidance

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`; Phase 65 task-254, timeline tree-6be26c8968d658d3) |
| Task | independent exact verification of the n15 baseline K15_0 = D153 (padded 3 zeros) plus row `[0^12,1,2,3]`; theory of order/permutation/D invariance, hitting/rank constraints, search guidance; no overclaim |
| Status | **`verified` — baseline only.** K15_0 independently verified: rank **5**, hitting **bad 0 / 16806**, **D=459**, high-precision **Rphi = 0.7115789432432655297**, **R2 = 0.4153175780676180671**, **RJ = 0.3330457785413005523**, **Rfull = −0.0631534692015508999**, H−L = 1.4701731768522609553. **No value below .711578943243 was produced in this member; no new best; no Rphi≤0; no negative R2; no global optimality/Θ(C7) claim.** |
| Corridor | unchanged; EOH out of scope. |

Artifacts: `scripts/01_verify_K15.py` → `outputs/01_verify_K15.json`, `01_run.log`; `scripts/02_metrics_precision.py` (+ `scripts/w3_lib.py`) → `outputs/02_metrics_precision.json`, `02_run.log`. `scripts/DRAFT_NOT_RUN_03_invariance_order.py` is an unexecuted draft of symmetry/order-search experiments and **is not used as evidence**. Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; writes only under this member directory.

---

## 1. Exact combinatorial verification (`01_verify_K15.py`)

Input rows (K15_0, already RREF with pivots `[0,1,2,3,12]`):

```
[1,0,0,0,2,2,0,0,0,3,0,0, 0,0,0]
[0,1,0,0,0,0,2,5,4,0,0,4, 0,0,0]
[0,0,1,0,0,0,4,0,5,0,0,0, 0,0,0]
[0,0,0,1,0,4,6,5,6,0,2,0, 0,0,0]
[0,0,0,0,0,0,0,0,0,0,0,0, 1,2,3]
```

| Check | Independent result | Evidence |
|---|---|---|
| GF(7) rank / RREF | rank **5**, pivots `[0,1,2,3,12]`, input is RREF | `01_verify_K15.json: rank, rref, pivots, is_rref` |
| Hitting, brute enumeration | all **16806** nonzero codewords checked; **bad = 0**; hits/word min 1, max 9, mean 4.28597 (exact 15·4802/16806) | `hitting` |
| Projective scalar-class reformulation | 2801 projective lines; **0 lines missing a class**; all 6 nonzero multiples hit for every line ⇔ line shows all 3 pairs `{±1},{±2},{±3}`; equivalence verified on all 2801 lines | `projective_lines` |
| Minimum distance / weight distribution | d=**3**; distribution `{3:12,4:6,5:18,6:78,7:132,8:204,9:648,10:1098,11:1104,12:3066,13:3132,14:3168,15:4140}` | `min_distance`, `code_weight_distribution` |
| Dual K^⊥ | explicit nullspace basis, dim **10**, rank 10, K·basis^T=0 | `dual` |
| D = K^⊥∩{0,±1}^15 by MITM (7+8) | **459** elements | `D_mitm` |
| D by exact syndrome DP (weighted counts) | **459**, weight histogram `{0:1,3:4,4:4,5:8,6:12,7:28,8:46,9:48,10:72,11:74,12:66,13:64,14:28,15:4}` | `D_dp` |
| D by full brute force over all 3^15 = 14,348,907 box offsets | **459**, set exactly equal to MITM set (wall 4.2 s) | `D_brute_3pow15` |
| Product structure | D = D153 × D3 exactly; D3 = {(0,0,0),(1,1,−1),(−1,−1,1)}; projection to first 12 coords equals the D of the 4×12 D153 block (153); D negation-closed | `D` |

All six assertions in `01_verify_K15.json: assertions` are `true`.

---

## 2. High-precision metric verification (`02_metrics_precision.py`, Decimal 70 digits)

Definition sheet (natural logs throughout): `u = 1/(2cos(π/7)) = 0.55495813208737119142…`, the root in (0,1) of `u^3−2u^2−u+1=0` (polynomial residual <1e−70; independent trig computation agrees to 3.6e−71); `ln1u = ln(1/u)`; on D, `p(d)=u^{wt(d)}/Z`, `Z=Σ_D u^{wt}`, `Ea=Σ p·wt`, `target=Ea·ln(1/u)`; for the prefix trie in coordinate order `0..14`, `C_i(prefix)=Σ_child (mass_child/mass_prefix)^2`; `R2=Σ_i E[−ln C_i]−target`, `Rphi=Σ_i E[φ(C_i)]−target`, `RJ=−Σ_i ln(E C_i)−target`, `Rfull=−ln C_full−target` (`C_full=Σp^2`), `H−L=Σ_i E[H(digit|prefix)]−target`.

**High-precision values (50 digits):**

| Quantity | Decimal value | double (own trie) |
|---|---:|---:|
| Z | 4.3499883931352418069693735793203320237978205353920 | 4.349988393135242 |
| Ea | 4.7932848465620881288982860381996790320454895662468 | 4.79328484656209 |
| target | 2.8225862049045244263552515455004786652880805680899 | 2.8225862049045247 |
| C_full | 0.063327681705343175422038667723252113356474071138544 | 0.06332768170534316 |
| **R2** | **0.41531757806761806706720665691140593200768145977026** | 0.4153175780676168 |
| **Rphi** | **0.71157894324326552969719277118166406619296387594614** | 0.7115789432432655 |
| **RJ** | **0.33304577854130055228074590966925391160897610301999** | 0.3330457785412979 |
| **Rfull** | **−0.063153469201550899946184505656686802102515868133344** | −0.06315346920155074 |
| **H−L** | **1.4701731768522609553315710968569549391673573477208** | 1.4701731768522608 |

`EC_i = 1` holds **exactly** at levels `[6,8,9,10,11,13,14]` (deterministic coordinates); the double evaluation perturbs these to 1±1e−15, which explains the few 1e−15–1e−14 discrepancies below.

**Comparison with recorded values (all within double-evaluation noise; the Decimal value is authoritative):**

| Quantity | recorded | recorded − true | note |
|---|---:|---:|---|
| Rphi (brief lower .7115789432432664) | lower endpoint | +8.88e−16 | true value is 8.9e−16 *below* brief lower endpoint (consistent with decimal-rounding of the double trie) |
| Rphi (brief upper .7115789432695) | upper endpoint | +2.62e−11 | **not** a faithful value: 2.6e−11 high, consistent with the φ-evaluation/grid artifacts warned about in the brief |
| R2 | 0.4153175780676195 | +1.44e−15 | phase63 w1 direct .4153175780676186 (+5.3e−16) |
| RJ | 0.3330457785412735 | −2.71e−14 | float roundoff of EC=1 deterministic levels; exact RJ .33304577854130055 |
| Rfull | −0.0631534692015512 | −2.91e−16 | phase63 w1 direct −0.06315346920155118 |
| H−L | 1.4701731768522617 | +6.66e−16 | — |

Thus the baseline record is confirmed exact to double precision: **Rphi = 0.7115789432432655**, positive, no ≤0, no new best; the brief's upper Rphi endpoint should not be read as an exact interval bound.

**Exact factor values and additivity.** D153 block (4×12): Rphi `0.55908828028961520566307259018894090429`, R2 `0.33406636697896508482809506534601591441`, RJ `0.25179456745264757004163431810386389401`, Rfull `−0.14440468029020388218529609722207681970`, H−L `1.17613854148180876426525687748556395133`; recorded D153 values differ by +4.33e−15 (Rphi), +6.11e−15 (R2), −1.17e−14 (RJ), −5.55e−17 (Rfull). Line L=(1,2,3): Rphi `0.15249066295365032403412018099272316190`, R2=RJ=Rfull `0.08125121108865298223911159156539001760`. Direct vs sum-of-factors in 70-digit Decimal: `|Δ| ≤ 7e−68` for R2, Rphi, RJ, Rfull, H−L, target, Ea, Z, C_full. This exactly confirms the contiguous direct-sum additivity and D=D153×D3.

**φ(C) validation.** 55 distinct C values occur in the trie; `|φ_Decimal(C)−φ_double(C)| ≤ 2.22e−16`; `φ(C)+ln C ≥ 0` attained as 0. Over 600000 random/random-sparse 7-symbol distributions, `H(r) ≥ φ(Σr²)` held (min slack −5.8e−12 at C=0.9999999999 is the linear-interpolation artifact of the vectorised check; direct SLSQP constrained minimisations at 5 selected C values [0.385239, 0.5, 0.537166, 0.587847, 1.0] returned H−φ = 0 to ≤1e−12). Analytic justification: a positive minimiser satisfies `ln r_j = const + 2λ r_j`, so it is two-valued; boundary cases reduce to smaller support, hence enumerating m≤7, k atoms at b=(1+(m−k)d)/m and m−k at a=(1−k d)/m with `d=sqrt((mC−1)/(k(m−k)))` covers the minimum.

**Sanity inequalities:** Rphi−R2 = `0.296261365175647462629986114270`>0; H−L−Rphi = `0.758594233608995425634378325675`>0; Rphi>0; R2>0; Rphi≥−target. `φ(C)≥−ln C` and `φ(C)≤H(C)` explain Rphi≥R2 and Rphi≤H−L.

---

## 3. Theory: order / permutation / D invariance

Let K⊂F7^n be rank r, K^⊥ its dual, D=K^⊥∩{0,±1}^n, p(d)=u^{wt(d)}/Z. R2,Rphi,RJ,Rfull,H−L are functionals of (D,p) only.

1. **Row GL(r,7) invariance.** K→UK (U invertible) leaves K^⊥ and hence D unchanged, so Z,Ea,target,Cfull and all five metrics are exactly invariant; only the generator basis changes. (Also true for any row operation; verified indirectly because the evaluator consumes only D, which is basis-independent.)
2. **D invariance.** Metrics depend on K only through D=K^⊥∩box (and coordinate order). K^⊥ = B^⊥ for any other code B with the same D if D spans it; the verified product structure gives D=D153×D3 and the exact additive check above. Row basis changes never change D. (Whether D spans K^⊥ for this record was not separately certified in the executed scripts; no uniqueness-from-D claim is made here.)
3. **Coordinate permutations.** For π∈S_n, K_π=K with columns permuted by π gives D_π = {d∘π^{-1}: d∈D}: D is only relabeled, weights preserved, so Z,Ea,target,Cfull,Rfull,H−L are **invariant under every coordinate permutation**; R2,Rphi,RJ depend on prefix order and can change (prefix trie). Sign flips of columns (K→K·diag(ε), ε∈{±1}^n) map D→ε⊙D; because digit labels ±1 are only swapped with equal weights, conditional collision distributions are unchanged, so all metrics including sequential R2,Rphi,RJ are invariant too.
4. **Non-sign column scalings are not symmetries.** Scaling column j by λ∈{2,…,6} maps the target set {3,4}=±3 to another ±-class and maps the box {0,±1} to another digit set; hitting and D need not be preserved. Hence the symmetry group acting on the problem is monomial with signs {±1}^n together with GL(r,7) row operations and coordinate permutations (F7 has no nontrivial field automorphism).
5. **Product/interleaving theorem (K15_0 specific).** Because D=D12×D3 and p=p12⊗p3, conditional on any prefix containing some coordinates of each block, the next digit's conditional law depends only on the same-block prefix. Therefore any coordinate order that preserves the relative order within the D153 block and within the line block yields exactly
   `R2 = R2(D153)+R2(line)`, `Rphi = Rphi(D153)+Rphi(line)`, `RJ = RJ(D153)+RJ(line)` (and Rfull,H−L additive).
   Moreover D3={0,±(1,1,−1)} has, in any coordinate order, first-digit law {0:1, ±1:u^3} and deterministic remaining digits, so the line block's sequential contribution is independent of its internal order (verified by exact factorization: its three levels contribute `R2=Rphi=RJ=Rfull=.0812512110886529822`). Consequently **every coordinate permutation of K15_0 has Rphi = Rphi(D153, induced relative order on coords 0..11)+Rphi(line)**; interleaving line coordinates never helps, and order optimization reduces to S_12 on the D153 block. Phase-62 w2 reported order search on D153 with best equal to baseline `.5590882802896151`; our exact D153 Rphi is `.55908828028961520566`. (This member did not execute its own order search; the drafted 03 script is unrun.)

---

## 4. Hitting / rank constraints and search guidance

- **Projective reformulation.** Fix c∈F7^5\{0}. Its 6 nonzero multiples αc hit iff ∃j with α c_j∈{3,4}; as α runs F7*, α^{-1}{3,4} cycles through the three pairs `{±1},{±2},{±3}` (note {3,4}={±3}). Since each nonzero coordinate value lies in exactly one class, all 6 multiples hit **iff c's values meet all three ±-classes**; c is bad otherwise. For the full code this is equivalent to all 2801 projective lines meeting all three classes (checked exhaustively).
- **Necessary conditions for any rank-5 hitting K:** (i) every nonzero codeword has weight **≥3** (weight ≤2 uses at most two value classes); (ii) more strongly it must contain a value from each of C0={±1}, C1={±2}, C2={±3}. K15_0 has d=3 with exactly 12 weight-3 words (2 projective lines), so it is tight on this necessary condition. (iii) no zero column is useful for covering (a zero column's A_j=∅); (iv) columns proportional with ratio λ=±1 have identical hitting coverage sets (redundant for hitting), while ratio λ=±2 or ±3 have **disjoint** sets; independent columns overlap in 4·7^3=1372 words. Each nonzero column covers 2·7^4=4802 of the 16806 nonzero words; mean #hitting coordinates =15·4802/16806≈4.286. These are exact counting constraints for any rank-5 hitting K; they do not by themselves prove existence/optimality.
- **Column structure of K15_0 (direct inspection):** 15 columns lie on 9 projective points with multiplicities 3,2,1,2,1,1,1,1,3; the two 3-fold points are [e0] and [e4] and each carries all three scalar classes {1,2,3}; other points carry only 1–2 classes (e1: {1,4}; e3: {1,2}; others singleton). Thus hitting is not achieved by a spanning set of fully-class-covered points alone; the four extra mid columns are essential. Any mutation must also satisfy rank 5 (columns span F7^5) and the all-three-classes condition on every projective line.
- **D / evaluator guidance.** D is K^⊥∩box; it can be enumerated exactly by DP over the 7^5 syndromes (0.2 s) or MITM 7+8 (0.02 s); full 3^15 scan (4.2 s) is an independent cross-check. Hitting is a cheap exact 16806-word test; for search use the 2801-line class-coverage test or bad-word count as penalty/repair signal. D size 459, |Z|=4.349988393135242, C_full=0.06332768170534318; R2≥−target, RJ≥−target, Rphi≥R2≥−target, Rphi≤H−L, Rphi≤15ln7−target are valid bounds (all observed values positive).
- **Search guidance (heuristic, not a proof):** general rank-5 subspace moves must change both the D153 block and its coupling to the line block; row GL and column sign flips/permutations are exact gauge redundancies (do not create new metric values except order changes on the 12-coordinate block), while coordinate order within the D153 block is the only sequential lever for a fixed product code. Mutations should be filtered by rank-5, hitting (projective line coverage), then exact D-trie evaluation of Rphi (φ two-level, high precision); archive by (D, weight histogram, Rphi) to keep diversity. This member verified the baseline and its theory only — it makes no claim about the global minimum over Gr(5,15)(F7), no new n15 best, no Rphi below .7115789432432655, no Rphi≤0, no negative R2, and no Θ(C7) statement.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| K15_0 rank 5 (RREF pivots 0,1,2,3,12); hitting bad 0/16806; projective-line equivalence; d=3; 2801 lines all class-covering | verified | `scripts/01_verify_K15.py`; `outputs/01_verify_K15.json` |
| D=K^⊥∩box has 459 elements (MITM = DP = full 3^15 scan); weight histogram; D=D153×D3 | verified | same |
| Rphi .7115789432432655297, R2 .4153175780676180671, RJ .3330457785413005523, Rfull −.0631534692015508999, H−L 1.4701731768522609553; Z,Ea,target,Cfull | verified high precision (Decimal 70) | `scripts/02_metrics_precision.py`; `outputs/02_metrics_precision.json` |
| Recorded baseline values confirmed to double rounding; brief upper Rphi endpoint .7115789432695 is 2.6e−11 high (φ/grid artifact); exact RJ refines recorded by +2.7e−14 (EC=1 boundary float roundoff) | verified | `02_metrics_precision.json: recorded_comparison` |
| Exact factor additivity D153 + line (|Δ|≤7e−68) and product D structure | verified | `02_metrics_precision.json: additivity_decimal` |
| φ(C) two-valued minimiser correctness; float vs Decimal ≤2.2e−16; random/SLSQP checks | verified/analytic | `02_metrics_precision.json: phi_validation` |
| Order/permutation/sign/row-GL invariance theorems; interleaving reduction of K15_0 order optimization to S_12 on D153 | theorem (analytic; contiguous additivity verified numerically; full permutation/interleaving checks drafted in unrun `DRAFT_NOT_RUN_03_invariance_order.py`) | §3; not used as executed evidence |
| Any Rphi below baseline .7115789432432655 or ≤0; new n15 record; global optimum; Θ(C7) | **not claimed / not found in this member** | — |
