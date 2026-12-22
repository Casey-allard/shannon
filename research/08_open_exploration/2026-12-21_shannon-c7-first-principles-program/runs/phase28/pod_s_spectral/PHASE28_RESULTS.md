# Pod S — PHASE 28 RESULTS (task-153, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase28/pod_s_spectral/`. **Status:** Phase-28 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** enumerate/construct 3D hitting subspaces K≤F7^9 and evaluate
R2/R_phi; explore structural families from n6 orbit5/6; report exact/numeric
minima.

**VERDICT:** No R2≤0 or R_phi≤0 counterexample found. **New lowest numeric n9
R2 = +.006290758767** (w4/w5, below n6 min +.021955432225 but still positive),
at a sheared 3D hitting K from a low-R2 n6 plane; R_J=−.020822570100 and
R_full=+.003175784869 there. **Lowest numeric n9 R_phi found =
+.429682791149** (w4/w5), below w2 fixed-order .45747199 but ABOVE the n6
minimum +.296847404346; no n9 R_phi below n6 min. Direct sums positive:
orbit6 K⊕L3 R2=.271504684115,Rphi=.481310713513; orbit5 K*⊕L3
R2=.111998319064,Rphi=.480685241426; three lines R2=.243753633266,
Rphi=.457471988861. w1 order-interleaving lowers sampled orbit6 minima to
R2=.140976276606,Rphi=.479817881888,RJ=.103382989704; orbit5
R2=.103206643314,Rphi=.464653772400,RJ=.060853091129. w2 all 19,208 rank-1
shears (8 K6 ×2401 cosets, fixed L=(1,2,3), fixed order) min R2=.2437536333,
Rphi=.4574719889,RJ=.1602655203; none nonpositive; shear minima at u=0
direct sum (for those choices). w4 3,125 shear/hill-climb +6,000 local evals
found best R2 .006290758767 and best Rphi .429682791149; 1,874 evals had at
least one of R_J/R_full nonpositive, but no R2/Rphi≤0. w5 independently
recomputed the two best candidates exactly matching and all checks pass.
All values float64 finite sums; hitting exact on enumerated342 nonzero K;
no exact/interval/rational certificate/minimum over all K or all orders.
w3 structure: projection rank r∈{1,2,3}, r1 any shear over hitting image line
(2401 per K6/line), r2/r3 no example/impossibility proof; weight-enumerator/
shear coupling formulas; product additivity. No finite-only Θ claim.

---

## 1. Verified n9 direct sums and order scan (w1,w5)

K9=K6⊕L3, L3=<(1,2,3)> on last3; |K9|=343 (342 nonzero), hitting {3,4}
0 bad, K9∩B9={0}; |K9⊥|=7^6=117,649; exact P9 via Fourier/hitting;
H−L9=6ln7−9lnθ=.8821039061113556.
Block-order values (w1,w5 match):
| base | D size | E[a] | target | C_full | R_J | R2 | R_phi | R_full |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| orbit6 lead K |39|2.776535152101|1.634997724655|.191876770192|.186899977988|.271504684115|.481310713513|+.015904210271|
| orbit5 K* |33|2.534639520717|1.492554432836|.1975078882|.060853091129|.111998319064|.480685241426|+.129422322167|
| three lines |27|2.292743889334|1.350111141017|? |.243753633266|.243753633266|.457471988861|+.243753633266|
(w5 three-lines R2/Rphi/RJ=Rfull=.243753633266; Rphi=.457471988861.)
w1 interleaving/order search: 84 block-preserving interleavings +400 random
full permutations + swap hill-climb (593 evaluated per base; not exhaustive):
- orbit6 min sampled R_J=.103382989704 (order[1,7,0,6,2,8,5,3,4]);
  R2=.140976276606 (order[6,8,7,1,0,5,2,4,3]); R_phi=.479817881888
  (order[0,5,3,8,1,2,4,7,6]); R_full invariant .015904210271.
- orbit5 min sampled R_J=.060853091129 (identity); R2=.103206643314
  (order[0,3,5,7,4,8,1,2,6]); R_phi=.464653772400
  (order[8,1,2,4,6,7,5,0,3]); R_full invariant .129422322167.
All sampled minima positive; no R2/Rphi/RJ≤0 or negative R_full for these
n9 extensions. No proof over all9! orders.

## 2. Rank-1 shear scans (w2,w3,w4,w5)

Rank-1 structure (w3): K0=K6 2D hitting plane in first6; image line L=<w>
in last3. If L hitting (8 hitting lines, e.g.(1,2,3)), any nonzero multiple
hits last3, so **every shear u∈F7^6 gives hitting K=K0+<(u,w)>**; distinct
u mod K0: 7^6/49=**2401 per K6 per hitting line**. Splitting iff u∈K0 mod.
K⊥={(y6,y3): y6∈K0⊥, y3·w=−y6·u}; D9∩K⊥={(d6,d3)∈D6×D3:
d6∈K0⊥, d3·w=−d6·u}; shear couples via dot product.
- w2 exhaustive 2401 shears for all 7 n6 orbits + lead-original (19,208
  evaluations), L=(1,2,3), fixed coordinate order (K6 rows first6 as given,
  L last3). All hitting. Global minima over these: R_J=.160265520280
  (orbit5), R2=.243753633266 (orbit0/2), R_phi=.457471988858 (orbit0/2).
  No R2/Rphi≤0, no RJ≤0. Per key minima R2/Rphi all at u=0 direct sum;
  shears can lower RJ slightly (orbit5 .18512→.16027; lead orig
  .18690→.16374). Minima above n6 .02195543/.29684740. Caveat L/signs/order
  not exhaustive.
- w3 sampled 12 random shears for orbit6/lead and orbit5, fixed order:
  R2/Rphi ranges larger than split (orbit6 R2 .301045–.349537,Rphi
  .505382–.543978; orbit5 R2 .326263–.374547,Rphi .564171–.602811,
  fixed-order orbit5 split here .296515/.540144; note w1/w5 block-order
  .111998/.480685 — values are order/row convention dependent). R_full
  deepens negative: orbit6 shear range Rfull[−.204708,−.094500] (split
  +.015904); orbit5 [−.077177,+.003176] (split +.129422). No R2/Rphi
  smaller than split in these 24 samples; not exhaustive.
- w4 broad shear search: 101 n6 hitting bases (40 lowest R2,40 lowest Rphi,
  25 random, lead) × (zero+24 random shears) +300 hill-climb mutations per
  objective = **3,125 main evaluations +6,000 additional local mutations**;
  coordinate order fixed 0..8. Confirms shears can lower R2 below n6 min:
  **best R2 = +.006290758767**; best R_phi=+.429682791149. 1,874 evaluations
  had at least one nonpositive R_J/R_full; **no R2/Rphi≤0**.

### Best numeric candidates (w4; independently verified w5 exact match)

| candidate | K rows (9 coords) | D size | E[a] | target | C_full | R2 | R_phi | R_J | R_full |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **best R2** | [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]] |39|2.801243955546|1.649547815037|.191527553174|**+.006290758767**|.516431574789|−.020822570100|+.003175784869|
| **best R_phi** | [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]] |41|2.901287858254|1.708459928276|.189889019428|+.261451487651|**+.429682791149**|+.202629573138|−.047144442521|

- Best R2 is a shear (φ=[[1,6],[0,1],[0,1]]) of n6 base v1=(4,5,0,2,5,1),
  v2=(5,3,4,5,5,6), base R2=.044034952792,Rphi=.331307186613; shear lowers
  R2 to .006290758767 (below n6 min .021955432225) but raises Rphi to
  .516431574789. R_J negative, R_full positive there.
- Best R_phi is a shear (φ=[[3,0],[6,3],[0,4]]) of n6 base
  v1=(6,4,4,4,2,1),v2=(6,6,1,4,2,2), base R2=.171954789950,
  Rphi=.296847404341 (n6 min); shear raises Rphi to .429682791149 (below
  w2 fixed-order .45747, above n6 min .296847); R_full negative,R_J positive.
- w5 independently recomputed both: hitting 342 nonzero 0 bad; D39/D41;
  values match to displayed digits. Float64 finite sums; no interval/rational
  exact minimum over all K/orders.

## 3. Structure/theory (w3)

Projection π:K→F7^3 last3; r=rankπ; K0=K∩(F7^6×0), dimK0=3−r. Hitting ⇒
K⊂A9 ⇒ uniform K⊥ exact P9 u1 minimizer (Fourier zero modes). K0 must be
hitting in F7^6; Alon–Füredi dimK0≤2 ⇒ r∈{1,2,3}.
- r=1: K0 one of 7 n6 orbits; image line L. If L hitting line, any shear
  works (above). If L non-hitting, bad a require affine coset au+K0 disjoint
  B6 (open).
- r=2: K0 1D hitting line in F7^6; W=π(K) 2-plane in F7^3. No 2-plane in
  F7^3 can be hitting (AF dim≤1), so W has bad w∈B3; entire affine line
  v_w+K0 over w must avoid B6. Existence needs B6-avoiding affine cosets;
  not constructed/not proved impossible.
- r=3: K graph of A:F7^3→F7^6; all 215 nonzero t∈B3 need At∉B6; no kernel.
  No example found (w4 random general 0/3000; w3 not constructed); no
  impossibility proved.
Weight enumerator: N_a=|{d∈D9∩K⊥:a(d)=a}|; Z=ΣN_a u1^a=7^6θ^-9;
E[a]=ΣaN_a u1^a/Z; C_full=θ^18ΣN_a u1^{2a}/7^12; target=E[a]ln(1/u1);
R_full=−lnC_full−target; R2/Rphi prefix-DP of weighted D9∩K⊥.
Product additivity for splitting K=K0⊕L: weight counts convolve; Z,Cfull
multiply; R_full,R_J,R2,Rphi add. Shear D coupling above. Rate≤1/3 cannot
reach ρ*; no all-n positivity proof. R_full negativity deepens under shears
(w3, orbit6 down to −.2047); R_J already negative at n6 P6; R2/Rphi remain
positive in every tested plane.

## 4. Audit (w5 final)

pass:true,audit_complete:true,early false superseded,discrepancies empty.
Independent D-trie evaluator verified direct sums, w1 order minima, w2
19,208 shears fixed order minima/no nonpositive, w4 best R2 .006290758767 and
best Rphi .429682791149 exactly (hitting 342 nonzero 0 bad; D39/D41; all
metrics match), w3 rank structure. No R2/Rphi≤0; float64 finite sums; no
interval/rational certificate; no finite-only Θ claim.

## 5. Status/gaps

**Established numeric:** n9 direct sums positive (orbit6 R2 .2715046841/
Rphi .4813107135; orbit5 .1119983191/.4806852414; three lines
.2437536333/.4574719889); order interleaving lowers sampled minima to orbit6
.1409762766/.4798178819, orbit5 .1032066433/.4646537724; w2 all2401 shears
(8 K6 fixed order) min R2 .2437536333,Rphi .4574719889,RJ .16026552; w4 best
R2 **+.006290758767** (below n6 min .02195543, positive), best Rphi
**+.429682791149** (above n6 min .29684740); best R2 has RJ−.02082257,
Rfull+.00317578; best Rphi has RJ+.20262957,Rfull−.04714444. All hitting K
verified; no R2/Rphi≤0. **Open:** no exact/rigorous global minimum over all
3D hitting K or all coordinate orders; r2/r3 examples not constructed;
no non-hitting-image-line r1 scan; no positivity proof for R2/Rphi; n9
sampling not exhaustive; no finite-only Θ claim. Corridor unchanged.

## 6. Files

`PHASE28_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n9_split_verify/`,
`w2_n9_extensions/`, `w3_n9_structure/`, `w4_n9_search_opt/`,
`w5_phase28_audit/`.
