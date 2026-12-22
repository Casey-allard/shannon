# c7-e-w3 — Phase 68: n15 D563 baseline verification, direct-sum theory, and exact additive n21/n24 predictions

| Field | Value |
|---|---|
| Member | `c7-pod-e/p68-w3` (Pod E, lead `c7-pod-e`) |
| Phase / timeline | Phase 68 under `tree-6be26c8968d658d3`; **no shared team task id was assigned** (parent brief says board full; proceed under timeline only) |
| Write scope | `runs/phase68/pod_e_entropy/members/c7-e-w3/` only |
| Status | **`PASS` — `all_checks_ok: true`** (54/54 factor checks + 39/39 additivity/product checks = **93/93**); wall 3.67 s + 6.77 s |
| Pinned Python | `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` |
| Corridor | **unchanged**; no unconditional Θ(C7); EOH out of scope |

**One-line result.** The Phase-67 n15 D563 record and both factors (K6_Rphimin, n9 C1) verify exactly from scratch; direct-sum additivity (rank, hitting iff both, D Cartesian product, all residual metrics) is proved and verified block-level and on the explicit constructed `K21 = K15 ⊕ K6min` (rank 7, D 6193, hitting bad 0 / 823542) and `K24 = K15 ⊕ n9 C1` (rank 8, D 23083, hitting bad 0 / 5764800); direct full-product Decimal-80 tries reproduce the additive predictions to `< 1.6e-75`. The predicted **R_phi** values are `0.98433236039234434345…` (n21) and `1.11716774720011635885…` (n24), strictly lower than the quoted Phase-63 records `.9887710714387481` and `1.1181765605792284` by `0.0044387110464037` and `0.0010088133791120` respectively. Only R_phi (the record objective here) is claimed to improve; R2/R_J/R_full signs are reported raw and do **not** all improve. Finite-n statements only.

---

## 0. Artifacts and reproduction

Run from `runs/phase68/pod_e_entropy/members/c7-e-w3/`:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_factors.py        # 3.67 s
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_additivity_predictions.py # 6.77 s
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_build_submission.py       # builds JSON digest
```

- `scripts/own_lib.py` — own from-scratch GF(7)/hitting/MITM/DP/full-scan D and float + Decimal-80 trie/phi library (copied from this member's Phase-67 code; **no imports from other members**).
- `scripts/01_verify_factors.py` → `outputs/01_factors.json`, `01_factors.log`, `01_factors.run.log` — 54 checks: RREF/rank/pivots, brute hitting + projective reformulation, MITM + DP (+ full 3^15 for n15) D, float and Decimal-80 metrics, brief comparisons.
- `scripts/02_additivity_predictions.py` → `outputs/02_additivity_predictions.json`, `02_additivity_predictions.log`, `02_additivity_predictions.run.log` — 39 checks: hitting-iff-both counterexamples, constructed K21/K24 RREF/rank/pivots, MITM D vs Cartesian product, histogram convolution, **brute hitting over every nonzero codeword**, direct full-product Decimal-80 and float tries vs factor sums, level-by-level collision identities, record comparisons, brief predicted-value comparison.
- `scripts/03_build_submission.py` → `outputs/00_summary.json`, `submission.json`.
- Decimal precision 80; 60 significant digits stored in outputs. Only files under `members/c7-e-w3/` were written; `-B` leaves no bytecode.

---

## 1. Factor verification (`01_verify_factors.py`, 54/54)

All three inputs are the brief's canonical RREF rows in identity coordinate order.

| Factor | rows (RREF) | rank | pivots | brute hitting bad / nonzero | D | D weight histogram |
|---|---:|---:|---|---:|---:|---|
| n15 D563 final | 5×15 | **5** | `[0,1,2,5,9]` | **0 / 16806** (hit min 1, max 10) | **563** | `{0:1, 3:2, 4:4, 5:10, 6:12, 7:28, 8:44, 9:70, 10:98, 11:100, 12:106, 13:66, 14:20, 15:2}` |
| K6_Rphimin | 2×6 | **2** | `[0,1]` | **0 / 48** (hit min 1, max 4) | **11** | `{0:1, 3:2, 4:2, 5:4, 6:2}` |
| n9 C1 | 3×9 | **3** | `[0,1,6]` | **0 / 342** (hit min 1, max 6) | **41** | `{0:1, 3:2, 4:2, 5:8, 6:8, 7:8, 8:10, 9:2}` |

- **Hitting:** brute force over all `7^rank − 1` nonzero codewords gives bad 0 for all three; the independent projective-line check (`hitting` ⇔ every line meets all three classes `{±1},{±2},{±3}` ⇔ 0 bad multiples) agrees per line and in total.
- **D:** MITM gives the sizes above; exact syndrome-DP weight histograms equal the MITM histograms for all three; for n15 a **full `3^15 = 14,348,907` scan** gives D=563, row-for-row and set-equal to MITM (3.38 s). So `D = K^⊥ ∩ {0,±1}^n` and D=563 are confirmed three ways.
- **n9 weight histogram note:** n9's weight-1 and weight-2 bins are empty (min nonzero weight 3), consistent with `{0:1,3:2,4:2,5:8,6:8,7:8,8:10,9:2}` summing to 41.

**Exact Decimal-80 values (authoritative; 60 significant digits in JSON):**

| Quantity | n15 D563 | K6_Rphimin | n9 C1 |
|---|---:|---:|---:|
| **R_phi** | **0.687484956050986319391373981148873460695794098531819743712887** | 0.296847404341358024059324325867059632574546522483747689393278 | 0.429682791149130039462831578363108253811694013088059108811936 |
| **R2** | 0.425035448063414337260328637328015121714577637144884584261382 | 0.171954789949563063174946768997488733331196071623684327926293 | 0.261451487651481126671171644344234342559060024804810365721678 |
| R_J | 0.307963841574792483308590246202762457975574201092090236852401 | 0.145891019450064142599753279037418891017162165695358657580695 | 0.202629573137668253262914144376376527412717732164944777476417 |
| R_full | −0.274974975057751357858569838289702767674224139143260380611154 | 0.0481711110785466543398615848344711051767961009289019043248551 | −0.0471444425205581817348169035891469285451503956194429595782646 |
| H−L | 1.47017317685226095533157109685695493916735734772077053691222 | 0.588069270740904382132628438742781975666942939088308214764889 | 0.882103906111356573198942658114172963500414408632462322147334 |
| Ea | 5.22864136633608102234187343983436087778265126312563339614944 | 1.77039155760587830976880376179764563414973832636386514881484 | 2.90128785825370660865584026613479403731929506219394187790989 |
| target | 3.07895137957397413007349959731811257790031032243472792345092 | 1.04251738583027643164159843037368928126913835127202725669651 | 1.70845992827600058232625946309812903758398350860363670905675 |
| C_full | 0.0605687373390242447044061207493708815693763885525678975823836 | 0.335985089359850690370110129028074672682897235200688162453452 | 0.189889019427542119660834040010136248472071123710855260058373 |
| Z | 4.34998839313524180696937357932033202379782053539197250499464 | 1.80050876239603944001744751195602632857994342242091739618085 | 2.41597735261585996610915302475978177278699040324138041123675 |

**Agreement with the brief.** All recorded float values match our float trie (and Decimal mirror) within `1.94e-15` (n15), `8.88e-16` (n6), `2.22e-16` (n9) — pure float display rounding. Our exact Decimal `R_phi` begins `0.68748495605098631939…`, matching the brief's exact prefix. Float-vs-Decimal differences are ≤4.44e-15 (n15), ≤4.16e-16 (n6), ≤1.03e-15 (n9). Internal identities hold in Decimal: `R_phi > R2 > 0`, `R_J ≥ R2`, and `H−L = ln Z` to <1e-60 for all factors. The exact values above supersede the brief's float displays for additive predictions; note the brief's n9 R_J display `.20262957313767127…` is ~3e-15 above the exact `.202629573137668253…` (still within float tolerance).

---

## 2. Direct-sum theory (`02_additivity_predictions.py`)

Let `K = K1 ⊕ K2` be block-diagonal with `r_i × n_i` blocks over F7.

1. **Rank.** `rank(K) = r1 + r2`: the two blocks act on disjoint column sets, so the row spaces (and pivot sets, with pivots of block 2 shifted by `n1`) are direct sums.
2. **Hitting iff both.** Nonzero codewords of K are exactly `(c1 K1, c2 K2)` for `(c1,c2) ∈ F7^{r1+r2} \ {0}`. A coordinate lies in `{3,4} ⊂ F7` iff that coordinate of the corresponding block does. Hence
   `bad_nonzero(K) + 1 = (bad_nonzero(K1) + 1)(bad_nonzero(K2) + 1)`
   (the `+1` counts the zero word, which is literally bad under "no coordinate in {3,4}"). Therefore **K is hitting ⇔ K1 and K2 are both hitting**.
   *Counterexample check:* `KBAD = [[1]]` (n=1) has 4 of 6 nonzero multiples bad (not hitting). `KBAD ⊕ K6` (despite K6 hitting) has bad 4 = `(4+1)(0+1)−1`; `KBAD ⊕ KBAD` has bad 24 = `(4+1)(4+1)−1`. Both match the formula exactly.
3. **D product.** `K^⊥ = K1^⊥ ⊕ K2^⊥` (orthogonality separates variables), so
   `D(K) = D(K1) × D(K2)`, `|D| = |D1|·|D2|`, and the weight histogram of D is the **convolution** of the factor histograms (weights add over blocks).
4. **Gibbs/product weights.** With `w(d) = u^{wt(d)}`, `u = 1/(2cos(π/7))`, `Z = Σ_D u^{wt}`, `p(d)=u^{wt(d)}/Z`: since `wt(d1,d2)=wt(d1)+wt(d2)`, `p = p1 ⊗ p2`, so
   `Z = Z1 Z2`, `C_full = C_full,1 · C_full,2`, `Ea = Ea1 + Ea2`, `target = Ea·ln(1/u) = target1 + target2`, `H(p) = H(p1)+H(p2)`.
5. **Sequential-trie additivity.** In the contiguous order (block 1 coordinates then block 2 coordinates), for a block-1 node the conditional distribution of the next symbol depends only on the factor-1 prefix; for a block-2 node `(prefix1, prefix2)` it equals the factor-2 conditional at `prefix2` because `p1` factors out. Thus `EC, E[−ln C], E[φ], E[H]` at block-1 levels equal factor 1's level arrays and at block-2 levels equal factor 2's; the per-level masses also factor. Consequently
   **R_phi, R2, R_J, R_full, H−L are additive** (`R_phi = Σ Eφ − target`, etc.), including the non-obvious `R_J = −Σ_ℓ ln EC_ℓ − target` because `EC` at each block-2 level equals the corresponding factor-2 expected collision.
   `02_additivity_predictions.py` verifies these level identities directly in Decimal (max |difference| 1e-77–1e-78 across all four arrays for both products; see JSON `level_identities`).

The hitting formula, rank additivity and D product are exact algebra; the metric additivity is exact for this product weight structure and is confirmed empirically to Decimal precision.

---

## 3. Constructed products and direct verification

`K21 = block_diag(K15, K6min)` (7×21), `K24 = block_diag(K15, K9 C1)` (8×24); both are RREF in the stated coordinates (full rows in `outputs/02_additivity_predictions.json` / log).

| Check | n21 = n15 ⊕ K6 | n24 = n15 ⊕ n9 C1 |
|---|---|---|
| rank / pivots | **7**, `[0,1,2,5,9,15,16]` | **8**, `[0,1,2,5,9,15,16,21]` |
| D via direct MITM | **6193** | **23083** |
| D vs factor Cartesian product | set- and row-equal, `563·11` | set- and row-equal, `563·41` |
| D weight histogram | equals convolution of factor histograms | equals convolution of factor histograms |
| **brute hitting** | **bad 0 / 823542** (=7^7−1), hit min 1 / max 14 | **bad 0 / 5764800** (=7^8−1), hit min 1 / max 16 |
| bad formula `(b1+1)(b2+1)−1` | 0 | 0 |
| max abs (direct full-product − additive) Decimal-80 | `1.53e-76` | `1.04e-75` |
| max abs (direct float − additive float) | `4.35e-14` | `1.47e-13` |
| block-level EC/EL/EP/EH identities | all ≤`9.69e-78` | all ≤`6.17e-77` |

The direct full-product tries were run on the explicit `D = D15 × Dfactor` lists (6193 and 23083 rows, 21 and 24 levels) in the contiguous identity order; brute hitting enumerated every nonzero codeword in chunks (took <1 s for n24). This independently confirms rank, D product, hitting iff both, and additivity on the actual products. (w1/w2 are expected to add their own construction/brute-force audit; these numbers are w3's own from-scratch verification.)

---

## 4. Predicted additive values and record comparisons

Exact additive values = factor Decimal-80 values summed (Z and C_full multiplied); they equal the direct full-product Decimal-80 trie values to `< 1.6e-75`.

| Quantity | **n21 = n15 ⊕ K6min** (predicted additive, Decimal-80) | **n24 = n15 ⊕ n9 C1** (predicted additive, Decimal-80) |
|---|---:|---:|
| **R_phi** | **0.984332360392344343450698307015933093270340621015567433106165** | **1.11716774720011635885420555951198171450748811161987885252482** |
| **R2** | 0.596990238012977400435275406325503855045773708768568912187674 | 0.686486935714895463931500281672249464273637661949694949983060 |
| R_J | 0.453854861024856625908343525240181348992736366787448894433097 | 0.510593414712460736571504390579138985388291933257035014328818 |
| R_full | −0.226803863979204703518708253455231662497428038214358476286299 | −0.322119417578309539593386741878849696219374534762703340189419 |
| H−L | 2.05824244759316533746419953559973691483430028680907875167711 | 2.35227708296361752853051375497112790266777175635323285905956 |
| Ea | 6.99903292394195933211067720163200651193238958948949854496428 | 8.12992922458978763099771370596915491510194632531957527405933 |
| target | 4.12146876540425056171509802769180185916944867370675518014743 | 4.78741130784997471239975906041624161548429383103836463250767 |
| C_full | 0.0203501926272653859764614107473453383472646123384609978847232 | 0.0115013381412716705912423536140500841273992217823311213860049 |
| Z | 7.83219221816107049173674727921210151187119907629916824495647 | 10.5094734419566001830530413686876890753584346006773760437613 |

Float mirrors: n21 R_phi `0.9843323603923444`, R2 `0.5969902380129774`, R_J `0.4538548610248566`, R_full `-0.2268038639792047`, H−L `2.0582424475931653`; n24 R_phi `1.1171677472001165`, R2 `0.6864869357148955`, R_J `0.5105934147124607`, R_full `-0.3221194175783095`, H−L `2.3522770829636175`.

**Comparison with the quoted prior records** (n21: Phase63 `D153 ⊕ n9 C1`, rank 7, D 6273; n24: Phase63 `D153²`, rank 8, D 23409; values from `PHASE63_RESULTS.json`, n24 R_phi rounded to `1.1181765605792` in the brief):

| Record metric | n21 prior | n21 predicted | Δ (pred − prior) | direction | n24 prior | n24 predicted | Δ (pred − prior) | direction |
|---|---:|---:|---:|---|---:|---:|---:|---|
| **R_phi** | 0.9887710714387481 | 0.9843323603923444 | **−0.0044387110464037** | **lower / improves** | 1.1181765605792284 | 1.1171677472001165 | **−0.0010088133791120** | **lower / improves** |
| R2 | 0.5955178546304474 | 0.5969902380129774 | +0.0014723833825300 | higher | 0.6681327339579282 | 0.6864869357148955 | +0.0183542017569673 | higher |
| R_J | 0.4544241405896790 | 0.4538548610248566 | −0.0005692795648223 | lower | 0.5035891349066128 | 0.5105934147124607 | +0.0070042798058479 | higher |
| R_full | −0.1915491228107609 | −0.2268038639792047 | −0.0352547411684438 | more negative | −0.2888093605804070 | −0.3221194175783095 | −0.0333100569979026 | more negative |

- **R_phi is strictly lower** for both new products; because the record objective is minimizing the positive residual `R_phi` (as in Phase 63/66/67), these are predicted new finite-n records, improving n21 by **0.0044387110464037 (~0.449%)** and n24 by **0.0010088133791120 (~0.090%)**.
- **No multi-metric improvement is claimed:** `all_four_metrics_improve = false` for both. n21 also lowers R_J and makes R_full more negative, but R2 is higher; n24 raises R2 and R_J and makes R_full more negative. Only the R_phi record statement is asserted.
- Brief-predicted floats (`n21 R_phi .984332360392345`, `n24 R_phi 1.117167747200118`, etc.) agree with our exact additive float mirrors within `1.72e-15` / `2.55e-15`; the tiny differences are float rounding in the brief's factor sums (e.g. brief n9 R_J display). Use the Decimal values above.

All R_phi values remain positive (`n15 .68748`, `n6 .29685`, `n9 .42968`, `n21 .98433`, `n24 1.11717`); no `R_phi ≤ 0`, no negative R2.

---

## 5. Scope, overclaim guard, and open items

- **Finite n only.** The constructed n21/n24 codes are explicit finite block-diagonal RREF matrices in identity contiguous order; `R_phi` is positive at every observed n. No claim of global optimality of these codes, no order/interleaving optimization, no proof of a uniform `R_phi` bound, and **no asymptotic Θ(C7) bound or unconditional Θ claim**; the corridor is unchanged and EOH is out of scope.
- **Objective caveat.** Comparisons above are raw per-metric deltas. Only R_phi is treated as the primary residual-minimization objective; R2, R_J, R_full need not improve and do not all improve here.
- **Record basis.** Prior record values are taken from `PHASE68_BRIEF` / `PHASE63_RESULTS.json` and were not re-verified here (this worker's scope is the new n15 factor, theory, and the new n21/n24 products). w1/w2 are expected to independently construct and brute-verify the full products; w3's own direct MITM + Cartesian D, full brute hitting and direct Decimal-80 trie run are already included above.
- **Exactness caveat.** Decimal-80 arithmetic gives ~1e-75 agreement between direct and additive evaluations; displayed 60-digit values are rounded at the last significant digit. Float outputs differ from Decimal by ≤ ~1e-13 (direct n24 float vs additive float `1.47e-13`), so float-only tables should not be compared below ~1e-12.
- **What would change the conclusion:** any error in the factor rows or in RREF/D/hitting verification (all independently re-checked here), or a wrong additive formula (checked algebraically and by direct full-product tries level-by-level). No `R_phi ≤ 0` candidate and no all-n proof is claimed.

---

## 6. Check ledger

| Script | Checks | Result | Wall |
|---|---:|---|---:|
| `01_verify_factors.py` | 54 | **54/54 PASS** | 3.67 s |
| `02_additivity_predictions.py` | 39 | **39/39 PASS** | 6.77 s |
| **Total** | **93** | **all pass** | ~10.4 s |

Key machine-readable files: `submission.json`, `outputs/00_summary.json`, `outputs/01_factors.json`, `outputs/02_additivity_predictions.json`.
