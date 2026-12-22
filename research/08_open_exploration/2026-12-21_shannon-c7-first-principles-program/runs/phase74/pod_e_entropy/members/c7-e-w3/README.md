# Phase 74 / Pod E / `c7-e-w3` — ordered n21 D7317 baseline verification, theory/order guidance, prefix-focused order search

**Scope:** write only under `runs/phase74/pod_e_entropy/members/c7-e-w3/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Role:** w3 independent baseline verification, symmetry/order/neighborhood guidance, and order search.
**Result: all 99 checks pass** (`01`: 57, `02`: 37, `03`: 5). **No new best; baseline verified exact.**
Corridor unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.

> **Headline.** The Phase-74 brief matrix is independently verified directly from its full 7×21 rows:
> canonical RREF, **rank 7**, **pivots `[0,1,2,3,5,8,12]`**, nullspace dim 14,
> **hitting bad 0 / 823,542**, **D = 7317**, and exact Decimal-80/100 metrics
> **`R_phi = 0.9677050396321498135101093863902315231253010962773451908963812690806520143682023`**,
> `R2 = 0.6110491316828530150437952579627502008988507311949126899037663714449000908049563`,
> `R_J = 0.4487898937206469832463461780483162809797556867689294080520169371248077922776806`,
> `R_full = -0.4190825992904501716426476377377149104081208340643336233406351870835310165895652`.
> The order landscape around the baseline has a huge exact tie plateau (last 11 positions, 11! orders);
> the baseline is a strict one-move local optimum modulo that plateau. The Hamming-1 single-entry RREF
> neighborhood has 425 hitting survivors, 0 improving R_phi, 19 equal neighbors all sign-gauge echoes.
> A prefix-focused search over 6,206 unique orders found **no new best**.
> w3 claims no new generator/D, no new order, no R_phi ≤ 0, no all-n proof, no Theta claim.

## 0. Reproduction

```bash
cd runs/phase74/pod_e_entropy/members/c7-e-w3
bash scripts/run_all.sh
# 01 ~12 s, 02 ~6 min (shared machine), 03 ~5.4 min, 04 instant
```

- `scripts/own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py` — w3's own from-scratch GF(7)/RREF/nullspace/MITM/syndrome-DP/trie/Decimal/phi library, copied from this member's own Phase-73 directory; **no w1/w2/w5 evaluator imported**.
- `scripts/baseline74.py` — brief-pinned ordered rows and brief decimal/float values.
- `scripts/01_verify_baseline.py` → `outputs/01_verify_baseline.json` (57 checks).
- `scripts/02_guidance.py` → `outputs/02_guidance.json` (37 checks).
- `scripts/02b_fix_natural_order.py` — one-time repair of the "previous Phase-73 natural order" fields after the first 02 run compared identity with identity; source 02 is patched, so a fresh rerun reproduces the corrected values. All other guidance fields were unaffected.
- `scripts/03_order_search.py` → `outputs/03_order_search.json` (5 checks).
- `scripts/04_build_submission.py` → `outputs/00_summary.json`, `submission.json`.
- `scripts/run_all.sh` runs 01–04 only.

## 1. Baseline — parsed from `PHASE74_BRIEF.md` line 8 and verified independently

| property | value |
|---|---|
| matrix | 7×21, canonical RREF (entries in F7), equals hard-coded brief copy |
| rank / pivots | **7** / **[0,1,2,3,5,8,12]** |
| nullspace | dim 14, rank 14, basis in kernel |
| hitting brute (all nonzero codewords, two implementations) | **bad 0 / 823,542**; hit min/max 1/14; sum 4,941,258 |
| per-coordinate hits | all 21 equal `2*7^6 = 235,298` |
| hit histogram | `{1:720, 2:9524, 3:43462, 4:107198, 5:169102, 6:185042, 7:151114, 8:93388, 9:43998, 10:15268, 11:3850, 12:760, 13:108, 14:8}` |
| single-hit / critical words | 720; by coordinate `[22,6,24,50,96,4,4,4,92,48,94,46,2,2,22,44,48,6,6,2,98]` |
| codeword min weight | 3 |
| **D = K^⊥ ∩ {0,±1}^21** | **7317**; kernel-exact, zero present, negation-closed, no duplicates |
| D weight histogram | `{0:1,3:2,4:6,5:14,6:18,7:44,8:72,9:134,10:254,11:360,12:532,13:718,14:894,15:1186,16:1326,17:1026,18:526,19:172,20:30,21:2}` |
| D cross-checks | own MITM == second MITM at splits (10,11),(11,10),(9,12); exact syndrome-DP weight histogram matches (size 7317) |
| hitting projective check | 137,257 lines; per-line formula matches brute; 0 bad multiples |

**Exact Decimal metrics (80 significant digits; Decimal-80 vs Decimal-100 max abs diff `1.947e-76`):**

| quantity | value (80 digits) |
|---|---|
| R_phi | `0.9677050396321498135101093863902315231253010962773451908963812690806520143682023` |
| R2 | `0.6110491316828530150437952579627502008988507311949126899037663714449000908049563` |
| R_J | `0.4487898937206469832463461780483162809797556867689294080520169371248077922776806` |
| R_full | `-0.4190825992904501716426476377377149104081208340643336233406351870835310165895652` |
| HminusL | `2.0582424475931653374641995355997369148343002868090787516771115964535892119807207` (see JSON) |
| Ea / target / Z / C_full | see `01_verify_baseline.json` |

- Float trie: `R_phi=0.9677050396321736` (inside brief range `.9677050396321487–.9677050396324391`), `R2=0.6110491316828597`, `R_J=0.44878989372058875`, `R_full=-0.419082599290439`; printed brief floats Ea/target/C_full/Z/Rfull agree within `~1e-12` or better.
- `R_phi > 0`, `R2 > 0`, `R_phi >= R2 >= R_J`, `R_phi <= HminusL = ln Z`, all metrics `>= -target`, `R_full <= ln|D|-target`, `R_phi <= 21 ln7 - target`, `R_phi > n9 0.429682791149`.
- Versus previous Phase-73 natural-order baseline: `delta R_phi = -0.00174546450041955247298682930355...`; `delta R2 = +8.06325990858e-5` (trade-off: R2 slightly worse; R_full/HminusL order-invariant).

**Precision-level observation on the brief's Decimal-70 strings.** The brief's tick strings agree with the converged Decimal-80/100 values through at least the first **65 decimal places** (`R_phi`, `R2` 65; `R_J` 67; `R_full` 66) and differ only in their trailing **<=4 digits** (~1e-66). The brief matrix itself reproduces our converged values, so this is a trailing-digit rounding/precision artifact of the brief's Decimal-70 evaluation, not a witness discrepancy. w3 reports the converged Decimal-80/100 values above and keeps all comparisons at 65+ digits.

## 2. Theory guidance

**Sign-gauge reconciliation with Phase-73.** The Phase-74 brief ordered RREF differs from Phase-73 w3's ordered RREF (`K_P73_GAUGE`, entry (5,11)=1) in exactly one entry: brief `(5,11)=6`. With `s in {±1}^21` equal to `-1` at coordinates `{3,4,8,10,16,20}` and `+1` elsewhere:
`RREF(K_P73_GAUGE * diag(s)) == K_brief`, `D_brief = diag(s) D_P73` as sets, and all metrics are exactly invariant. So the two matrices describe the same ordered code in two coordinate sign gauges; the brief's 6 vs Phase-73's 1 is pure gauge.

**Exact gauges (no new D, no R_phi change):**
- Row operations `GL(7,7)` (3 random trials): RREF, D set and R_phi unchanged.
- Coordinate sign flips: all 21 single flips invariant; 6 direct-MITM single/multi-sign trials satisfy `D' = diag(s)D`, R_phi invariant.
- Non-sign single-column scalings `s∈{2,3,4,5}` over all 21 columns: **0 / 84 survive hitting** (bad range 2..98; bad equals the single-hit count at that coordinate).
- Coordinate permutations preserve rank/hitting/|D| but **not** R_phi: swapping baseline positions 0,1 gives R_phi `0.9985012232520329` (`+0.030796`), same D=7317.

**Hitting fragility.** 720 single-hit words (plus 9524 two-hit words). Most critical coordinates: `20 (98), 4 (96), 10 (94), 8 (92), 3 (50), 16 (48), 9 (48), 11 (46), 15 (44), 2 (24)`. Single-entry RREF edits are hitting-safe only if they keep all critical words hit; this is used in §3.

**Trie / prefix structure (baseline identity order `[0,1,...,20]`, which IS the Phase-74 record order).**
- Nodes by level 1..21: `[3,9,27,81,243,729,2187,3159,5875,7113,7113,7317,7317,...]`; first injective level **12**.
- After the first **10** coordinates (labels 0..9): **6909 singletons + 204 pairs**. Among the remaining labels, only `{11,15,16,20}` split any pair (each splits all 204); labels `{10,12,13,14,17,18,19}` split none.
- Hence the residual Ephi contribution is `0.01517029068072...` for the next active coordinate, and it is the same wherever that coordinate appears: **any permutation of positions 10..20 is an exact tie (11! plateau)**. R_phi depends on the ordered first-10 prefix and on whether the remaining set contains a completing coordinate.
- Ordered vs previous natural order (the Phase-73 natural order read on the brief coordinates is the inverse permutation `q=[0,3,1,2,5,4,6..20]`; trie value `0.96945050413259...`): nonzero Ephi level deltas are levels 2..6 (roughly `-0.00822,+0.02723,-0.02021,+0.03029,-0.03083`), summing to `-0.00174546`; later levels agree (level 12 = `0.01517029068`).

## 3. Order landscape around the baseline (identity order; float trie, exact Dec-60 spot checks)

| move family | moves | unique orders | improving | equal (1e-12) | worse | min | max | mean |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| adjacent swaps | 20 | 20 | **0** | 10 | 10 | 0.96770504 | 1.16112558 | 0.9865885 |
| all transpositions | 210 | 210 | **0** | 55 | 155 | 0.96770504 | 1.33413087 | 1.0500268 |
| all single-element insertions | 420 | 400 | **0** | 110 | 310 | 0.96770504 | 1.38961357 | 1.0214661 |
| all reversals | 210 | 210 | **0** | 55 | 155 | 0.96770504 | 1.62800880 | 1.1050462 |
| random permutations | 400 | — | **0** below | — | — | 1.06923398 | 1.72785310 | 1.4124859 |

- Equal moves are **exactly** the swaps wholly inside positions 10..20 (55 transpositions = C(11,2), 10 adjacent swaps, 110 directed insertions, 55 interval reversals). No cross-boundary move ties. This is the 11! plateau predicted by the trie structure.
- Decimal-60 spot checks: swapping positions 10,11 or 19,20 gives delta exactly `0e-59`; adjacent swap positions 4,5 gives R_phi `0.96824304040271644264694864754804761657958006650445955644924` (`+0.0005380007705666`).
- **Conclusion:** baseline identity order is a strict one-move local optimum for transpositions/insertions/reversals **modulo the exact 11! plateau**; no one-move order improves R_phi. Guidance: prefix-aware search should move coordinates into/within the ordered first-10 prefix; moves confined to positions ≥10 only waste evaluations on ties.

## 4. Hamming-1 single-entry RREF neighborhood at fixed order

882 candidates `(i,j,v)`, `v ≠ K[i,j]`; all 882 preserve rank 7. Hitting predictor validated by direct scan on 4 survivors + 4 non-survivors; **425 hitting survivors**. For every survivor, D was assembled exactly from syndrome cosets and validated set-for-set against direct own MITM on 8 samples.

- **Improving R_phi: 0**; equal within 1e-10: **19**, all 19 sign-gauge equivalents; non-gauge equal: 0. So baseline is a strict single-entry RREF local optimum for R_phi at fixed order.
- R_phi range `[0.9677050396321656, 1.3040485168168532]`, mean `1.08575372`, median `1.07599242`. D range `[5889, 8923]`, mean `7616.6847`; `corr(D,R_phi)=+0.3933`.
- Best nontrivial neighbor: `(i=0,j=17,v=0)`, D=7423, float R_phi `0.9770711226474686` → Decimal-80 `0.9770711226474278449053444526047464330816681181416450958278491168288669274680057` (`+0.009366` vs baseline); its R2 `0.590044735590530...` and R_J `0.439418745065941...` improve while `R_full=-0.3826...` worsens — **do not screen on R_phi alone or on one metric alone**.
- Best R2 neighbor `(4,12,2)`: D=5945, R2 `0.4557440426`, R_phi `1.0401578564`. Best R_full neighbor `(5,9,4)`: D=8039, R_full `-0.6193027762`, R_phi `1.0672924252`.

**Caveat:** this neighborhood is fixed-order, single-entry RREF edits; it is representation/gauge dependent and does not cover multi-entry edits, column shears, sign flips (gauge), lifts, crossover, restarts, or order changes.

## 5. Prefix-focused order search (`03_order_search.py`)

- All **240** 3-cycles inside the first 10 positions: no improvement; best delta `+0.000446218`.
- One full **630-move** wide one-move pass (transpositions + insertions): no improvement (best delta 0).
- **6 seeded simulated-annealing chains x 1000 evaluations** with prefix-aware moves (prefix transpositions, prefix/later swaps, insertions, prefix reversals), from the baseline and random starts. Chain results (best R_phi): `[0.9677050396321736, 0.9811771248325218, 0.9677050396321736, 0.9681512576098914, 0.9744505256564926, 0.9743496938017362]`. Chain 2 (random start) rediscovered the baseline value in a plateau order; no chain beat it.
- **6,206 unique orders evaluated**; **no new best found**. Best reported witness remains the verified baseline identity order.

## 6. Honest limits / no overclaim

- w3 independently verified the ordered baseline and bounded the local landscape; w3 claims **no new generator, no new D, no new order, no R_phi ≤ 0**.
- Order landscape is exact for the listed exhaustive one-move sets and 400 random permutations; it is not a global optimum proof over `S_21`.
- The 11! plateau is specific to the baseline first-10 prefix `[0..9]`; other prefixes differ.
- Hamming-1 results are fixed-order, gauge-dependent, and do not rule out multi-entry/shear/lift/crossover/restart improvements.
- Brief Decimal-70 trailing <=4 digits differ at ~1e-66 from converged Decimal-80/100 values; the witness itself matches.
- R_phi remains positive (~0.967705), far above n9 (~0.429683); finite n21 witness only, no all-n proof, no Theta bound changed, EOH out of scope.
