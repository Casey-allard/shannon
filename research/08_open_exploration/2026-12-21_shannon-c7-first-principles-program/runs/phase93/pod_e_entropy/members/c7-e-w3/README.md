# Phase 93 — c7-e-w3: independent baseline, order/feasibility, F1/F2 mixing formulas, propagation, candidate validator

**Status: COMPLETE.** Executed script checks (fresh Phase93 outputs): **01 = 46/46; 02 = 11/11; 03 = 6/6; 04 = 29/29; 05 = 25/25; 07 = 5/5**, plus standalone validator self-tests **06 baseline 10/10** and **06 F1 w2star signs 10/10 + 10/10**. All pass.
Finite / exact-at-stated-scope verification only: **no global proof, no all-n proof, no unconditional Θ(C7); corridor unchanged.** No lower n27 found; no R_phi ≤ 0; baseline remains the record.

Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Fresh Phase-93 seeds (distinct from all prior phases): **930031, 930033, 930035, 930037, 930039, 930041** (02/07 order chains/random perms), **930051** (04 product hit samples), **930067** (03 gauge samples), **930101, 930103, 930104** (05 mixing candidates), **930201..930210** (07 SA/ILS chains), **930231** (07 DP microbenchmark).

---

## 1. Current n27 baseline independently verified (01, 46/46 PASS)

Parsed `K18` and `KORDER` directly from `PHASE93_BRIEF.md`, built `K27 = blockdiag(K18, K_ORDER)`; matches the hard pin. `K27` sha256 own = `c1c2e4dcaa11605de345a56f5498af0ebd70ab91140bd2cce6486e529c9a21bb`.

- **Rank / RREF:** K27 is canonical RREF, **rank 9**, pivots **[0,1,2,3,5,9,18,20,22]**, nullspace dim 18. K18 rank 6 pivots [0,1,2,3,5,9]; K9 rank 3 pivots [0,2,4].
- **Hitting:** direct exhaustive scan of all `7^9 − 1 = 40,353,606` nonzero coefficient vectors: **bad 0**, hit_min 1, hit_max 18; hit histogram equals exact convolution of the factor hit histograms (`n18`: bad0/117,648; `n9`: bad0/342) plus the zero word; single-hit words = 476 + 66 = 542.
- **D = K^⊥ ∩ {0,±1}^27 = 97,243:** computed four ways that agree on the exact row set — factor MITMs (`|D18|=2069`, `|D9|=47`), Cartesian product `D18×D9` (97,243 kernel-checked, unique, zero present, negation-closed, weight hist = factor convolution), and two **direct full-K27 MITMs** splits (13,14) and (14,13). Weight histogram shares `01_verify_baseline.json`; rows sha256 `f8ae0987957c842c8498c88b8632ef8ff1d5dc0264f40d2f92169934f741de8d`; **digest lex `cd1f409ff0f30279c0645c4ee0b7ae910603e57104fd7c05e97601bad36dd946`** (matches Phase90/91 tokens).
- **Exact Decimal (fresh factor Decimal220 + additive; full-D direct Decimal120 agrees <1e-105):**
  - `R_phi = 1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146689181108880061221287344795640826222399906062200307579236643454621346368408035713056644135701239402934061994506060893474809435838…`
  - `R2 = 0.66376492229732290138057619914217757984469497476335338874899238088768703048239967527634930868396302576676180607230223890919692263134457803544645521194075071046535959142270629126508461058865623496039687595874943112378500912654365511303097086… > 0`
  - `R_J = 0.45875967978467033685499240384113620385503403325971702664807311591528603558933646060206201311215699285365236530447257141508379061318246650592991822380667020557062224631791607328526332534956122607501427326927872867738596255229212217231070337… > 0`
  - `R_full = −0.49065779007062331960689322677910904316251840032654433241788218694101274167026583476682002952257831468320317270733311897600893347851102950644285555793116601052570653156708239109024741810638906277567800581667963153390591175204067717449771485… < 0`
  - `Ea = 9.402983011123714768…`, `target = 5.537065077863116234…`, `Z = 14.10193071756907996786…`, `C_full = 0.00643240175084749058285…`, `HminusL = 2.64631171833406971959… = ln Z`.
  - Fresh additive matches Phase90 Pod V `AUTH27` tokens to **<1e-170**; direct full-D Decimal120 matches additive to <1e-105.
- **Phase93 brief decimal-token precision finding (honest note):** the brief's printed long tokens are ~180-significant-digit values. `R_phi` agrees with the exact value for the first **178 decimals**; the brief's last printed digit is `5` whereas the exact continues `…43454621346368…`. `R2` agrees for the first **177 decimals**; the brief's last two printed digits `24` differ from exact `…08…` (`…70629126508461…`). The short tokens agree except last-digit rounding (R_J 20/20, R_full 19/20, Ea 18/18, target 18/18, C_full 20/20, Z 17/18, HminusL 16/18 matched decimals). The exact values are the fresh Decimal220/AUTH27 values above; the brief tails should not be quoted as exact digits.

## 2. Order / interleaving analysis (02, 11/11 PASS; 07, 5/5 PASS)

Theorem (verified numerically; prior art Phase81): for `K=blockdiag(K1,K2)`, `D=D1×D2`, `p=p1×p2`, for **any** coordinate permutation π, `R_phi(π)=R_phi1(π|1)+R_phi2(π|2)` (R2/RJ additive; Rfull order-independent).

- **Exact n9 factor order DP** over Boolean lattice (512 states) + explicit all `9!=362,880` orders: identity is global R_phi optimum with **120 optimal orders**; opt total cost `2.2109563940723604`. R2- and RJ-optimal order sets also have 120 orders but different lex-smallest orders (secondary optima are worse in R_phi).
- **Exact interleaving grid DP** over all `C(27,9)=4,686,825` interleavings of the fixed natural internal orders (190 states, 2.35 s): `R_phi` min = max = `6.776179068738122` (spread `2.43e-13`); every state cost equals the corresponding factor level cost (max dev `<1e-12`); all interleavings are neutral.
- **12 random full 27! permutations** (seed `930031+77`): `R_phi27 = R_phi18(π|18)+R_phi9(π|9)` within max dev `1.16e-12`; reversed block order neutral.
- **n18 heuristic order search (fresh seeds 930031..41), all 18! not exhausted:** all **306 insertion moves** (0 strictly lower, 72 ties at 1e-12), all **153 transpositions** (0 lower, 36 ties); **6 SA chains × 1,800 steps = 10,800 evals**, no lower (best = baseline `0.8201487036600259`, other bests 0.8243/0.8257/0.82016).
- **Deeper heuristic (07, seeds 930201..10):** exhaustive neighborhoods of identity, **3,148 moves** = 306 insertions + 153 transpositions + 153 segment reversals + 1,632 3-cycles + 904 block transpositions (length 2–5): **0 strictly lower**; **10 SA/ILS chains × 2,600 steps = 26,000 evals** with a richer move set and periodic restarts: **0 strictly lower**, best = baseline. Total deeper evals 29,148.
- **Exact 18!/27! order optimality is NOT proved.** The exact subset DP over `2^18=262,144` states was NOT run; 07's timing probe measured 0.01551 s per state's all-next-cost computation, extrapolating to ~4,066 s serial (before any DP bookkeeping), reported for context only (`outputs/07_n18_order_deep.json`). Exact n9 and interleaving DP statements are exact at their stated scope.

## 3. Feasibility / guidance on n27 (03, 6/6 PASS)

Critical single-hit words (baseline): **476** pure-n18 + **66** pure-n9 = **542**; any mixed-nonzero coefficient word already has ≥2 hits. A modification changing only column j can make a codeword bad only from baseline single-hit words at column j.

- **Single-entry edits** `K[i,j]:=v`: **1,006 feasible** (358 inside-block, 648 cross-block); exact allowed values per (i,j) in `outputs/03_feasibility_guidance.json`.
- **Single-column replacements** (whole column in F7^9): feasible vector counts per block exact; **total 83,351,744 feasible vectors** (`sum cnt6 * 7^3 + sum cnt3 * 7^6`).
- **Single-column shears** `K[:,j] += s K[:,k]`: **2,992 / 4,212 feasible** (1,048 same-block, 1,944 cross-block).
- **Non-sign column scalings:** all **108** (27 cols × s∈{2,3,4,5}) break hitting (min bad ≥1).
- **Exact gauges:** 20 random GL(9,7) row mixes, all 432 row shears, all 36 row swaps preserve RREF/rowspace → exact D/hitting/metric ties; ±1 column sign scalings are exact relabel ties.
- These are exact feasibility counts only; **no candidate is claimed from guidance** (structural search is w1/w2 scope).

## 4. Propagation, thresholds, n57/n60 definitions (04, 29/29 PASS)

Fresh factor recomputation n9/n15/n18/n21: ranks 3/5/6/7, D 47/563/2069/7721, hitting bad0; fresh Decimal280 matches stored factor Decimal180 tokens (n9/n15/n18/n21) to <1e-160.

| n | composition | rank | D | R_phi (exact additive Decimal280) |
|---|---|---:|---:|---|
| 30 | n21⊕n9 | 10 | 362,887 | 1.365863097384830186889… (unchanged) |
| **48** | **n21⊕n27 = n21⊕n18⊕n9** | **16** | **750,813,203** | **2.186011801044858352746821745216580275…** (unchanged; matches Phase89 ref <1e-150) |
| 51 | n21²⊕n9 | 17 | 2,801,850,527 | 2.312760907552949395373… (unchanged; matches ref <1e-150) |
| **57** | **n21²⊕n15** | **19** | **33,562,592,483** | **2.581280576387224736359533788862168234480593472088…** |
| **60** | **n21²⊕n18** | **20** | **123,341,037,029** | **2.713944323996266582825927697286675651931207108336…** |

- **n57/n60 definitions:** best known n57 = **n21²⊕n15** (also n21⊕n36), best n60 = **n21²⊕n18** (also n21⊕n39/n18⊕n42), matching Phase91 Pod V authoritative tokens to <1e-160. They are newly recorded additive minima (no explicit prior record found), **not strict improvements**, and **independent of n27**.
- Brief guesses corrected: `n30⊕n27 = 2.6049770882615693…` is worse than best n57; `n30² = 2.7317261947696604…` is worse than best n60.
- **Any valid lower n27 record x = R_phi(n27_new), by Δ = current − x:** **n48 improves automatically and exactly** (`n48_new = n48_current − Δ`, n48=n21⊕n27). n30/n51/n54/n57/n60 do NOT change automatically.
- Thresholds `x <` to beat the best known:
  - n51 via `n27+n24`: **x < 1.2133724344311798628549…**
  - n57 via `n30+n27`: **x < 1.2154174790023945494705…**
  - n60 via `n27+n33`: **x < 1.2079582335385321686788…**; via `n27+n24+n9`: x < 1.1955905636577860719028…
  - other thresholds in `04_propagation.json` (n36, n39, n42, n45, n54, n63, n66). Current n27 `1.239114…` is above every non-automatic threshold.

## 5. F1/F2 mixing theorems and exact D formulas (05, 25/25 PASS)

Definitions: `K18` (6×18, D2069), `K9=K_ORDER` (3×9, D47), `T9 = {0,±1}^9`.

- **F1:** `K'(W) = [[K18,0],[W,K9]]`, `W∈F7^{3×18}`. For every W: **rank 9** and **hitting bad0 over all 40,353,606 nonzero c**. Proof: `c=(c1,c2)`, `v=cK'=(c1K18+c2W, c2K9)`; if `c2≠0` then `c2K9` is a nonzero K9 word and hits (K9 bad0/342) in block 2; if `c2=0,c1≠0` then `c1K18` hits (K18 bad0/117658→117648) in block 1. Rank is block-triangular sum 6+3=9.
  - **Exact D formula:** `D_F1(W) = {(x,y) ∈ {0,±1}^18 × {0,±1}^9 : K18 x = 0, K9 y = −W x}`; `|D_F1(W)| = Σ_{x∈D18} |{y∈T9 : K9 y = −W x}|`.
- **F2:** `K'(U) = [[K18,U],[0,K9]]`, `U∈F7^{6×9}`. For every U: **rank 9** and hitting bad0. Proof: `v=(c1K18, c1U+c2K9)`; `c1≠0` hits in block 1 via K18; `c1=0,c2≠0` hits in block 2 via K9. Rank 6+3=9.
  - **Exact D formula:** `D_F2(U) = {(x,y) : K9 y = 0, K18 x = −U y}`; `|D_F2(U)| = Σ_{y∈D9} |{x∈{0,±1}^18 : K18 x = −U y}|`.
- **Direct verification:** for 5 candidates — F1 w2star `W[:,9]=[1,6,3]`, its negation, F1 dense random (`seed 930101`), F2 dense random (`seed 930103`), F2 sparse random (`seed 930104`) — the formula D row set is **exactly equal** to independent direct full-K27 MITM (split 13/14), formula count = row count, rank = 9, and a **direct full 7^9−1 hitting scan** gives bad = 0 for every candidate. Sizes/R_phi: F1 w2star ±W D=97,243 R_phi≈1.257628798342…; F1 dense D=118,943 R_phi≈1.496921750022311; F2 dense D=154,965 R_phi≈2.228965993499984; F2 sparse D=143,675 R_phi≈1.874367492588049. All worse than baseline; no candidate.
- **Phase91 w2 sign-convention finding (verified, non-destructive):** w2's F1 evaluator selects `K9 y = +W x`, which is the kernel condition of `[[K18,0],[−W,K9]]`. For the stated `[[K18,0],[W,K9]]` the bottom-left matrix is `−W` (so w2's recorded `[1,6,3]` at col 9 corresponds to `[5,1,4]` in the stated matrix). w2's F2 formula `K18 x = −U y` matches the stated `[[K18,U],[0,K9]]` already. Crucially, `D_F1(−W) = {(−x,y) : (x,y) ∈ D_F1(W)}`: negation of the first 18 coordinates relabels values 0→0, ±1→∓1, which preserves weights and every trie collision probability. Hence **R_phi/R2/R_J/R_full are exactly invariant under W→−W**, so w2's search over all W and its reported R_phi values are unaffected; only the sign of a recorded matrix entry changes. Verified directly: both signs of w2star give the same exact Decimal R_phi `1.25762879834224883920402143981263974618447513…` (06 validator) and the same weight histogram, though the D row sets are different (digests differ by the x→−x relabel). w2's float `1.2576287983420995` agrees with our float/Decimal to ~1.5e-13 (float64 trie roundoff).

## 6. Standalone candidate validator (06)

`scripts/06_validate_candidate.py` validates any candidate with no structural shortcut: shape/entries, GF(7) rank/RREF pivots, full direct hitting scan over all 40,353,606 nonzero coefficient words, direct full-K27 MITM D (split selectable, default 13/14), exact Decimal R_phi/R2/R_J/R_full at requested precision, and classification `LOWER_N27` / `TIE` / `WORSE` / `INVALID_STRUCTURE` / `NONPOSITIVE_RPHI` against the exact baseline. Accepts plain 9×27 rows, dict with `K`/`rows`, or `{"family":"F1"/"F2","W"/"U":...}`. Exit 0 iff rank9 + hitting bad0.

- Self-test baseline (`outputs/06_validate_baseline.json`): rank 9, bad 0, D=97,243, digest `cd1f409f…`, Decimal prec120 R_phi = baseline, class **TIE**, checks 10/10, 45.5 s.
- w2star F1 both signs (`outputs/06_validate_F1_w2star_plus.json`, `_minus.json`): each rank 9, bad 0, D=97,243, class **WORSE**, checks 10/10, exact R_phi `1.2576287983422488392…` (same for both signs), ~56 s each.
- No candidate validated as `LOWER_N27`; no `NONPOSITIVE_RPHI`.

## 7. Honest limitations

- Finite / heuristic / exact-at-stated-scope verifications only; **no global proof, no all-n proof, no unconditional Θ(C7)**; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`; EOH out of scope.
- n18/n27 order optimality over all 18!/27! is **not** proved; only exact n9 DP and exact interleaving DP are exhaustive; deeper n18 SA/ILS is heuristic.
- F1/F2 are only two rank-preserving/hitting-preserving mixing families; other structural families were searched by w1/w2, and the validator is the check for any claimed candidate.
- Brief long decimal tails are ~180-digit artifacts (section 1); exact tokens are the fresh Decimal220/AUTH27 values.
- Huge product D sets (n48/n51/n57/n60) are not materialized: additive rank/pivot/K, factor D kernels, direct-sum theorem, 20k sampled hitting vectors, and exact additive Decimal identities are reported instead.

## Files

- `scripts/`: `own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py`, `baseline_data_93.py` (own lineage + Phase93 pins; no peer code imported), `01_verify_baseline.py`, `02_order_interleaving.py`, `03_feasibility_guidance.py`, `04_propagation.py`, `05_mixing_F1F2.py`, `06_validate_candidate.py`, `07_n18_order_deep.py`.
- `outputs/`: `01_verify_baseline.{json,log}`, `02_order_interleaving.{json,log}`, `03_feasibility_guidance.{json,log}`, `04_propagation.{json,log}`, `05_mixing_F1F2.{json,log}`, `06_validate_baseline.{json,log}`, `06_validate_F1_w2star_{plus,minus}.{json,log}`, `07_n18_order_deep.{json,log}`, `candidate_F1_w2star_{plus,minus}.json`.
- `submission.json`, `submission.md`, `README.md`.
