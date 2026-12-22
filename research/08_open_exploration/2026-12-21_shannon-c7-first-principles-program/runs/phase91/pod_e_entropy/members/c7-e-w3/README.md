# Phase 91 — c7-e-w3: CURRENT n27 baseline, order/interleaving, feasibility/guidance, propagation & n57/n60 definitions

**Status: COMPLETE. All executed checks PASS: 88/88** (01 baseline 42; 02 order/interleaving 11; 03 feasibility/guidance 6; 04 propagation 29).
Finite/exact-at-stated-scope verification — **no global proof, no all-n proof, no unconditional Theta; corridor unchanged.** No new n27 record found (current n27 stays best); no lower R_phi; no R_phi<=0.

Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
Fresh Phase-91 seeds used: **910031, 910033, 910035, 910037, 910039, 910041** (SA order chains), 910031+77 (random full-perm verification), 910051+ (hitting samples), 910061, 910063, 910065, 910067 (reserved/probe seeds in unexecuted heavy probe script).

## 1. CURRENT n27 baseline independently verified (01, 42/42 PASS)

`K27 = blockdiag(K18 D2069, K_ORDER D47)` parsed from `PHASE91_BRIEF.md` and equal to the hard pin; canonical RREF, **rank 9**, pivots **[0,1,2,3,5,9,18,20,22]**, nullspace dim 18, free cols `[4,6,7,8,10,11,12,13,14,15,16,17,19,21,23,24,25,26]`.

- **Hitting:** full direct scan of all `7^9−1 = 40,353,606` nonzero coefficient vectors: **bad 0**, hit_min 1, hit_max 18, hit_exact_sum; hit histogram equals the exact convolution of factor hit histograms plus the zero coefficient word (`n18`: bad0/117,648; `n9`: bad0/342). Direct-scan time 18.67 s. Single-hit words = pure-factor critical words (476+66=542); any mixed-nonzero word has >=2 hits.
- **D = K^⊥ ∩ {0,±1}^27:** **D = 97,243**; independently computed by factor MITMs (`|D18|=2069`, `|D9|=47`), Cartesian product `D18×D9` (all 97,243 rows kernel-checked, unique, zero present, negation-closed, weight hist = factor convolution, weight sum), and two **direct full-K27 MITMs** splits (13,14) and (14,13) both give exactly the same 97,243-row set as the Cartesian product. D sha256 rows-own `f8ae0987957c842c8498c88b8632ef8ff1d5dc0264f40d2f92169934f741de8d`; w5-style `digest_lex = cd1f409ff0f30279c0645c4ee0b7ae910603e57104fd7c05e97601bad36dd946` **matches Phase90 w5/Pod V token**.
- **Exact Decimal metrics (fresh factor Decimal220 + exact additive):**
  - `R_phi = 1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146689181108880061221287344795640826222399906062200307579236643454621346368408035713056644135701239402934061994506060893474809435838…`
    (matches Phase90 Pod V AUTH27 `<1e-170`; brief token matches all printed digits).
  - `R2 = 0.66376492229732290138057619914217757984469497476335338874899238088768703048239967527634930868396302576676180607230223890919692263134457803544645521194075071046535959142270629126508461058865623496039687595874943112378500912654365511303097086 > 0`
  - `R_J = 0.45875967978467033685499240384113620385503403325971702664807311591528603558933646060206201311215699285365236530447257141508379061318246650592991822380667020557062224631791607328526332534956122607501427326927872867738596255229212217231070337 > 0`
  - `R_full = −0.49065779007062331960689322677910904316251840032654433241788218694101274167026583476682002952257831468320317270733311897600893347851102950644285555793116601052570653156708239109024741810638906277567800581667963153390591175204067717449771485 < 0`
  - `Ea = 9.402983011123714768…`, `target = 5.537065077863116234…`, `Z = 14.101930717569079968…`, `C_full = 0.00643240175084749058…`, `HminusL = lnZ = 2.646311718334069720…`.
  - Direct full-D Decimal120 trie (18 s) agrees with the additive values to **<1e-105**. Strictly below archived old n27 `n21⊕n6 = 1.2437452145094772325…` by `0.004631223633…`.

## 2. Order / interleaving analysis (02, 11/11 PASS)

Theorem (verified numerically; prior art Phase81): for `K=blockdiag(K1,K2)`, `D=D1×D2`, `p=p1×p2`, for **any** coordinate permutation `π`, `R_phi(π)=R_phi1(π|1)+R_phi2(π|2)` (R2/RJ additive; Rfull order-independent). Hence block interleavings are neutral and order optimization decomposes.

- **Exact n9 factor order DP** (Boolean lattice 512 states, 2,304 transitions) + explicit all `9! = 362,880` orders: **identity is global R_phi optimum**, 120 optimal orders (DP count = explicit count = 120); opt cost `2.210956394072360`; enumerating 9! took 1.2 s. Secondary optima: R2-optimal and RJ-optimal orders are much worse in R_phi (trie values in JSON) — tradeoffs not records.
- **Exact interleaving grid DP** over all `C(27,9)=4,686,825` interleavings of the fixed natural internal orders (190 states (i,j)): min = max to `2.4e-13`; every state cost for a block-1 next coordinate equals the n18 factor level cost independent of j (max dev <1e-10), similarly block2; min total = additive baseline. Thus **every interleaving is neutral**.
- **Random full 27! permutations** (12, seed 910108): `R_phi27(π) = R_phi18(π|18)+R_phi9(π|9)` within 1.2e-12; reversed block order neutral within 1e-9. Random full orders are much worse (1.62–2.06).
- **n18 factor heuristic order search** (18! not exhausted): all **306 insertion moves** (0 strictly lower, 72 exact ties), all **153 transpositions** (0 lower, 36 ties); 6 fresh-seed SA chains × 1,800 steps (total 10,800 evals, ~130 s): **no strictly lower order**; best values 0.820148703660026 (baseline) / 0.8243 / 0.82016. So no order permutation of the current n27 D lowers R_phi in the searched families. Exact global 18!/27! order optimality is NOT proved.

## 3. Feasibility / guidance on n27 (03, 6/6 PASS; heavy structural probes script prepared but not executed)

Success criterion: for a modification changing only values in column j, only baseline single-hit words at column j can become bad (a word with >=2 hits loses at most one because only coordinate j changes). Exact counts:
- **Single-entry edits** `K[i,j]:=v`: **1,006 feasible** (358 inside-block, 648 cross-block); allowed values per (i,j) in JSON.
- **Single-column scalings:** all 108 non-sign scalings (s∈{2,3,4,5}, 27 cols) **break hitting** (min bad≥1); ±1 sign scalings are exact D-relabel gauge ties.
- **Single-column replacements** (whole column in F7^9): feasible kernel counts per block (block1 v6 counts sum 144,910 with 7^3 free block2 entries; block2 v3 counts sum 286 with 7^6 free block1 entries); **total 83351744 feasible vectors** (`total_feasible_v9_vectors`). Rich feasible landscape; sampled replacements were not evaluated in the final window.
- **Single-column shears** `K[:,j]+=sK[:,k]`: **2,992 feasible / 4,212** (1,048 same-block, 1,944 cross-block; all cross-block shears feasible because critical words have zero component on the other block).
- **Exact gauges:** 20 random GL(9,7) row mixes, all 432 row shears, all 36 row swaps preserve RREF/rowspace → exact D/hitting/metric ties; sign-column scalings exact ties.
- Heavy structural probes (358 inside-block + sampled cross-block single-entry edits via exact cosets, sampled shears/column replacements, with full hitting validation) are implemented in `scripts/03_guidance_probes_full_unexecuted.py` but **not executed** before the finalize window; no claim is made from them. No new candidate found/claimed from probes.

## 4. Propagation, thresholds, and n57/n60 definitions (04, 29/29 PASS)

Fresh factor recomputation n9/n15/n18/n21: ranks 3/5/6/7, D 47/563/2069/7721, full hitting bad0; factor Decimal220 matches stored Phase90 w3 tokens `<1e-160`.

**Records / additive products** (all blockdiag RREFs verified, pivots/ranks/D, direct-sum hitting theorem + 20k sampled nonzero coefficient words bad0; huge D sets not materialized):
| n | composition | rank | D | R_phi |
|---|---|---:|---:|---|
| 30 | n21 D7721 ⊕ n9 D47 | 10 | 362,887 | 1.365863097384830186889… (unchanged) |
| **48** | **n21 ⊕ n27 = n21 ⊕ n18 ⊕ n9** | **16** | **750,813,203** | **2.186011801044858352746821745216580275…** (unchanged; matches Phase89 ref `<1e-150`) |
| 51 | n21² ⊕ n9 | 17 | 2,801,850,527 | 2.312760907552949395373… (unchanged; matches ref `<1e-150`) |
| **57** | **n21² ⊕ n15** | **19** | **33,562,592,483** | **2.581280576387224736359533788862168234…** |
| **60** | **n21² ⊕ n18** | **20** | **123,341,037,029** | **2.713944323996266582825927697286675651…** |

- **n57/n60 definitions (brief was uncertain; resolved from own additive DP + Phase91 Pod V ledger):** best known n57 = **n21² ⊕ n15** (also n21⊕n36), best n60 = **n21² ⊕ n18** (also n21⊕n39; n18⊕n42). These match Phase91 Pod V `c7-v-w2/outputs/n57_n60_authoritative.json` and `c7-v-w5/outputs/independent_phase91_additive57_60.json` to `<1e-160`. They are **newly recorded additive minima (no explicit prior n57/n60 record found by Pod V), NOT strict improvements**, and **both are independent of n27**.
- Brief guesses corrected: `n30⊕n27 = 2.6049770882615693…` is worse than best n57 `2.581280576387…`; `n60=n30² = 2.7317261947696604…` is worse than best n60 `2.713944323996…`.
- **Any valid lower n27 candidate (R27_new = x) by Δ = current−x:** **n48 improves automatically and exactly** (`n48=n21⊕n27`, R_phi_new = n48_current − Δ). n30, n51 current, n54, n57 best, n60 best do NOT change automatically. Thresholds `x <` to beat best known:
  - n51 via `n27+n24`: **x < 1.2133724344311798628549…**
  - n57 via `n30+n27`: x < 1.2154174790023945494705…
  - n60 via `n27+n33`: x < 1.2079582335385321686788…; via `n27+n24+n9`: x < 1.1955905636577860719028…
  - n36 via n27+n9: x < 1.21541747900239455; n39 via n27+n12: x < 1.20795823353853217; n42 via n27+n15: x < 1.20631066428525210; n45 via n27+n18: x < 1.22613757962986058; n54 via 2·n27: x < 1.22644195031292681; n63 via n27+n36: x < 1.20631066428525210; n66 via n27+n39: x < 1.22613757962986058. Current n27=1.239114 is above all non-automatic thresholds.
  - Other additive candidates mentioned in brief are worse: n27+n9=1.658>n36, n27+n18=2.059>n45, n27+n15=1.927>n42, n27+n12=1.798>n39, n27+n24=2.339>n51, n27²=2.478>n54, n27+n30=2.605>n57best, n27+n33=2.745>n60best.

## Honest limitations
- No new n27 record, no lower R_phi, no R_phi≤0; n27 current remains best in these searches. n18 18!/n27 27! order space not exhausted; SA is heuristic. Heavy structural probes were not executed in the final window (script only); no claim from them. Huge product D sets (n48/n51/n57/n60 and candidates) not materialized: rely on factor D kernels + direct-sum hitting theorem + rank/pivots/K construction + sample hitting and exact additive Decimal identities. n57/n60 are newly recorded additive minima only, not strict improvements over any explicit prior record. Finite verifications only; no global proof; no all-n proof; no unconditional Theta; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`; EOH out of scope.

## Files
- `scripts/`: `own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py` (this member's own Phase67–90 lineage), `baseline_data_91.py`, `00_probe.py`, `01_verify_baseline.py`, `02_order_interleaving.py`, `03_feasibility_guidance.py`, `03_guidance_probes_full_unexecuted.py`, `04_propagation.py`.
- `outputs/`: `00_probe.log`, `01_verify_baseline.{json,log}`, `02_order_interleaving.{json,log}`, `03_feasibility_guidance.{json,log}`, `04_propagation.{json,log}`.
- `submission.json`, `submission.md`, `README.md`.
