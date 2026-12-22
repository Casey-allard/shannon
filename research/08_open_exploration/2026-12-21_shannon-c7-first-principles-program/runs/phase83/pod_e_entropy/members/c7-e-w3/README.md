# Phase 83 Pod E w3 — independent n27 D84931 baseline verification, rank-9 feasibility theory & guidance, brute samples / small probes

**Member:** `c7-e-w3` (pod `pod_e_entropy`). **Writes only under** `runs/phase83/pod_e_entropy/members/c7-e-w3/`.
**Verdict:** baseline **PASSES 80/80** checks (script 01), theory/guidance **57/57** (script 02), brute samples + probes **11/11** (script 03). **No new record, no R_phi ≤ 0, no R2 < 0; corridor unchanged; no global/all-n claim.**
Pinned interpreter: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## 0. Brief-matrix typo (confirmed against w5)

`PHASE83_BRIEF.md` prints rows 0–6 of `K27` with only **24** entries each and rows 7–8 with the correct **27** entries (a leftover n24 width). Right-padding rows 0–6 with three zeros recovers
`K27 = blockdiag(K21 D7721, K6best)`, `K6 = [[1,0,3,4,6,2],[0,1,0,3,2,0]]`, and **every** claimed invariant holds for that matrix. This was a brief transcription issue, not a baseline failure. `K21` is exactly the Phase-81/82 n21 D7721 RREF.

## 1. Independently verified baseline (script 01, 80/80, 116 s)

Input parsed from the brief (right-padded) and asserted equal to a hard-coded transcript.

| item | result |
|---|---|
| rank / pivots | **9** / `[0,1,2,3,4,7,11,21,22]`; K27 is canonical RREF; nullspace dim 18 |
| block structure | `K27 = blockdiag(K21,K6)`; K21 rank 7 piv `[0,1,2,3,4,7,11]`, K6 rank 2 piv `[0,1]` |
| hitting bad | **0** over all `7^9−1 = 40,353,606` nonzero words by two full independent enumerations: `hit_lib` chunked scan and 4+5 coefficient half-split broadcast; histograms, per-coordinate hits and hit-sum agree exactly |
| hit histogram | `[0, 996, 32030, 294692, 1275834, 3332664, 5996412, 7952670, 8039238, 6341910, 3971962, 1986336, 794970, 254966, 64394, 12524, 1828, 168, 12]` (min 1, max 18, exact sum 311,299,254) |
| single-hit (critical) words | **996** = 974 from K21 on cols 0–20 + 22 from K6 on cols 21–26. By coord: `[22,6,24,4,116,4,4,46,48,180,44,2,202,92,6,94,2,2,48,6,22,6,2,4,2,2,6]` (K21/K6 factor split verified; every critical word has exactly one hit by reconstruction) |
| K6 bad | 0/48; K6 hit hist `[1,2,3,4]` |
| D | **84,931** = `7,721 × 11`; exact by direct MITM at splits (13,14) and (14,13) and by exact Cartesian product `D27 = D21 × D6` (set + weights equal); D21 7,721 by two implementations; D6 11 rows |
| D weight hist | `{0:1, 3:4, 4:8, 5:16, 6:26, 7:60, 8:108, 9:232, 10:446, 11:692, 12:1170, 13:1838, 14:2906, 15:4522, 16:5964, 17:7298, 18:9058, 19:11076, 20:12500, 21:11774, 22:8508, 23:4524, 24:1704, 25:428, 26:64, 27:4}` = convolution of D21 and D6 |
| D SHA-256 | rows-sorted `13d8405de0239b4ab40bf15afed7098796ba477c5e3d4a89579524418c80deb9`; cols-sorted `ff4f02ee5f879f20fe84d126a8854508eec40cd3d85cd6c275ae882176963ee4` |
| natural trie nodes | `[3,9,27,81,243,729,1053,1521,4563,7137,7527,7721,7721,7721,7721,7721,7721,7721,7721,7721,7721,23163,69489,84931,84931,84931,84931]`; nonzero `E_phi` levels `0..11, 21, 22, 23`; first injective level **23** |

**Exact Decimal (converged Decimal150/200; 150 vs 200 max diff `5.96e-145`):**

```
R_phi  = 1.243745214509477232543404229723707019466946209262027716714898409249060606802516878102006966575917280508758310871179500297859...
R2     = 0.775533797146254565780901799336248914699350159111301496315863617828704290160697771331113920460052826757465078870898128006062...
R_J    = 0.562059886741943421220725959134254589643908866810064641105707844600618745105556384962266581690155177628022358346950201233220...
R_full = -0.420004208060121296643377001113907276698270065522888301230499162073273850028119839277275891347756024268699205266242727994475...
HminusL= 2.646311718334069719596827974342518890501243225897386966442000624011757558260953751127666666792965447509365787480013765458069...
Ea=9.265642064456991529096644506390586835436768994174343447091092417975408571272359454379013618434909822215381435439390048317473...
target=5.456190130131173705210753305680260322508057333095943597249841964902170749704568342929098266709213375445125883448606292596594...
Z=14.10193071756907996786118252831725689667550907838889977215027584023241491490619473245114060232031991203274476378548111369811...
C_full=0.006498486846214765926674729140607751192995249099249514131309902640265977307498860090965294831043854466694469247512189348995...
```

* **Brief "Exact Decimal160 Rphi" token** prints only **99 significant digits**; all 99 agree with our converged Decimal200, residual `5.09e-100` (truncation boundary). Our value continues `28050875831087…` past the printed token. Phase-81's record prefix agrees.
* **Float pins:** all 8 brief float pins equal the **correctly rounded Decimal→float64** values exactly. The float sequential trie itself differs from Decimal by ≤`3.8e-13` (float summation rounding; brief pins are exact-value roundings).
* Exact additive identity: `R_phi27 = R_phi21 + R_phi6` (`0.94689781016811920848… + 0.29684740434135802406…`) for all R-metrics to `<1e-144` (Decimal150 rounding); `Z` and `C_full` multiplicative. Invariants: `R_phi>R2>R_J>0`, `R_full<0`, `R_phi < HminusL = ln Z`, `R_phi > n9 0.429682791149`, target `= Ea·ln(1/u)`.

## 2. Structural-search theory & guidance (script 02, 57/57, 43 s; seeds 830031–830036)

* **Row mixing / row shears / row additions / row swaps are pure GL(9,7) gauge.** 12/12 random invertible `A`: `RREF(AK)=K` exactly; **all 432** elementary row shears `row_i←row_i+a row_k` and **all 36** row swaps re-RREF to K. They change no codeword, no D, no hitting, no trie metric. "Random gauge restarts" on canonical RREF K are no-ops; only column edits, rank-1 lifts or crossovers that change the **row space** can matter.
* **Column sign flips are an exact symmetry.** Random sign pattern `[1,-1,1,-1,1,1,1,-1,-1,1,-1,1,1,1,1,-1,-1,1,1,1,1,1,-1,1,-1,-1,-1]`: `D(K')=s⊙D(K)` (size 84,931, weights equal), all four R-metrics invariant `<1e-11` (float noise), brute hitting **bad 0/40,353,606**. Scalar column scalings: λ=1 and λ=6 give total predicted bad 0 over all columns; λ=2,3,4,5 each give total bad **996** (= every critical word), verified by brute for λ=2 at col 11 (bad 2 = predicted). Sign flips are gauge, never a new record.
* **Column permutation is order-only.** `D(K[:,π])=D[:,π]`, and `trie(D,order=π)=trie(D[:,π])`. 12 fresh random permutations all rank 9, natural `R_phi` min delta **+0.300850589383929** (none lower); direct MITM check on one permutation equals `D[:,π]`.
* **Order additivity:** `D27=D21×D6`; for 12 orders, `R_phi27(π)=R_phi21(π|21)+R_phi6(π|6)` (also R2/RJ/Rfull) with max |direct−factor sum| `5.59e-13`; block swap and 10 random interleavings tie identity to `1.23e-13`. Interleaving is neutral; only the n21 relative order remains (Phase81 found no improvement; exact DP proves identity optimum for n6).
* **Rank-9 column-replacement feasibility (exact for this parent).** Replace column j by `K[:,j]+v` (`v∈F7^9`). Only critical words `a∈E_j` (unique hit at j, value `c_j∈{3,4}`) can become bad:
  `bad(K') = #{a∈E_j : (c_j + a·v) mod 7 ∉ {3,4}}`.
  With `B=RREF(E_j)`, `r_j=rank(E_j)`, `y=Bv`, each `a=u^T B` gives `u·y∈{0,bval(a)}`, `bval=1` if `c=3` else `6`. `Y_j` is enumerated exhaustively over **all 7^{r_j}** vectors (no support-pattern guess); `#feasible v = |Y_j|·7^{9−r_j}` out of `7^9=40,353,607`. Feasible replacement of a hitting parent automatically keeps rank 9 (a rank drop would force a critical word to new value 0). `r_j≤7` on cols 0–20 and `r_j≤2` on cols 21–26.
* **Column feasibility table** (`m_j` critical words, `r_j`, `|Y_j|`, feasible v count / fraction):

| col | m | r | \|Y\| | feasible v | frac |
|---:|---:|---:|---:|---:|---:|
|0|22|4|6|100,842|2.499e-3|
|1|6|2|2|1,647,086|4.082e-2|
|2|24|5|12|28,812|7.140e-4|
|3|4|2|4|3,294,172|8.163e-2|
|4|116|7|4|196|4.857e-6|
|5|4|2|4|3,294,172|8.163e-2|
|6|4|2|4|3,294,172|8.163e-2|
|7|46|5|2|4,802|1.190e-4|
|8|48|6|4|1,372|3.400e-5|
|9|180|7|4|196|4.857e-6|
|10|44|5|8|19,208|4.760e-4|
|11|2|1|2|11,529,602|2.857e-1|
|12|202|7|2|98|2.429e-6|
|13|92|6|4|1,372|3.400e-5|
|14|6|2|2|1,647,086|4.082e-2|
|15|94|6|2|686|1.700e-5|
|16|2|1|2|11,529,602|2.857e-1|
|17|2|1|2|11,529,602|2.857e-1|
|18|48|4|2|33,614|8.330e-4|
|19|6|2|2|1,647,086|4.082e-2|
|20|22|4|6|100,842|2.499e-3|
|21|6|2|2|1,647,086|4.082e-2|
|22|2|1|2|11,529,602|2.857e-1|
|23|4|2|4|3,294,172|8.163e-2|
|24|2|1|2|11,529,602|2.857e-1|
|25|2|1|2|11,529,602|2.857e-1|
|26|6|2|2|1,647,086|4.082e-2|

  Most flexible: cols 11,16,17,22,24,25 (m=2, r=1, 11,529,602 feasible); most rigid: col 12 (98), cols 4/9 (196). **Exact invisible directions:** for j≤20 any `v` supported on the last 2 coefficient coords is feasible; for j≥21 any `v` supported on the first 7 coords is feasible (kernel of E_j).
* **Single-entry screen (exact predictions):** all 1458 = 9×27×6 edits; **934 feasible** (bad 0), 524 infeasible (predicted-bad values even, min positive 2; examples `(i,j,t)=(6,3,2)→2`). Feasible counts by col: `{0:32,1:43,2:22,3:44,4:13,5:43,6:43,7:20,8:19,9:13,10:20,11:49,12:13,13:19,14:43,15:18,16:49,17:49,18:31,19:43,20:32,21:43,22:49,23:43,24:49,25:49,26:43}`. (List of all 934 in `outputs/02_guidance.json`.)
* **Column shears `K[:,j]+=a K[:,k]`:** all 4374 screened from exact critical words; **2857 feasible** = **1512 cross-block** (target in one block, source column in the other; *all* a=1..6 feasible: critical words at target have zero value at the source coordinate, non-critical words keep a block hit) + **1318 same-block non-identical** (unexpectedly many due to exact critical-word relations; e.g. j=0,k=2 all a) + **27 scaling** (k=j, only a=5 = sign flip). Same-block feasible list is exact in JSON; do not assume only cross-block shears survive — but all surviving shears change the row space and require exact D/R_phi evaluation.

## 3. Brute validation samples & small exact probes (script 03, 11/11, 131 s)

**Brute validation (full 4+5 half-split over all 40,353,606 words; rank over F7):**

| sample | predicted bad | brute bad | rank |
|---|---:|---:|---:|
| feasible single-entry edit (i=2,j=0,t=1) | 0 | **0** | 9 |
| infeasible single-entry edit (i=6,j=3,t=2) | 2 | **2** | 9 |
| feasible random column replacement (j=11, y=[5], delta=e_6·5) | 0 | **0** | 9 |
| infeasible random column replacement (j=11, random delta) | 2 | **2** | 9 |
| feasible cross-block shear (j=0,k=21,a=1) | 0 | **0** | 9 |
| infeasible same-block shear (j=1,k=16,a=4) | 2 | **2** | 9 |
| random sign flip pattern | 0 | **0** | 9 |
| column scaling λ=2 at j=11 | 2 | **2** | 9 |

**18 exact probes** (14 feasible non-gauge single-entry edits across distinct columns + first 4 feasible cross-block shears): MITM D materialized exactly, rank 9 all, D kernel exact all, **none below baseline**. Best genuinely D-changing single-entry probe: `(i=7,j=4,t=1)` → D=89,069, `R_phi=1.289362545054343` (+0.045617); best cross-block shear probe: `(j=0,k=21,a=2)` → D=84,931, `R_phi=1.267745479752032` (+0.024000). **One exact tie:** feasible single-entry `(i=2,j=7,t=1)` has D=84,931 with identical weight histogram and `R_phi=1.2437452145094772325…`; Decimal150 difference `5e-149` (rounding; exact tie), float delta `-1.865e-14` is rounding. **Not a new record**; no strict improvement, no R_phi ≤ 0.

## 4. Files

* `scripts/own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py` — from-scratch GF(7)/hitting/MITM/Decimal library (copied from Phase-82 w3; no w1/w2/w5 Phase-83 code imported).
* `scripts/baseline_data_83.py` — hard-coded right-padded K27 transcript & pins.
* `scripts/01_verify_baseline_83.py` → `outputs/01_verify_baseline.json`, `.log` (**80/80**, 116 s); also writes `outputs/critical_words.json`.
* `scripts/02_feasibility_theory_83.py` → `outputs/02_guidance.json`, `.log` (**57/57**, 43 s).
* `scripts/03_probes_83.py` → `outputs/03_probes.json`, `.log` (**11/11**, 131 s).
* `submission.json` — machine-readable summary.

Reproduce from this member directory:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_baseline_83.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_feasibility_theory_83.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_probes_83.py
```

**No overclaim:** finite n27 D84931 witness verification, exact parent-relative feasibility/symmetry theory, brute-validated predictions, and small probes only. No claim over all rank-9 n27 codes or all n; no Θ(C7) improvement or unconditional claim; corridor `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954` unchanged; EOH out of scope.
