# c7-e-w5 (p75-w5) — Phase 75 independent PTC audit: **PASS**

**Member:** `c7-e-w5` (`p75-w5`), Pod E `pod_e_entropy`, Phase 75.
**Timeline ref:** `tree-6be26c8968d658d3`.
**Write scope:** only `runs/phase75/pod_e_entropy/members/c7-e-w5/`. No repo/git/protected-path writes.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (3.15.0, numpy 2.5.4).
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`. Finite-code exact audit only; no global-optimality or all-n claim; EOH out of scope.

## Bottom line (concise PASS/FAIL)

| Item | Independent verdict |
|---|---|
| **n21 D7633 baseline** (Phase74 w2 FINAL) | **PASS** — canonical RREF rank **7**, pivots `[0,1,2,3,4,5,13]`; exhaustive F7 hitting over all `7^7` tuples: bad **0 / 823,542** nonzero words; **D = 7633** by MITM at six splits (`10,11,9,12,8,13`, all lex-equal), by independent nullspace enumeration over all `3^14` free assignments, and by independent full-syndrome DP weight histogram over `F_7^7` (all match); D valid. Float64 trie + Decimal70/80 trie + separate pure-Python recursive evaluator agree. Decimal70 `R_phi = 0.960679731741804039641112140823818700841429684718438040180020447470052` = brief w5 Decimal70 exactly; Decimal80 agrees with brief Decimal80 to 70 printed decimals (`...44696411078559260` vs `...44696411`). |
| **line(1,2,3) factor** | **PASS** — rank 1, pivots `[0]`, D = 3 (`{(0,0,0),(1,1,-1),(-1,-1,1)}`), weight histogram `{0:1,3:2}`, hitting bad 0/6. Decimal70 `R_phi = 0.1524906629536503240341201809927231619002464937943134859338706106149056`; `R2 = R_full = 0.0812512110886529822391...`; `R_J = 0.0812512110886529822391...`; `H−L = 0.2940346353704521910663...`; `Z = 1.341830377654358904333...`; `C_full = 0.5878471827791361487370...`; `Ea = 0.7642479631112004950675...`; `target = 0.4500370470057176117998...`. |
| **n24 = n21 D7633 ⊕ line(1,2,3) product** | **PASS** — block-diagonal K: 7 n21 rows padded `[+0,0,0]` plus `[0^21,1,2,3]`. Canonical RREF rank **8** (7+1), pivots `[0,1,2,3,4,5,13,21]`; exhaustive hitting over all `7^8 − 1 = 5,764,800` nonzero words: bad **0 / 5,764,800**. **D = 22,899 = 7633×3** by full 24-column MITM at splits `12,11,13` (all lex-equal), equals Cartesian product `D21 × D3` as a set (lex digest equal, D valid), independent nullspace enumeration over `3^16 = 43,046,721` free assignments, and full-syndrome DP over `F_7^8` (histogram and size match). Float/Decimal70/80/100 tries + recursive evaluator agree. |
| **n24 exact metrics** | **PASS** — Decimal70 `R_phi = 1.113170394695454363675232321816541862741676178512751526113891058084006` (Decimal80 `...0845466376870987`, Decimal100 `...084546637686969039662...`); `R2 = 0.701090511205183896864337486591700417089994802101868032933090376146881`; `R_J = 0.517485465629663269553747595114167023392457841172930016263489567526778`; `R_full = −0.412892279045731053352216399313188593611138539290083569751633615673252`; `H−L = 2.352277082963617528530513754971127902667771756353232859059556110235146`; `Ea = 8.303733947128452371639878307506204257099535878439817930054839748459679`; `target = 4.889758409657778579250659000593724040102476169449601028848456856163408`; `C_full = 0.01136898630289990226296618424458691613898753396540781210582266289304663`; `Z = 10.50947344195660018305304136868768907535843460067737604376126445834603`. Brief float values all agree within 1e-11 (summation order; e.g. float `R_phi = 1.1131703946955112` vs brief quoted range). |
| **Additivity / multiplicativity** | **PASS** — product R_phi/R2/R_J/R_full/H−L/Ea/target equal factor sums; Decimal80 residuals `R_phi 8.03e-77`, `R2 1.04e-76`, `R_J 6.99e-76`, `R_full 2.05e-76`, `H−L 1.92e-76`, `Ea 2.64e-76`, `target 1.55e-76`, `lnZ 2.04e-77` (all ≤ 1e-70). `Z = Z21·Z3` residual `2.14e-76`; `C_full = C21·C3` residual `5.70e-79`; float relative diffs `1.69e-16` / `3.20e-15`. |
| **Old n24 record recomputed** | **PASS** — `K18_D2069 ⊕ K6MIN`: rank 8, pivots `[0,1,2,3,5,9,18,19]`, hitting bad 0/5,764,800, D = **22,759** = 2069×11 (MITM split 12 + Cartesian product check). Decimal70 `R_phi = 1.116996108001386189917092215440440510720954257263294736839726795025941` = brief old value exactly; R2/R_J/R_full/H−L/Z/Ea/target/C_full Decimal70 also match the Phase72 baseline claim strings exactly. |
| **New n24 record vs old** | **PASS** — new `R_phi 1.113170394695454363675...` beats old `1.116996108001386189917...` by **0.003825713305931826241859893623898647979278078750543210725835736941935** (brief expected ~.003825713306). This is a **new n24 R_phi record** (and R_full improves by `−0.094928842889332936826...`, C_full by `−0.000082589649586...`). **Not Pareto:** R2 regresses `+0.008127364750648942872...` (new .701090511205184 vs old .692963146454535); R_J regresses `+0.000044220108022868346...`; Ea regresses `+0.173498965328...`; target regresses `+0.102167052820...`. `R_phi` stays positive, far above n9 ≈ .42968; no `R_phi ≤ 0` and no negative R2. |
| **Brief approximate-range notes** | **Two brief arithmetic/rounding slips only; no code/structure failure.** (1) The brief's n24 Rphi range `[1.1131703946948, 1.113170394695]` is loose/internally inconsistent: its own printed addends `.9606797317418048 + .1524906629536505` sum to `1.1131703946954553`; the actual product is `1.113170394695454363675...`, **above the printed upper bound by 4.54e-13**, and equals the exact factor sum (Decimal80 residual 8.03e-77). (2) The brief's `Cfull ≈ .01136835` is an arithmetic slip: the true product `C21·C3 = 0.011368986302899902262966...` (equals the product of the brief's own printed factors `.01934003706397179 × .5878471827791362` to 1e-15; off from `.01136835` by `6.363e-7`). W3 independently flags the Rphi approximation too. |

## Witness matrices

**n21 D7633 (canonical RREF, rank 7, pivots `[0,1,2,3,4,5,13]`)**

```
[[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],
 [0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],
 [0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],
 [0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],
 [0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],
 [0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]]
```

D lex digest `a1ab4832741982fb0668f1be7a0f8241f3f0832b232e050d660db4616bfa934f`; weight histogram `{0:1,3:2,4:6,5:14,6:14,7:38,8:76,9:144,10:254,11:362,12:570,13:798,14:1038,15:1324,16:1336,17:962,18:478,19:174,20:40,21:2}`.

**n24 product (canonical RREF, rank 8, pivots `[0,1,2,3,4,5,13,21]`)**

```
[[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0,0,0,0],
 [0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0,0,0,0],
 [0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0,0,0,0],
 [0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1,0,0,0],
 [0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0,0,0],
 [0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
```

D lex digest `df34f17fb9c79a2e8379bd80ad3fc698634ba1766bbd5e250088be6773e4ebcd`; weight histogram `{0:1,3:4,4:6,5:14,6:18,7:50,8:104,9:172,10:330,11:514,12:858,13:1306,14:1762,15:2464,16:2932,17:3038,18:3126,19:2846,20:1964,21:958,22:348,23:80,24:4}`.

**Old n24 (for record comparison; `K18_D2069 ⊕ K6MIN`)** D lex digest `6700ec28baa273e70a988899e438fa7095b5978b876ae104d9d9d822ff31d95e`; weight histogram `{0:1,3:4,4:6,5:16,6:22,7:50,8:108,9:176,10:316,11:484,12:794,13:1264,14:1622,15:1986,16:2516,17:3140,18:3550,19:3212,20:2132,21:992,22:308,23:56,24:4}`.

## Method (independent implementation; no w1/w2/w3 code imported)

`scripts/audit_lib.py` + `scripts/crosscheck.py` are my own independent implementation carried forward from Phase 74 w5 unchanged (own F7 RREF/rank/pivots, exhaustive hitting, box/MITM D, nullspace enumeration, full-syndrome DP weight histogram, float64/Decimal trie, pure-Python recursive evaluator). `scripts/01_audit_n21_n24.py` adds the Phase75 witnesses and exact product checks:

- **n21**: RREF check, brute hitting; D by MITM at six splits, nullspace enum over `3^14`, DP histogram over `F_7^7`; float/Decimal70/80 trie; recursive evaluator; claim comparisons.
- **line**: D by brute box filter; MITM splits 1/2; same trie/evaluator checks.
- **n24**: brute hitting over all `7^8` words; D by full 24-column MITM splits 12/11/13; set equality against `cartesian_D(D21, D3)`; nullspace enum over `3^16` free assignments; DP histogram over `F_7^8`; D validity; float/Decimal70/80/100 trie; recursive evaluator; exact additive/multiplicative identities vs factors in float64 and Decimal80.
- **old n24**: MITM split 12, Cartesian product check `D18 × D6` (2069×11), RREF/pivots/hitting, Decimal70 trie vs brief/Phase72 claim strings.
- **Peer cross-check** (`04_peer_crosscheck.py`): reads peer JSON only; compares rank/pivots/hitting/D size/D lex digest/weight histogram/Decimal80 metrics/float64 renders.

Runtime of `01_audit_n21_n24.py`: 139.6 s wall on this Mac (n21 35.4 s, line 0.005 s, n24 128.1 s, old n24 13.9 s).

## Peer poll / cross-check (shared FS, brief poll)

- Poll snapshots: `outputs/ptc_phase75_peer_poll_015554.json`, `..._015622.json` (latest at 01:56:22 -0500).
- Peers at latest read: **w1** outputs present (selftest 25/25; n21 43/43; n24 product 42/43 — sole failed check is w1's own float identity `product_HminusL_equals_lnZ_identity` at `1.119e-13`, not structural); **w2** completed, 41/41 checks PASS; **w3** FINAL 149/149 PASS; pod lead synthesis root files present.
- **Cross-check agreement:** w1/w2/w3 all state rank 8, pivots `[0,1,2,3,4,5,13,21]`, D 22899, bad 0/5,764,800. w1 and w2 n24 D lex digests **equal mine** `df34f17f...`; w1/w2/w3 weight histograms equal mine; w1 n21 digest/histogram equal mine. Decimal80 `R_phi`: mine `...6870987`, w1 `...6871153`, w2 `...6871271`, w3 `...6870893` — spread `3.78e-77` (all agree to 1e-72); all 9 Decimal80 metrics agree across mine/w1/w2/w3 to 1e-72. Float64 `R_phi` renders: mine 1.1131703946955112, w1 1.113170394695536, w2 1.1131703946955591, w3 1.113170394695512 — spread `4.80e-14` (summation order only; Decimal80 is authoritative).
- w2's Decimal80 product R_phi (`1.1131703946954543636752323218165418627416761785127515261138910580845466376871271`) matches my independent trie at all 80 digits except last-digit rounding; both give `R_phi = 1.113170394695454363675...`.

## Artifacts

- `scripts/audit_lib.py`, `scripts/crosscheck.py` — independent library (own implementation, carried from Phase74 w5).
- `scripts/01_audit_n21_n24.py` — full independent audit (writes `outputs/ptc_phase75_audit.json`, log `outputs/01_audit_n21_n24.log`).
- `scripts/02_peer_poll.py` — peer snapshot poll (`outputs/ptc_phase75_peer_poll*.json`, `outputs/02_peer_poll.log`).
- `scripts/03_build_report.py` — report assembly (`outputs/ptc_phase75_report.json`, `outputs/ptc_phase75_report.txt`).
- `scripts/04_peer_crosscheck.py` — peer value agreement (`outputs/ptc_phase75_peer_crosscheck.json`).
- `scripts/05_build_submission.py` — `submission.json`.
- `submission.json` — machine-readable PASS summary with all measured values.

## Honest scope

Exact finite-code evaluation only: n21 D7633 and the block-diagonal n24 product n21 D7633 ⊕ line(1,2,3), plus recomputation of the old n24 record from its pinned factors. Exhaustive hitting, exact D by multiple independent methods, high-precision Decimal tries and a separate recursive evaluator. No global-optimality or all-n claim; no new generator search was performed by this worker; no `R_phi ≤ 0` and no `R_phi` below n9 ≈ .42968; `R_phi` record only (R2/R_J/Ea/target regress). Θ(C7) corridor unchanged: `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; EOH out of scope.
