# c7-e-w3 — Phase 62: independent verification of newest n12 D153 record `.559088280290`; weight histogram, order prefixes, edit neighborhood, search guidance

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-245`) |
| Phase-62 target | verify newest D153 record independently rank4/hitting2400/D/Rphi/weight histogram; theory search/order guidance; no overclaim |
| Status | `verified` — **newest D153 record independently reproduced**: rank **4**, hitting **bad0/2400**, `D=153`, `Z=3.241831803464918`, weight hist `{0:1,3:2,4:4,5:8,6:8,7:20,8:30,9:32,10:32,11:14,12:2}` (different distribution from Phase60 D153 base `{...,7:18,8:34,9:34,10:26,11:16,...}`, same D/Z). Recomputed exact two-level-φ trie: `Rphi=**0.559088280289620**` (reported .5590882802896–.559088280289622), `R2=**0.334066366978971**`, `RJ=0.251794567453`, `Rfull=−0.144404680290`, `Ea=4.029036883451`, `target=2.372549157899`, `C_full` in JSON. Beats Phase61 order `.564248133089` by `.005159852800`, Phase60 D153 base `.565016543052` by `.005928262763`, old D141 `.569253308209` by `.010165027920` (~1.79%); remains positive and above n9 `.429682791149` by `.129405489140`; no Rphi≤0/negative R2. Close to exact boundary `.5506` of two-basis g (Phase54): candidate g would be very tight there; no positivity proof. New D153 separating prefix: no size4/5; **size6=45** injective subsets (e.g. `[0,1,2,3,4,7]`), size7=189, size8=246. All288 edits from new record: **0 rank drops,165 hitting failures,123 rank4 hitting candidates** (raw; need exact D/Rphi eval). Theory/search guidance below; no new best/negative/Θ claim; no stochastic global proof. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. Independent verification (`scripts/01_verify_newD153.py` → `outputs/01_verify_newD153.json`)

K (RREF order0..11, Phase61 synthesis):
```
[[1,0,0,0,2,2,0,0,0,3,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4],
 [0,0,1,0,0,0,4,0,5,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0]]
```
Independent implementation copied/adapted from prior exact n12 harness (two-level φ(C) exact minimization, brute all2400 nonzero F7^4 codewords, RREF mod7, D=K⊥∩{0,±1}^12 enumerate 3^12, conditional-prefix trie):
- rank **4**; pivots `[0,1,2,3]`; hitting bad **0/2400** (zero codeword excluded);
- `D=153`; `Z=3.241831803464918`; weight hist **`{0:1,3:2,4:4,5:8,6:8,7:20,8:30,9:32,10:32,11:14,12:2}`** — distinct from Phase60 D153 base (`7:18,8:34,9:34,10:26,11:16`) though same D/Z; D/Z do not uniquely identify row space;
- **`Rphi=0.5590882802896195`**, **`R2=0.3340663669789712`**, `RJ=0.25179456745263584`, `Rfull=−0.14440468029020392`, `Ea=4.029036883450888`, `target=2.3725491578988067`. Matches reported record to ~1e−15 (exact φ; no grid offset).
- Beats Phase61 intermediate `.5642481330892415` by `.0051598527996`, Phase60 D153 base `.5650165430524434` by `.0059282627628`, old D141 `.5692533082091198` by `.0101650279195` (~1.79%). Still positive; above n9 `.429682791149131` by `.1294054891405`; no Rphi≤0, no negative R2 at record (R2 positive `.334066367`).

---

## 2. Structural landscape of the new D153 row space

- **Separating prefix:** exhaustive subsets of coordinates on D153: no injective size4 or5; **size6:45** (examples `[0,1,2,3,4,7]`, `[0,1,2,3,4,10]`); size7:189; size8:246. An injective 6-prefix ordering has up to six trailing deterministic levels (`C_i=1`, φ=0); a concrete order-search candidate, but early-prefix collisions also change. Baseline order0..11 not guaranteed optimal.
- **Single-entry edits** all `4×12×6=288` raw from new record: **0 rank drops; 165 hitting failures; 123 rank4 hitting candidates** (some may be GL4-equivalent/duplicate row spaces; dedup optional). Edits change D/profile/target nonlocally; feasible123 need exact D-trie evaluation (w1/w2/w4). Compared Phase60 D153 base had183 hit-fail/105 feasible; different row space responds differently—no fixed feasibility fraction.
- **Coordinate order:** swaps preserve hitting/rank/D relabeled/Z/weights/Ea/target/Cfull/Rfull/H−L but change sequential R2/Rphi/RJ; stabilizers give ties. All66 swaps hitting-safe. Rphi record `.559088280290` is at order0..11; order optimization is a separate lever (Phase61 intermediate `.564248` came from order search; Phase60 vs new row-space record differs via subspace search).

---

## 3. Search/order guidance and no overclaim

- **Subspace search:** canonical RREF/dedup; multi-start anneal/evolution over general rank4 hitting K with single/multi-entry edits, row replacement/crossover+re-RREF, pivot/column shears, generator replacements; hitting repair/penalty over2400 bad words; archive diversity by weight histogram/D/Rphi (same D153/Z can have different hist and different Rphi—new record vs Phase60 base). Couple/alternate with order optimization.
- **Order search:** all66 swaps, insertion/reversal/2-opt/random permutations, greedy hillclimb and SA/tabu; evaluate exact Rphi/R2/RJ/Rfull via D-trie; target injective 6-prefix orders with trailing deterministic structure; stabilizer ties are not improvements.
- **Rphi evaluation precision:** exact two-level φ(C) (or high precision) needed; grid φ offsets ~5e−6 can create apparent records/gaps; verify any new best independently (rank4, hitting2400, D, exact Rphi/R2/RJ/Rfull).
- Only general bounds `Rphi≥R2≥RJ`, `Rphi≥−target`, `Rphi≤H−L`; no monotone D-size→Rphi law; stochastic search cannot prove global n12 optimum or all-n positivity. Rphi remains positive at all known records; n9 `.429682791149` remains lower than the n12 record; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase62/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_verify_newD153.py` → `outputs/01_verify_newD153.json`, `outputs/01_run.log` | independent RREF/rank/hitting2400/D/Z/weight hist, exact φ trie Rphi/R2/RJ/Rfull/target/EC, separating-prefix counts, all288 edit rank/hitting classification, verification/search guidance theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: Phase61 synthesis/newest D153 rows, phase62 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Newest D153 record rank4,bad0/2400,D153,Z3.241831803464918,weight hist {0:1,3:2,4:4,5:8,6:8,7:20,8:30,9:32,10:32,11:14,12:2} | independent enumeration | §1; JSON |
| Rphi .5590882802896195,R2 .3340663669789712,RJ .251794567452636,Rfull−.144404680290204,Ea4.029036883451,target2.372549157899 match reported record | independent exact φ trie | §1; JSON |
| New D153 separating prefix no4/5,size6=45,size7=189,size8=246; all288 edits0 rank drops,165 hitfail,123 feasible | exhaustive counts | §2; JSON |
| Search/order guidance: RREF canonical/diversity/weight hist; all66 swaps, order hillclimb/SA/insertion/reversal, injective6-prefix targets, exact φ eval; D size nonmonotone | theory | §3 |
| New lower Rphi/≤0 candidate; global proof | **OPEN**, w1/w2/w4 | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
