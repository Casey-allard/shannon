# c7-e-w2 — Phase 53: n21 F7^6 shear scan — **partial only** (s=0 verified; 2 extra shears; full scan not completed)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-227`) |
| Target | adapt full16807 DP/parallel code to n21 F7^6 (117649 shears; s↔−s 58825 canonical); Base2 n18 D1551 shear-best rows; full/systematic scan; verify s0 product Rphi `.1.018591375504`; seek below n21 record `1.011856245252`/n9/≤0 |
| Status | **PARTIAL, honest timeout/coverage** — Base2 K18 verified exactly (D1551, R2 `.513544025631`, Rphi `.866100712550`); **s=0 n21 product verified D4653, R2 `.594795236719`, Rphi `1.0185913755041374`** (matches expected); only **3 n21 shears** evaluated: s0, s=[0,0,0,0,0,1], s=[0,0,0,0,1,0]. Full n21 scan NOT completed (per-eval ~0.66–0.82s single core; 58825 canonical would be ~11–13h single-core). No below n21 record; no below n9; no Rphi≤0. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_probe_n21.py`, `outputs/01_probe_n21.json` |

---

## 0. Base2 K18 and n21 construction verified

Loaded K15 Phase51 rows; Base2 from Phase52 best shear `s=[0,0,0,0,2]`:
K18 rows `(K15_i | t_i w) i=1..5` plus `(0^15|L)`, `t=[0,0,0,0,2]`,
`V=(1,1,6)`, `w=(5,5,2)`, plus row6 `(0|L)`. Exact D-trie:
**D=1551, R2 `.51354402563073`, Rphi `.86610071255048`**, matching
Phase52 best shear. n21 construction `K21` rows `(K18_i|ψ_i) i=1..6`
plus `(0^18|L)`, `ψ_i=s_i w`, `s∈F7^6` (117649 shears; s↔−s canonical
58825). D21 = `X18(0)×0 ∪ X18(−s)×V ∪ X18(s)×(−V)`, where X18 derived
from K15 cube15 syndrome groups (3^15 grouping took **74.3 s** under load).
Rank6/hitting by triangular construction; s=0 product D=3·1551=**4653**.

## 1. Evaluated n21 shears (only 3 completed)

| s | D | R2 | R_phi | eval time |
| :--- | ---: | ---: | ---: | ---: |
| **[0,0,0,0,0,0]** | **4653** | **.594795236719** | **1.018591375504** | .82 s |
| [0,0,0,0,0,1] | 5781 | .593322120327 | 1.145101231102 | .66 s |
| [0,0,0,0,1,0] | 4935 | .819754431547 | 1.247078119584 | .78 s |

- **s=0 verified** D4653, R2 `.5947952367193801`, Rphi
  `1.0185913755041374`; matches expected product and additive
  `.51354402563073+.08125121108888=.59479523671961`,
  `.86610071255048+.152490662954=.1.018591375504`.
- Best of the 3 evaluated is **s=0 Rphi `1.018591375504`**, still above
  n21 record `1.011856245252` (by `.00673513`), above n9 `.429682791149`;
  no Rphi≤0; no negative R2 among evaluated.
- s=[0,0,0,0,0,1] has slightly lower R2 `.593322` but higher Rphi `1.1451`;
  s=[0,0,0,0,1,0] both higher.

## 2. Coverage / failure mode (critical)

- **Full/systematic 178649? no—117649 shear scan NOT completed.** Only 3
  of 58825 canonical (6 of117649 with mirrors) evaluated.
- Runtime observed: build cube15 grouping **74.3s** (variable system load;
  Phase52 measured21.5s), then **~0.66–0.82s per n21 D-trie evaluation**
  (single core; D4653–5781 depth21). Extrapolation: 58825 canonical ×.7s
  ≈ **11.4 h single-core**, ~1.4–1.6 h on8 cores—beyond the delivery
  window. No honest full-scan result exists from this run.
- Script `01_probe_n21.py` is the probe only; it did not write a full-scan
  JSON automatically; output file `01_probe_n21.json` records the 3
  evaluated shears/timings/coverage.
- No below n21/n9 Rphi claim; no full-scan minimum claim; no negative R2
  beyond known n12; no exact algebraic certificate; no all-n proof; no
  unconditional Theta claim; EOH out of scope; corridor unchanged.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase53/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_probe_n21.py
```

| file | content |
| :--- | :--- |
| `scripts/01_probe_n21.py` | Base2 K18 rows/verification; cube15 grouping; X18 builder; n21 D21 construction; s=0 + two generic shear evaluations |
| `outputs/01_probe_n21.json` | K18 verification; n21 construction; 3 evaluated shears/timings; full-scan not-completed coverage |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- Base2 K18 verified D1551/R2 `.513544025631`/Rphi `.866100712550`.
- n21 s=0 product verified **D4653, R2 `.594795236719`, Rphi `1.018591375504`**, matching expected; no below n21 record `1.011856245252`; no below n9.
- **Only 3 shears evaluated; full117649 scan not completed**; per-eval
  ~0.66–0.82s; full canonical58825 extrapolates ~11–13h single core. This
  is an honest partial/timeout result, not a negative full-scan result.
- No exact certificate; no unconditional Theta claim; EOH out of scope;
  corridor unchanged.
