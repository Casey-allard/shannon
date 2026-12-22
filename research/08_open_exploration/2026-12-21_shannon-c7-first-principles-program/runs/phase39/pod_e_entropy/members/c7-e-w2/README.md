# c7-e-w2 — Phase 39: general n21 7D hitting K via greedy column cover — partial: no full cover found

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-185`) |
| Target | construct general 7D hitting `K≤F7^21` via greedy/random column covers + local Grassmannian moves; evaluate R2/Rphi via MITM D-trie; seek below n9 baselines or ≤0 |
| Status | **partial/negative construction** — greedy 21-column cover over pool350 (21 structured direct-sum seed columns +329 random) **did not reach full 823,542-word coverage** in 12 attempts; residual uncovered counts `[6,62,34,4,272,4,48,216,34,258,4,62]` (min **4**); 1-swap repair did not close; **no admissible general hitting K was obtained, hence no R2/Rphi evaluated for general Ks** |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_general_n21_search.py`, `outputs/01_general_n21_search.json` |

---

## 0. Setup / coverage attempt

- 7D K has 21 columns `ℓ_i∈(F7^7)*`; hitting requires covering all
  `7^7−1=823,542` nonzero k-vectors by `k·ℓ_i∈{3,4}`. Full bitmask per
  column is ~100 KB; vectorized mask construction over 823,542×7.
- Pool: 21 **structured direct-sum seed columns** (seven axes × stable line
  `(1,2,3)`, which alone form a valid hitting cover) +329 random nonzero
  columns =350 masks (~4.5s build).
- Greedy set cover (max uncovered gain with random near-ties; 21 columns
  capacity) run 12 times; then attempted 1-swap repair replacing any
  selected column with a pool column to reach full coverage.
- **Result:** all 12 greedy runs left residual uncovered vectors; residual
  counts `[6,62,34,4,272,4,48,216,34,258,4,62]`; min residual **4**.
  1-swap repair did not find a full cover. No admissible general hitting K
  was produced; therefore **no R2/Rphi/D-trie values for general K** in this
  run (no invalid near-cover evaluated).
- Timing: xlist build0.46s, pool build ~4s, 12 greedy+repair runs ~12s total.
- Local Grassmannian moves (RREF free-entry/pivot/column swaps/shears/
  generator replacement) were prepared but not run on an admissible general
  base because none passed full hitting; direct-sum n21 baselines from
  Phase36 remain valid and positive (min R2 `.050201623218`, min Rphi
  `1.011856245252`), not re-claimed as general.

## 1. Coverage limits / handoff

- **No general hitting K constructed** in this partial attempt; greedy
  column cover from random/structured pool needs either larger/different
  column pool, stronger repair (multi-swap/ILP), or a structured general
  cover design. This is a construction failure, not evidence against
  general Ks.
- No R2/Rphi≤0 or drop below n9 `.006290758767`/`.429682791149` claimed or
  tested for general n21 K; no exact certificate; no unconditional Theta
  claim; EOH out of scope; corridor unchanged.
- Direct-sum n21 results (Phase36) remain the only n21 evaluated values:
  R2 min `+.050201623218` (`n9best+2·n6R2min`), Rphi min `+1.011856245252`
  (`n9Rphimin²⊕line`), all positive.

## 2. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase39/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_general_n21_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_general_n21_search.py` → `outputs/01_general_n21_search.json` | pool/greedy cover and 1-swap repair; residual counts; no admissible general K; MITM evaluator code present but not invoked for general K |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 3. Handoff summary

- Pool350 greedy 21-column cover: 12 attempts, residual min4 (list in JSON);
  1-swap repair failed; **0 general hitting K, no general R2/Rphi values**.
- Coverage/timing and failure mode reported; no invalid candidate claimed as
  crystal; direct-sum Phase36 baselines remain positive; no exact
  certificate; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.
