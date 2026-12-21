# lq-p1-w16 — Round-2 d=6 push: exact exchange sweep + blocker-set LNS from M=1120

**Agent:** `lq-p1-w16` (Pod 1, Round-2 d6 push, task-29, tree-cf3b9aaf4be9b9c1)
**Assignment:** Exact exchange sweep + focused LNS from the d=6 M=1120 start witness (push toward M=1121..1198).
**Bottom line:** **No improvement over M=1120 was found.** Best verified d=6 packing remains the START witness `START_d6_M1120.json` (M=1120, exact 0-conflict; shared Pod-6 verifier accepted; SHA-256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`). No `witness_d6_M*.json` for M>1120 was produced. Exhaustive exact negative evidence: no 1-for-2, 2-for-3, or 3-for-4 exchange, and no improving blocker-set exchange `R=N_I(x)` for any of the 110,242 distinct blocker sets with `|R| ≤ 12` (115,849 grid sites) using exact MIS reinsertion.

**Honesty:** M=1120 is **below** the certified baseline threshold. At d=6, `M ≥ 1198` is required to beat `Theta(C7) >= 3.2588407547461085` (`1198^(1/6) = 3.258938285739...`); any `M ∈ [1121, 1197]` would be a new intermediate integer record but still below baseline. Neither was found.

---

## 1. Start witness and exact field analysis

- Start: `runs/round2/pod1_d6_push/START_d6_M1120.json` (read-only input), witness_id `lq-p1-w09-d6-M1120-lns-v1`, d=6, M=1120.
- SHA-256: `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7` (matches `START_d6_M1120.json.sha256`).
- Coordinates: integer `Z_7^6`, 117,649 grid sites, all distinct, in `[0,6]`.
- **Method A** exact integer sparse convolution `Φ_count(x) = #{y∈I : x−y ∈ Q^6}`, `|Q^6|=3^6=729`: every seed point has `Φ_count = 1` ⇒ 0 conflicts.
- **Method B** direct pairwise cyclic-coordinate Chebyshev test: 0 conflicting pairs.
- FFT vs sparse integer counts equal on all 117,649 cells (rounding error `7.105e-15`).

### Exact statistics (full `7^6 = 117,649` grid)

| `Φ_count` statistic | Value |
|---|---:|
| min | **1** (no insertable site) |
| max | 19 |
| mean | 6.9399654905694055 |
| std | 2.4057565965283874 |
| sum | 816,480 = 1120 × 729 |
| `Φ_count = 0` (insertable) | **0** |
| `Φ_count = 1` | 1,358 = 1,120 seed points + 238 non-seed satellites |
| `Φ_count = 2` / `3` / `4` | 1,513 / 4,625 / 10,158 |
| `Φ_count ≤ 5` / `≤ 8` | 32,810 / 88,697 |

Quantiles: 0% = 1; 0.1% = 1; 1% = 1; 5% = 3; 10% = 4; 25% = 5; 50% = 7; 75% = 8; 90% = 10; 95% = 11; 99% = 13; 99.9% = 15; 100% = 19.
Full histogram in `analyze_output.txt`.

`c1 = 1/(2cos(π/7)) = 0.5549581320873712`; `θ(C7) = 3.317667207394096`; `θ^6 = 1333.5119773618067`.
**Lovász-weighted field** (`K_1(0)=1, K_1(±1)=c1`): min 0.14748898226795104, max 1.3039746338523295, mean **0.8398874693392606** = 1120/θ^6, std 0.13626434012886432; deep voids `<0.7`: **18,347**; `Φ_lov = 0`: 0; max deviation at seed points `4.44e-16`.
(Literal binary indicator reading: `Φ_count` has min=1, so 0 insertable and 0 deep voids `<0.7`; as in Round 1 the `c1`-consistent weighted kernel is the informative reconstruction.)

## 2. Exhaustive exchange searches (`exchanges_d6.py`)

Conflict-key groups on the current M=1120 set: 112,904 distinct keys; group-size histogram by key length `{1:1120, 2:1364, 3:4176, 4:9442, ..., 19:2}`.

| Exchange class | What was tested | Result |
|---|---|---|
| **1-for-2** | every size-1 key group (seed point + its unique-conflict satellites); exact MIS of group | no group has MIS > 1 ⇒ **none** |
| **2-for-3** | all **1,364** distinct size-2 keys `R={p,q}`; pool = all sites whose conflict key ⊆ R; exact MIS | no pool has MIS > 2 ⇒ **none** |
| **3-for-4** | all **7,366** candidate `R` (4,176 size-3 keys plus unions of two size-2 keys sharing an element); pool = all sites with key ⊆ R; exact MIS | no pool has MIS > 3 ⇒ **none** |

Reasoning for completeness of these classes: if all size-1 key groups are cliques (1-for-2 negative), any `R` built only from size-1 keys has MIS ≤ |R|; hence a 2-for-3 improving `R` must contain a size-2 key (so `R` is a size-2 key), and a 3-for-4 improving `R` must be a size-3 key or contain two size-2 keys (or a size-2 key plus a seed, which would require an already-existing 2-for-3 gain). Runtime 17.2 s.

## 3. Blocker-set LNS scan with exact MIS reinsertion (`blocker_scan.py`)

For every grid site `x` with conflict count `c = |R|`, `R = N_I(x)` is the set of all seed points conflicting with `x`. Remove all of `R`; the candidate pool is `P(R) = {z : N_I(z) ⊆ R}`; an exact maximum independent set `T` of `P(R)` gives the best replacement using only sites whose conflicts were entirely inside `R`. If `|T| > |R|` this is a strict improvement.

Scanned **all distinct blocker sets with `1 ≤ |R| ≤ 12`**:

| |R| | sites | distinct R tested |
|---:|---:|---:|
| 1 | 1,358 | 234 |
| 2 | 1,513 | 1,364 |
| 3 | 4,625 | 4,176 |
| 4 | 10,158 | 9,442 |
| 5 | 15,156 | 14,531 |
| 6 | 19,122 | 18,343 |
| 7 | 19,910 | 19,288 |
| 8 | 16,855 | 16,353 |
| 9 | 12,353 | 12,040 |
| 10 | 7,992 | 7,791 |
| 11 | 4,506 | 4,413 |
| 12 | 2,301 | 2,267 |
| **total** | **115,849** | **110,242** |

**Result:** no improving blocker-set exchange; maximum candidate-pool size encountered 57; runtime 503.6 s. This subsumes the 1/2/3-for-4 scan as special cases for `R=N_I(x)`.

## 4. Shared verifier receipt

`checks/verify_lower_and_quantum.py --witness START_d6_M1120.json --json-out verify_start_shared.json` → exit 0, `ok: true`, `accepted: true`, `passed: 1`, `failed: 0`, `accepted_as_certificate: 1`.
Checks all true include `schema.*`, `duplicates_unique`, `conflict_bigint_bitmask`, `conflict_direct_cyclic`, `methods_agree`.

## 5. Files

| File | Role |
|---|---|
| `d6core.py` | exact d=6 utilities: encoding, sparse integer counts, direct pairwise check, CSR conflict lists, exact bitset MIS, exact two-method witness verification, witness/SHA-256 writer. |
| `analyze_d6.py` | exact field/void analysis of START; writes `counts.npy`, JSON to stdout. |
| `analyze_output.txt`, `analyze_stderr.txt` | captured output/stderr of `analyze_d6.py`. |
| `counts.npy` | exact int16 `Φ_count` field over all 117,649 sites (235 KB). |
| `exchanges_d6.py` | exhaustive 1-for-2, 2-for-3, 3-for-4 exchange search with exact MIS reinsertion. |
| `exchanges_output.txt`, `exchanges_stderr.txt` | captured output/stderr (`final_M: 1120`, no improvements). |
| `blocker_scan.py` | blocker-set `R=N_I(x)` exchange scan with exact MIS reinsertion, `c ≤ 12`. |
| `blocker_output.txt`, `blocker_stderr.txt` | captured output/stderr (no improving move; max pool 57). |
| `verify_start_shared.txt`, `verify_start_shared.json`, `verify_start_shared.stderr.txt` | shared Pod-6 verifier receipt for START M=1120. |
| `submission.json` | machine-readable submission record. |

No `witness_d6_M*.json` for M>1120 exists in this directory because no verified improvement was found. No `__pycache__`, `.pyc`, binaries, or temp files remain.

### Rerun commands (from this directory, pinned interpreter)

```bash
START=$(cd ../../ && pwd)/START_d6_M1120.json
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_d6.py "$START" > analyze_output.txt
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error exchanges_d6.py "$START" v1 > exchanges_output.txt
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error blocker_scan.py "$START" v2 12 > blocker_output.txt
```

## 6. Falsifier

- Any WITNESS_FORMAT d=6 witness with `M > 1120` passing the shared verifier `checks/verify_lower_and_quantum.py --witness <file>` (and local `d6core.verify_independent`) refutes "best verified M remains 1120". A claimed witness must have distinct integer coordinates in `[0,6]^6`, `claimed_M == len(points) == M > 1120`, and 0 conflicts by both methods.
- A single site `x` with `Φ_count(x)=0` would refute maximality: check `counts.npy[enc(x)] == 0` (none exists).
- An improving 1-for-2 / 2-for-3 / 3-for-4 or blocker-set exchange would refute the corresponding negative: `exchanges_d6.py` / `blocker_scan.py` would report `improvements` non-empty and write a witness.
- Failure of `verify_start_shared.txt` (`ok: false` or any conflict check false) would refute the baseline verification.

## 7. Blockers / honest negative conclusion

- No M>1120 witness found. Everything completed is exact negative evidence: M=1120 is maximal (no insertion), and it is locally optimal under exhaustive 1-for-2, 2-for-3, 3-for-4 exchanges and under every single-target blocker-set exchange with `|R|≤12` with exact MIS reinsertion.
- The Round-2 wrap-up order arrived before randomized plateau/annealing multi-target LNS (neutral exact-MIS moves, union-of-blockers `R=N(x)∪N(y)`, larger clusters/MILP LNS) could be launched; those are the natural next steps to escape this local optimum.
- All work stayed inside `runs/round2/pod1_d6_push/agents/lq-p1-w16/`; read-only inputs were `START_d6_M1120.json` and the shared verifier. No subagents, no git, no package installs, pinned interpreter used everywhere with `-B -W error`.
- Closed-bucket check: direct constructive lower-bound search on finite `Z_7^6` packings with exact verification; no classical upper-bound engine or spectral certificate proposed or revived.
