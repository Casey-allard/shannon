# lq-p2-w05 — Round 2: d=5 linear / coset quotient classification

Pod `pod2_d5_push`, agent `lq-p2-w05`, tree `tree-cf3b9aaf4be9b9c1`, shared task `task-30`.
**Status: `computer-assisted (exact arithmetic)`.** No witness M>=368 was found; no record.

## Exact results

Notation: `B = {-1,0,1}^5 ⊂ F7^5` (243 elements incl. 0). A code is a union of
cosets of a subspace `H <= F7^5`; `pi: F7^5 -> F7^5/H ≅ F7^{5-k}`, `F = pi(B\{0})`;
independent sets of the quotient Cayley graph `Cay(F7^{5-k}, F)` lift to codes of
size `M = 7^k * alpha`. All arithmetic exact integers; no floats in claims.

### (a) k=3 exhaustive — KILLED

- All `140,050` 3-dimensional subspaces `H<=F7^5` enumerated exactly via dual
  2-dimensional row spaces (`W = H^⊥`) in unique 2x5 RREF: `140,050` total.
- **Exactly `1,920` are valid** (`H cap B = {0}`), checked by 242-bit masks
  `mask(w1) & mask(w2) == 0`.
- Independent re-verification: for all `1,920` valid `H`, enumerated all
  `343` codewords (`658,560` total, `342*1920` nonzero) and confirmed none lies in `B`.
- For every valid `H`, `F = pi(B\{0})` equals all `48` nonzero elements of `F7^2`;
  quotient graph is complete, so **`alpha = 1` and every k=3 coset-union code has
  size exactly `343 < 368`**.
- General proof: `theta(C7^5) = theta(C7)^5 ≈ 401.9 < 402`; two distinct H-cosets
  would give `686 > 402` independent points, impossible. Hence `alpha<=1` for
  any valid k=3 H.

### (b) BMRST K5 exact — 343 points, verified

Generator matrix (RREF over F7):
```
G_K5 = [[1,0,0,4,3],
        [0,1,0,2,6],
        [0,0,1,2,1]]
```
`7^3 = 343` distinct codewords; every nonzero codeword has a coordinate in
`{2,3,4,5}` (outside `{0,±1}`); min cyclic `L_inf = 2`; `0` bad codewords.
Witness `witness_d5_M343_bmrst_K5.json` sha256
`17d9743a468f9c62a85499feca979f9ebb77bdbf8d6fa84fccf4c0e7b3e5d105`.
Passed `tools/pod2_exact.py` (`kdtree`, `pair`, `bitset`; `ok=true, n=343`) and
campaign-root `checks/verify_lower_and_quantum.py --witness` (`verified`).
`check_bound(343,5)`: beats baseline false, threshold 368 not met, root 3.21409585.

### (c) k=2 exhaustive enumeration of H and quotient supports

- All `140,050` 2-dimensional subspaces `H<=F7^5` enumerated via 2x5 RREF.
- **Exactly `97,240` are valid** (`H cap B = {0}`).
- Quotient support sizes `|F|` range **122..228**. Exact histogram (from
  `k2_enumerate_quotients.log`, all 97,240):
```
122:480, 128:320, 134:480, 140:960, 146:3320, 154:960, 158:480, 160:3840,
164:1920, 166:320, 168:960, 174:10080, 176:960, 178:1920, 180:3840, 182:2880,
184:2400, 186:4160, 188:10880, 190:2880, 192:2880, 194:3840, 196:3840,
200:2880, 202:9600, 204:3520, 210:4800, 212:3840, 216:1920, 218:640,
220:1920, 222:960, 226:640, 228:1920
```
- Full list of valid H with quotient maps `A` (kernel H) is in `k2_quotients.json`.
- **No `alpha>=8` candidate/witness was produced before the hard stop.**
  `k2_alpha_search.py` (exact bitset branch-and-bound for alpha on the
  343-vertex quotient graph) was written but NOT executed. Exact alpha for the
  97,240 k=2 quotients is therefore NOT certified here.
- Theta upper bound: for every valid H with dim k, `7^k * alpha <= floor(theta(C7)^5) = 401`,
  hence k=2: `alpha<=8`, `M<=392`; k=1: `alpha<=57`, `M<=399`; k>=4 impossible
  (`7^4=2401>401`); k=0 is the unrestricted d5 problem. Thus **no k>=2
  linear/coset-union code can exceed 392**; k=1 (`M<=399`) is not excluded by
  this argument or by computations here. If any k=2 quotient has `alpha=8`,
  `M=49*8=392` would beat 368; this remains the open check.

## Commands (environment locked)

```bash
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=""
PY=/opt/homebrew/opt/python@3.15/bin/python3
# (a) k=3 exhaustive enumeration (~13s): 140050 total, 1920 valid
"$PY" -B -W error k3_enumeration.py | tee k3_enumeration.log
# (b) independent codeword re-verification of all 1920 H + BMRST K5 (~67s)
"$PY" -B -W error verify_bmrst_k3.py > verify_k3_and_bmrst.log
# (c) k=2 exhaustive enumeration (~18 min): 140050 total, 97240 valid
"$PY" -B -W error k2_enumerate_quotients.py | tee k2_enumerate_quotients.log
# witness verification
"$PY" -B -W error ../../tools/pod2_exact.py witness_d5_M343_bmrst_K5.json > verify_pod2_bmrst.json
# from campaign root:
"$PY" -B -W error checks/verify_lower_and_quantum.py \
  --witness runs/round2/pod2_d5_push/agents/lq-p2-w05/witness_d5_M343_bmrst_K5.json \
  --json-out runs/round2/pod2_d5_push/agents/lq-p2-w05/verify_shared_bmrst.json
```

## Captured outputs / files

- `k3_enumeration.json` — 140,050 total; 1,920 valid H; F-size distribution `{48:1920}`; full valid list.
- `verify_k3_and_bmrst.json` — 1920 H / 658,560 codewords checked, 0 bad; all quotient graphs complete; BMRST verified.
- `k2_quotients.json` — 140,050 total; 97,240 valid H (u,v,A,F_size).
- `k2_enumerate_quotients.log` — progress + histogram.
- `witness_d5_M343_bmrst_K5.json` — exact WITNESS_FORMAT discrete_z7, sha256 `17d9743a...e5d105`.
- `verify_pod2_bmrst.json`, `verify_shared_bmrst.json` — both pass.
- `k2_alpha_search.py` — staged exact alpha solver (not run; next step).

## Honest blockers

- No zero-conflict M>=368 witness; no new certified lower-bound record.
- k=2 exact `alpha` search and k=1 analysis were not completed before SYNC_02.
- No binaries/ELF/temp files remain; all writes only under this round-2 agent dir.
