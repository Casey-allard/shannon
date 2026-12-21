# p3-w01 — Round 2 (T-4): Corrected benchmark provenance and independence audit

**Status:** `computer-assisted (exact arithmetic)` · **finite-level only** · `is_candidate: false` · `gate_passed: false` · **no Θ(C₇) bound, no corridor movement.**
The record codes are **lower-bound benchmarks**, not upper bounds.

**Headline:** SYNC_01 E3 is confirmed. The canonical $d=6$ record is **$M=1118$**, not $M=1109$.
The four listed $M=1118$ files encode **exactly two distinct zero-conflict independent sets** in
$C_7^{\boxtimes 6}$: set **A_chiral_1118** (carried identically by three files) and set
**B_cycle2_1118** (one file). Both have **0 adjacent unordered pairs**, size 1118, 1118 unique
points, coordinates in 0..6. Their intersection is **718**, union **1518**, each has 400 points
outside the other, and $1118^{1/6}=$\texttt{3.2216149645731527} (matches the stored JSON header).
$\lfloor\vartheta(C_7)^d\rfloor$ for $d=1..7$ = **[3, 11, 36, 121, 401, 1333, 4424]** is certified
with exact rational interval arithmetic.

## Artifacts

| file | bytes | SHA-256 | contents |
|---|---:|---|---|
| `script.py` | 38510 | `7a92e0ce1f59845147c301713d6c74f660818c9627f667f2bc3a0575132ce429` | standalone runnable audit (stdlib + NumPy; writes `corrected_benchmark.json`, prints full JSON to stdout) |
| `output.json` | 60628 | `6c3644beb0c475891d000f4f5ab0b8436fc58272823dab9ecc9ee5b385c3213f` | exact captured stdout of the command below |
| `corrected_benchmark.json` | 55334 | `8e8f916a399f7575a323ca0de0574f29f8259aac16aeeac50df3777f07652452` | corrected canonical benchmark table + superseded reference + SYNC checks + floors |
| `submission.json` | — | — | template-shaped submission record |
| `prior_art.md` | — | — | Round-2 prior-art queries and hits |

Run command (from this directory):

```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

Result: **exit 0, stderr empty, `summary.all_checks_passed = true`**; deterministic (a second run
reproduced the identical `output.json` SHA-256 `6c3644be…`). No `__pycache__`, `.pyc`, or binaries.
Script hashes/paths in `corrected_benchmark.json` are deterministic; it writes only
`corrected_benchmark.json` next to itself.

## 1. Corrected canonical benchmark table, d = 4..7

$\vartheta(C_7)=7\cos(\pi/7)/(1+\cos(\pi/7))$ evaluated in float64 is `3.317667207394096`
(map quotes `3.3176672073940954`). Paths are repo-relative; absolute paths are in
`corrected_benchmark.json` / `output.json`.

| record | d | M | file | SHA-256 | $M^{1/d}$ | $M/\vartheta(C_7)^d$ | $\lfloor\vartheta(C_7)^d\rfloor$ |
|---|---:|---:|---|---|---:|---:|---:|
| `d4_M108` | 4 | 108 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt` | `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20` | `3.2237097954706257` | `0.8914407336976096` | 121 |
| `d5_M367` | 5 | 367 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt` | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` | `3.257865966783516` | `0.9130655635523249` | 401 |
| **`d6_M1118`** | **6** | **1118** | `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt` | `44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a` | `3.2216149645731527` | `0.8383876702868682` | 1333 |
| `d7_M3670` | 7 | 3670 | `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json` | `6c167dea3c1d0bfebbe01b0074cb7c25dfac0f5344702f63474f36fe9559d806` | `3.2302639388852024` | `0.8295380727171137` | 4424 |
| `d7_M3686` | 7 | 3686 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt` | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` | `3.2322720320894334` | `0.8331545874755534` | 4424 |

**Canonical d=6 choice:** `runs/round1/pod4_witness/data/d6_stage25_1118.txt` (leading `#` comment
line skipped), cited first in SYNC_01 E3. Its ordered point list is **identical** to
`d6_stage25_sprint25_1118.txt` and to the original stored `d6_chiral_1118_champion.json`
(ordered-list SHA-256 `aeeaafcedad22bcd15bcca66c82ad4fb26b29ac6cdd67a42f42588d929ecd439`;
sorted-point-set SHA-256 `41c72398e77115832b38dd97853ac4bd57dc8951915be6d330659c1f65fdb3ab`).
The distinct alternative `d6_stage25_1118_cycle2.txt` is recorded in the d6 entry with
intersection 718 / union 1518. The four unchanged canonical records reproduce the frozen
Round-1 p3-w01 values exactly (same hashes, M, ratios, adjacency 0).

### Superseded reference (old d=6 record)

| record | d | M | file | SHA-256 | $M^{1/6}$ | $M/\vartheta(C_7)^6$ | status |
|---|---:|---:|---|---|---:|---:|---|
| `d6_M1109_superseded` | 6 | 1109 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt` | `57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714` | `3.217278013254208` | `0.8316385745511062` | **superseded by M=1118**; still a valid zero-conflict independent set of size 1109 |

## 2. Per-code independence audit (canonical + superseded)

Every code: unique points = M, duplicates = 0, all raw coordinates integers in 0..6 (no mod-7
reduction), zero-shift exact count $r(0)=M$, max count at any nonzero shift in
$\{0,\pm1\}^d\bmod 7$ = 0. **Exact integer autocorrelation** computes
$r(e)=\sum_{a\in I}\mathbf 1_I(a+e\bmod 7)$ in `int64` over all $3^d$ shifts; adjacent unordered
pairs $=(\sum_e r(e)-r(0))/2$. The **independent FFT check** computes
`ifftn(|fftn(indicator)|^2).real`, rounds at every shift cell and compares to the exact integers.

| record | d | M | $3^d$ cells | exact adjacent unordered pairs | FFT mismatches | FFT max rounding residual | $\sum_\chi\lvert\hat x\rvert^2$ | $7^d M$ | Parseval rel. err | all checks |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `d4_M108` | 4 | 108 | 81 | **0** | 0 | `2.842170943040401e-14` | 259308.0 | 259308 | 0.0 | pass |
| `d5_M367` | 5 | 367 | 243 | **0** | 0 | `1.7053025658242404e-13` | 6168169.0 | 6168169 | 0.0 | pass |
| `d6_M1118` | 6 | 1118 | 729 | **0** | 0 | `6.821210263296962e-13` | 131531581.99999999 | 131531582 | `1.132896067033365e-16` | pass |
| `d7_M3670` | 7 | 3670 | 2187 | **0** | 0 | `1.3642420526593924e-12` | 3022402810.0 | 3022402810 | 0.0 | pass |
| `d7_M3686` | 7 | 3686 | 2187 | **0** | 0 | `2.2737367544323206e-12` | 3035579498.0 | 3035579498 | 0.0 | pass |
| `d6_M1109` (superseded) | 6 | 1109 | 729 | **0** | 0 | `2.2737367544323206e-13` | 130472741.0 | 130472741 | 0.0 | pass |

For every row the rounded inverse-FFT autocorrelation summed over all $7^d$ cells equals $M^2$
exactly (difference 0). Parseval tolerance is `1e-9` relative; the small nonzero $d=6$ sum is
float64 rounding of the FFT and is within `1.9e-8` absolute of the integer 131531582.

## 3. M=1118 candidate-file audit (4 listed files + 2 source champions)

| file | bytes | SHA-256 | point set | M | unique | adj. pairs | FFT mism. | FFT max resid | Parseval rel. err |
|---|---:|---|---|---:|---:|---:|---:|---:|---:|
| `runs/round1/pod4_witness/data/d6_stage25_1118.txt` (1 `#` comment line) | 13553 | `44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a` | **A** | 1118 | 1118 | **0** | 0 | `6.821210263296962e-13` | `1.132896067033365e-16` |
| `runs/round1/pod4_witness/data/d6_stage25_1118_cycle2.txt` (1 `#` comment line) | 13524 | `e66ea0589dfadf592716546e4eef0456afe2bedc4a800e48ce3e61b84f11d1bb` | **B** | 1118 | 1118 | **0** | 0 | `2.2737367544323206e-13` | 0.0 |
| `runs/round1/pod4_witness/data/d6_stage25_sprint25_1118.txt` (1 `#` comment line) | 13550 | `24459b31ee222897caffa018c8c7d4a22eb94d932d0aad0bb7e06292a838a0f6` | **A** | 1118 | 1118 | **0** | 0 | `6.821210263296962e-13` | `1.132896067033365e-16` |
| `research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json` | 22458 | `0bbc6ad02148589e198b0d58ecbaa5912d73daea84aa07d16ff46ed20020d8f8` | **A** | 1118 | 1118 | **0** | 0 | `6.821210263296962e-13` | `1.132896067033365e-16` |
| source: `research/04_specialized_attacks/stage25_theta_c7/primal/d6_cycle2_champion.json` | 44950 | `5122a7ccf92bd873cd13ceb0fb5fdcf7339000a77d865259f623650f94e4a885` | **B** | 1118 | 1118 | **0** | 0 | `2.2737367544323206e-13` | 0.0 |
| source: `research/04_specialized_attacks/stage25_theta_c7/primal/d6_sprint25_champion.json` | 44950 | `e5ac7ea30f7f91234efb4e83999dd8052b6c91fcf6be159633ef904293b2d012` | **A** | 1118 | 1118 | **0** | 0 | `6.821210263296962e-13` | `1.132896067033365e-16` |

All six files pass: coordinates all in 0..6, 1118 unique points, 0 duplicates, exact int64
adjacent unordered pairs 0 over 729 shift cells, FFT matches exact integers at all 729 cells,
max nonzero-shift count 0, rounded FFT autocorrelation sum over all $7^6=117649$ cells equals
$M^2=1249924$ exactly. The two source champion JSONs (stage 25 originals) have top-level
`vertices` identical to the extracted txt files (cycle2 champion → B, sprint25 champion → A);
their headers are `d=6, size=1118, rate=3.2216149645731527, raw_inv=0`, with
`min_1d_slice` 82 (cycle2) and 95 (sprint25/chiral); `d6_chiral_1118_champion.json` header is
`d=6, size=1118, rate=3.2216149645731527, min_1d_slice=95, raw_inv=0`.

### SYNC_01 E3 claim checks

| SYNC_01 E3 claim | observed | pass |
|---|---|---|
| d=6 record is **M=1118, not M=1109** | canonical d6 = 1118; old 1109 loaded and kept as superseded reference | ✅ |
| **two distinct** zero-conflict independent sets of size 1118 exist | four listed files encode **exactly 2 distinct point sets**, A and B; both independent with 0 adjacent pairs | ✅ |
| **intersection 718** | $|A\cap B|=718$ (only-in-A = only-in-B = 400) | ✅ |
| **union 1518** | $|A\cup B|=1518$ ($1118+1118-718$); Jaccard 0.47299077733860345 | ✅ |
| **rate 3.2216149645731527** | $1118^{1/6}=$ `3.2216149645731527`; equals stored JSON header rate exactly | ✅ |
| old d=6 M=1109 superseded | `seed_d6_1109.txt`: M=1109, sha256 `57cf1b4d…`, independent (0 pairs), $1109^{1/6}=3.217278013254208$, ratio 0.8316385745511062 | ✅ reference |

**Important nuance recorded in output:** the four listed M=1118 files are **not four distinct
codes**. Set A (chiral) is triplicated: `d6_stage25_1118.txt`, `d6_stage25_sprint25_1118.txt`
and `d6_chiral_1118_champion.json` have identical ordered point lists (ordered-list SHA-256
`aeeaafcedad22bcd15bcca66c82ad4fb26b29ac6cdd67a42f42588d929ecd439`). Set B (cycle2) is carried by
`d6_stage25_1118_cycle2.txt` (ordered-list SHA-256
`c3f02fdc18268bc043de7ec30280d1c6680da6da866ffcd157565dd0aedd148f`). The two distinct sets have
sorted-point-set SHA-256 `41c72398…` (A) and `3c0589b2…` (B). Both source champion JSONs confirm
the extraction mapping. Pairwise intersections of all six listed-file pairs are in
`corrected_benchmark.json` → `M1118_files.pairwise_comparisons_among_listed_files`.

## 4. Exact-rational certification of $\lfloor\vartheta(C_7)^d\rfloor$, d=1..7 = [3,11,36,121,401,1333,4424]

With $t=2\cos(\pi/7)$ ($t^3-t^2-2t+1=0$) and $\vartheta=7t/(t+2)$, $\vartheta$ is the root of
$q(x)=x^3+7x^2-49x+49$ in $(3,4)$. On $[3,4]$, $q'(x)=3x^2+14x-49\ge q'(3)=20>0$ and
$q''(x)=6x+14>0$, so $q$ is strictly increasing. Exact `Fraction` evaluation at
$a=3317667/1000000$, $b=3317668/1000000$ gives $q(a)=-6.318900820037\times10^{-6}<0$ and
$q(b)=2.4149197101632\times10^{-5}>0$, certifying $\vartheta\in(a,b)$. Then exact rational powers
give $a^d<\vartheta^d<b^d$; in every case $\lfloor a^d\rfloor=\lfloor b^d\rfloor$:

| d | rational lower $a^d$ (float) | rational upper $b^d$ (float) | float64 $\vartheta^d$ | certified floor |
|---:|---:|---:|---:|---:|
| 1 | 3.317667 | 3.317668 | 3.317667207394096 | **3** |
| 2 | 11.006914322889 | 11.006920958224 | 11.006915699018139 | **11** |
| 3 | 36.51727642087618 | 36.5173094416291 | 36.51728326918374 | **36** |
| 4 | 121.15216291141901 | 121.15230898059073 | 121.15219320529195 | **121** |
| 5 | 401.9425328698388 | 401.94313863101854 | 401.9426585010709 | **401** |
| 6 | 1333.5114771986794 | 1333.513888855694 | 1333.5119773618067 | **1333** |
| 7 | 4424.147022023311 | 4424.156356612092 | 4424.148957960524 | **4424** |

Exact certificate fields are in `corrected_benchmark.json` → `theta_power_floors`.

## 5. What is exact, what is numerical, what is not claimed

- **Exact integer/combinatorial facts:** SHA-256 digests and byte sizes, strict parse/cardinality,
  uniqueness, coordinates in 0..6, exact int64 autocorrelation at all shifts of $\{0,\pm1\}^d$
  and the **0 adjacent unordered pairs** result, FFT-rounded/exact agreement counts, pairwise
  set intersections/unions/equality, and the exact Fraction floor certificates.
- **Finite-level floating-point evaluations:** FFT rounding residuals, Parseval residuals,
  $M^{1/d}$, $M/\vartheta(C_7)^d$, and the float64 values of $\vartheta^d$.
- **Not claimed:** no $\Theta(C_7)$ upper or lower bound; lower-bound record codes only; no
  $d\to\infty$ or $d\ge8$ statement; no corridor movement; no candidate mechanism; no claim that
  these codes are maximum. `is_candidate=false`, `gate_passed=false`.
- **Prior art:** the three champion JSONs are archived stage-25 records referenced by 38 files
  across stages 36/40/41; 30 files in stage-25 primal mention 1118; the intersection/union claim
  exists only in SYNC_01 / the obstruction-map append. See `prior_art.md`.

## Falsifier

Re-run `script.py`. Refuted by any SHA-256 mismatch; any duplicate point; any coordinate outside
0..6; any nonzero exact integer shift count $r(e)$ for a nonzero $e\in\{0,\pm1\}^d\bmod7$; any
FFT-rounded vs exact-integer mismatch; Parseval relative error $\ge 10^{-9}$; failure of the
Fraction floor certificate; any SYNC_01 claim check false; or failure to exit 0 with
`summary.all_checks_passed=true`.

## Closed-bucket check

Closest bucket: **18** (Multi-Mode Bohr-Set Dichotomy / exp111 record codes). This is a
finite-level provenance, independence and corrected-benchmark audit, not a candidate mechanism;
it breaks no closed assumption and claims no bound or corridor movement.
