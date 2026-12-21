# p1a-w3 — Behrend/Rankin sphere constructions, additive statistics, and a Species-1 diagnostic

Agent `p1a-w3`; pod `pod1_transplant`; subteam `additive_combinatorics`.
All files in this directory are the exclusive write scope of this agent. No sibling/pod outputs were read.

## 0. One-screen verdict

- **Killed (exact + written proof):** Behrend/Rankin sphere-shell constructions do **not** give independent sets of $C_7^{\boxtimes d}$ and cannot give a $\Theta(C_7)$ lower/upper-bound operation. The first integer-sphere failure is exact at $d=2,r=1$: $(0,1),(1,0)\in S_1$ differ by $(1,-1)\in\{-1,0,1\}^2\setminus\{0\}$. For every $d\ge2$, $S_1=\{e_1,\dots,e_d\}$ is a $d$-clique of forbidden differences $e_i-e_j$.
- **Proved (written proof + exact finite check):** By pigeonhole some integer shell has size $\ge 7^d/(36d+1)$. For every $d\ge8$ this exceeds $\vartheta(C_7)^d\ge\alpha(C_7^{\boxtimes d})$, because $(7/\vartheta)^d/(36d+1)\to\infty$ ($7/\vartheta=2.1099\ldots$); hence the largest Behrend sphere is not independent for any $d\ge8$. The cube-packing bound $\alpha\le3.5^d$ gives the same conclusion for $d\ge9$.
- **Computer-assisted exact:** exhaustive conflict counts for all integer shells $d=1,\ldots,7$; exact maximum independent subset inside any single shell for $d=2,3,4$ (MILP, values $3,9,31$) and $d=5$ (exact all-shell MILP, value $90$); exact verification that the staged record codes have 0 forbidden edges; exact validated-FFT additive statistics (3-AP counts, sumsets, additive energy).
- **Species-1 gate:** the diagnostic candidate `candidates/three_ap_surplus/` **passes the shared verifier, `gate_version 2026-12-20-v5`, runtime ~2.0 s, `passed: true`**. It is a *diagnostic structure-surplus margin only*; it is **not** a proof of $\Theta(C_7)<\vartheta(C_7)$ and **not** an upper bound on $\alpha(C_7^{\boxtimes d})$. See §4 for the exact caveat.

## 1. Definitions

- Group: $G_d=\mathbb{Z}_7^d$, encoded by coordinates in $\{0,\ldots,6\}$.
- Forbidden difference set: $B_d=\{-1,0,1\}^d\setminus\{0\}\pmod 7$, $|B_d|=3^d-1$. A set $I\subseteq G_d$ is independent in $C_7^{\boxtimes d}$ iff $(I-I)\cap B_d=\varnothing$.
- Integer Behrend sphere: $S_r=\{x\in\{0,\ldots,6\}^d:\sum_i x_i^2=r\}$, $r\in\{0,\ldots,36d\}$. This is the standard integer sum-of-squares construction (sums are **not** reduced mod 7 before grouping; the points are then read in $\mathbb Z_7^d$).
- Modular variant (not standard Behrend): $S^{\mathrm{mod7}}_r=\{x\in\mathbb Z_7^d:\sum_i x_i^2\equiv r\pmod7\}$.
- Rankin-type two-moment refinement: intersect $S_r$ with a level set of $Q_1(x)=\sum_i x_i$ or $Q_3(x)=\sum_i x_i^3$. All moments are permutation-symmetric.
- Repairs tested: coordinate boxes $\{0,\ldots,m-1\}^d$ ($m=2,\ldots,7$); product independent boxes $D^d$ with $D$ one of the seven maximum independent 3-sets of $C_7$ (rotations of $\{0,2,4\}$), intersected with $S_r$; and extracting a $B_d$-difference-avoiding subset inside a sphere (exact MILP for small $d$; deterministic greedy + exact verification for larger $d$).

Everything is implemented in `script.py`; the exact captured stdout is `output.json`.

## 2. Exact obstruction results

### 2.1 Smallest failures (exact witness)

| construction | first failure | witness | forbidden difference |
|---|---:|---|---|
| integer Behrend $S_r$ | $d=2,r=1$ (radius 1) | $(0,1),(1,0)\in S_1$ | $(1,-1)\in B_2$ |
| integer Behrend (larger shell) | $d=2,r=5$ | $(1,2),(2,1)\in S_5$ | $(1,-1)\in B_2$ |
| modular quadratic shell | $d=1,r=2$ | $3,4\in\{x:x^2\equiv2\pmod7\}$ | $1\equiv4-3\in B_1$ |

At $d=1$ all integer spheres are independent (each has size at most 2 and the only 2-point spheres are $\{1,6\}$ and $\{2,5\}$, differences $5\equiv-2$ and $3$). For every $d\ge2$, $S_1=\{e_i\}_{i=1}^d$ has pairwise differences $e_i-e_j\in B_d$; hence $S_1$ is a $d$-clique, not an independent set. Every permutation-symmetric moment refinement (Rankin type) also keeps all $e_i$ in the same $r=1$ class because $Q_k(e_i)=1$ for every $k$ and coordinate sum $1$; so such refinements fail at $r=1$ for all $d\ge2$ as well.

### 2.2 Exhaustive forbidden-difference counts, integer shells $d=1..7$

| $d$ | nonempty shells | max shell $|S_r|$ (argmax $r$) | failing shells | first failing $r$ (size, pairs) | total forbidden unordered pairs | best entirely independent shell |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 1 (0) | 0 | – | 0 | 1 (r=36) |
| 2 | 27 | 4 (25) | 7 | 1 (2, 1) | 7 | 2 (r=52) |
| 3 | 67 | 15 (41) | 36 | 1 (3, 3) | 147 | 6 (r=56) |
| 4 | 111 | 60 (42) | 94 | 1 (4, 6) | 2,711 | 12 (r=92) |
| 5 | 147 | 340 (66) | 138 | 1 (5, 10) | 47,040 | 21 (r=125) |
| 6 | 183 | 1,896 (70) | 175 | 1 (6, 15) | 825,946 | 30 (r=164) |
| 7 | 219 | 11,655 (91) | 211 | 1 (7, 21) | 14,840,084 | 42 (r=200) |

At $d=7$ the largest shell has $11{,}655$ points (vs record $M=3{,}686$ and $\vartheta_7^7\approx 4{,}424$) but carries $211/219$ failing shells and $14.8$ million forbidden pairs in total. Per-difference-type counts (number $p$ of $+1$ entries, $n$ of $-1$, $z$ of $0$) are in `output.json` under `forbidden_pair_counts_by_difference_type`. The first shell $S_1$ at general $d$ has only the type $(p,n,z)=(1,1,d-2)$ with $d(d-1)$ ordered vectors and $\binom d2$ unordered pairs.

### 2.3 Written proof: largest Behrend shell is never independent for $d\ge8$

The sum of squares $\sum x_i^2$ takes at most $36d+1$ values on $\{0,\ldots,6\}^d$. By pigeonhole there exists $r$ with
$$|S_r|\ge \frac{7^d}{36d+1}.$$
The Lovász theta bound (closed Bucket 27 / standard) gives $\alpha(C_7^{\boxtimes d})\le\vartheta(C_7)^d$ with $\vartheta(C_7)=3.3176672073940954\ldots$. At $d=8$,
$7^8/(36\cdot8+1)=19947.4\ldots>\vartheta(C_7)^8=14677.85\ldots$, and the ratio of consecutive lower bounds is
$$\frac{(7/\vartheta)^{d+1}/(36(d+1)+1)}{(7/\vartheta)^d/(36d+1)}
=(7/\vartheta)\frac{36d+1}{36d+37}>1.8>1\quad(d\ge8).$$
Hence for every $d\ge8$, some integer shell has size $> \alpha(C_7^{\boxtimes d})$ and therefore cannot be independent. The same argument with the cube-packing bound $\alpha\le3.5^d$ (disjoint translates $I+\{0,1\}^d$, Bucket 19) gives the threshold $d\ge9$: $7^9/(36\cdot9+1)=124164.9\ldots>3.5^9=78815.6\ldots$, and the ratio grows because $7/3.5=2>1$. Asymptotically the pigeonhole shell density $1/(36d+1)$ is polynomial while every independent set has density at most $(3.5/7)^d=2^{-d}$, an exponential gap; the Behrend method is structurally misaligned with the $\ell_\infty$-unit forbidden difference set $B_d$, which is far stronger than 3-AP-freeness.

### 2.4 Repairs: sizes vs $\alpha$ / record $M$

All sets below were checked to be valid independent sets (zero forbidden differences).

| $d$ | record lower $M$ | $3^d$ | naive independent shell | box best independent shell | product-$D^d$ sphere layer | Rankin $(Q_2,Q_3)$ best independent class | exact best sphere MIS | greedy sphere extraction |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 10 | 9 | 2 | 2 | 2 | 2 | 3 | 3 |
| 3 | 33 | 27 | 6 | 6 | 6 | 6 | 9 | 9 |
| 4 | 108 | 81 | 12 | 13 | 13 | 12 | 31 | 31 |
| 5 | 367 | 243 | 21 | 30 | 35 | 30 | **90** | 86 |
| 6 | 1109 | 729 | 30 | 60 | 96 | 90 | – | 298 |
| 7 | 3686 | 2187 | 42 | 105 | 252 | 210 | – | 960 |

Notes:
- $d=5$ exact value `90` is the maximum over **all** 147 shells solved by 0-1 MILP (`exact_shell_mis_all.out`); the main `script.py` solves all shells exactly for $d=2,3,4$ only (values $3,9,31$) to stay under 60 s.
- Greedy extraction is a lower bound on the maximum independent subset of that shell (not certified maximum for $d\ge6$); it always yields a valid independent set and stays below $3^d$ and far below the record codes.
- Every tested repair stays strictly below both the trivial product independent-set size $3^d$ and the record $M$ for every $d\ge2$ (e.g. the exact best sphere MIS at $d=4$ is $31<81=3^4$, and at $d=5$ is $90<243=3^5$). No sphere-based repair reaches even the local-conditioning scale, let alone a $\Theta(C_7)$-scale lower bound.
- Modular quadratic shells are much worse (e.g. $d=7$, max shell $117{,}992$, all 7 shells failing, $128{,}590{,}357$ forbidden pairs).

## 3. Record codes: additive-combinatorics statistics

Record seeds used read-only and copied into the candidate `data/` directory:
- $d=3$: `research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt` ($M=33$)
- $d=4,5,6,7$: `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d{4,5,6,7}_{108,367,1109,3686}.txt` (from `exp111` chain; all four verified to have 0 forbidden-difference edges).

Exact validated-FFT statistics (`output.json` part B):

| $d$ | $M$ | $E_{\rm add}$ | $E_{\rm add}/(M^4/7^d)$ | ordered nontrivial 3-APs | $\rho_{3\rm AP}$ | $|I+I|$ | $|I-I|$ | max pair multiplicity |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 33 | 11,281 | 3.263 | 128 | 1.3333 | 191 | 191 | 33 |
| 4 | 108 | 249,980 | 4.412 | 664 | 1.3004 | 1,189 | 1,333 | 76 |
| 5 | 367 | 6,674,267 | 6.183 | 4,120 | 1.4122 | 7,921 | 8,805 | 256 |
| 6 | 1109 | 55,111,833 | 4.287 | 16,882 | 1.4601 | 80,436 | 96,753 | 674 |
| 7 | 3686 | 1,871,432,138 | 8.349 | 101,308 | 1.6673 | 515,465 | 641,981 | 2,150 |

- Additive energy $E_{\rm add}=\#\{(a,b,c,d)\in I^4:a+b=c+d\}$ was computed both from $r=1_I*1_I$ and from $g=1_I*\widetilde{1_I}$ with exact integer checks $\sum r=\sum g=M^2$, $r,g\ge0$ integers, $E_{\rm add}=\sum r^2=\sum g^2=(1/7^d)\sum_\chi|\widehat{1_I}(\chi)|^4$.
- 3-AP count: $T_{\rm ordered}=\sum_{y\in I}r(2y)-M$ (subtract the $M$ trivial $x=z=y$ triples), then unordered count $=T_{\rm ordered}/2$. The random baseline $E_{\rm random}=M(M-1)(M-2)/(7^d-2)$ is exact for a uniformly random $M$-subset; $\rho_{3\rm AP}=T_{\rm ordered}/E_{\rm random}$.
- **Bucket-12 distinction:** Bucket 12 is the $U^2/L^4$ Cauchy–Schwarz upper-bound operation on Fourier fourth moments. The numbers here are descriptive exact statistics at staged record codes, not a re-run of that relaxation. The candidate margin uses the cubic 3-point correlation count (3-AP triples), not the quartic energy bound.

## 4. Species-1 candidate (formal gate pass only; diagnostic)

Directory: `candidates/three_ap_surplus/` with `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json`, local copies of the four record seeds in `data/`.

- **Metric:** `rho_3AP_structure_surplus` $=T_{\rm ordered}(I_d)/E_{\rm random}$, higher is better, dimensionless. Computed from the full $7^d$ group convolution, not from $O(1)$ vertices.
- **Values at $d=4,5,6,7$:** $1.300423858879158$, $1.4121984117902737$, $1.4601108414578583$, $1.667310643252269$.
- **Baselines $(3/7)^d$:** $0.03373594$, $0.01445826$, $0.00619640$, $0.00265560$. Strict beats at $d=5,6,7$: yes.
- **Verifier result:** `gate_version: 2026-12-20-v5`, `passed: true`, `failed_checks: []`, evaluator runtime $\approx2.03$ s, exit 0.
- **Honest label:** this is a **diagnostic candidate for adversarial verification**, not a proof and not an upper bound on $\alpha(C_7^{\boxtimes d})$. Its meaning: the staged record codes have *excess* 3-AP structure relative to random and therefore are not Behrend-type 3-AP-free sets; any program hoping extremal independent sets are 3-AP-free is refuted at the record frontier. It does not by itself yield $\Theta(C_7)<\vartheta(C_7)$. If Pod 6 requires an actual upper-bound certificate, this candidate should be killed as a non-certifying statistic; it is kept only because the shared numeric Species-1 gate accepts it and the brief asks for an honest margin test.

## 5. Closed-bucket collision

Closest closed buckets: **11** (CLP/Tao slice-rank on $\mathbb F_7^d$; 3-AP-free style upper bounds), **12** (low-order $U^2/L^4$ additive energy), **18** (multi-mode Bohr structure), **19** ($2^d$-cube hole counting / cube packing), **21** (pure $g$-Parseval water-filling).

- **Bucket 19 already contains the decisive upper bound:** disjoint translates $I+\{0,1\}^d$ give $|I|\le3.5^d$; the stronger per-$d$ hole-counting bound is asymptotically dead. The Behrend shells have size $\sim7^d/(36d)\gg3.5^d$; the collision is exact and the sphere family is forced to contain forbidden pairs for all large $d$. Our small witnesses instantiate this closed obstacle; they are not a new asymptotic bound.
- **Bucket 11/12:** integer 3-AP-freeness (the sphere property) is strictly weaker than $B_d$-avoidance in $\mathbb Z_7^d$; the coordinatewise $\pm1$ differences $e_i-e_j$ are not excluded by 3-AP-freeness. The 3-AP count statistics are a diagnostic, not a revival of the closed slice-rank/energy upper-bound engines.
- **Prior art in repo:** `research/02_discovery_stages/stage13/seminar/pos1_e6_alpoge.md` (Axis 2, "Behrend Sphere-Shell Shifts & Glued Lattices") already noted that edges in $C_7^{\boxtimes d}$ are $L_\infty$ unit shifts $\{-1,0,1\}^d$, not 3-APs, and that syndrome sphere-shells fail; `docs/archive/DEAD_ENDS_REGISTRY.md` Stage 13 closures record naive Behrend $R_2$ and sphere-shell traps. Our work adds the direct exact sphere-vs-$B_d$ witnesses, exhaustive $d\le7$ counts, exact shell MIS bounds, and the written pigeonhole/$\vartheta^d$ proof that the largest integer shell is non-independent for every $d\ge8$.

## 6. Reproduction

From this directory:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error exact_shell_mis_all.py > exact_shell_mis_all.out
```
Gate from campaign root:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
  --manifest runs/round1/pod1_transplant/subteams/additive_combinatorics/agents/p1a-w3/candidates/three_ap_surplus/manifest.json \
  --json-out runs/round1/pod1_transplant/subteams/additive_combinatorics/agents/p1a-w3/candidates/three_ap_surplus/gate_result.json
```
No compiled binaries or `__pycache__` are present; all outputs are deterministic.


## 7. Exploratory captures (supporting only)

`explore.py`, `explore_codes.py`, `explore_repairs.py`, `explore_milp.py` and their captured `.out` files are the intermediate exploration scripts/outputs (sphere layers, record-code statistics, box/product/exact-small-shell repairs, Rankin-type two-moment shells). The authoritative reproducible deliverables are `script.py` -> `output.json`, `exact_shell_mis_all.py` -> `exact_shell_mis_all.out`, and the candidate files under `candidates/three_ap_surplus/`. No `__pycache__`, compiled binaries, or write outside this directory were left behind.
