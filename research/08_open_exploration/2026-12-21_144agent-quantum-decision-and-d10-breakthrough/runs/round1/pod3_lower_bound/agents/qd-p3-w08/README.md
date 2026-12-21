# qd-p3-w08 — Delsarte / Hoffman / LP upper bounds and Gao-profile ceilings for d=10

- **Agent:** `qd-p3-w08` (seat **d10**, seat 8/12 of Pod 3 lower-bound assault)
- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
- **Tree / task references:** tree `tree-a7e8c2de89848c9d`; parent `qd-pod3`; root `lead`.
  (No shared task id was supplied to this worker; report any missing id to parent.)
- **Write scope:** this directory only. No git, no installs, no agents spawned,
  no writes outside `agents/qd-p3-w08/`.
- **Status:** `computer-assisted (exact arithmetic)` for the theta/Hoffman/Gao-profile
  statements; `numerical` for the float LP solves (their integer values coincide with
  the rigorously proved theta floors to ~1e-8 or better). All upper bounds are
  labelled as upper bounds; **no new witness > 134753 and no baseline beat** were found
  by this worker.

## TL;DR

| quantity at d=10 | value | how certified |
|---|---:|---|
| certified baseline threshold | **135,093** | exact big-int comparison (prior, unchanged) |
| verified seed in this campaign | 134,705 | materialized (prior w07), 388 short |
| best verified two-layer Gao code (canonical PS×PS) | **134,753** | sibling `qd-p3-w02` materialized; 340 short |
| exact Lovász theta upper bound `floor(theta(C7)^10)` | **161,557** | rigorous rational interval root isolation, `z7exact.py` |
| Delsarte LP optimum (286 orbit types, HiGHS) | 161,557.90072288044 | float LP = `theta(C7)^10` to 3e-8; floor 161,557 |
| Schrijver `theta'` LP (adds `f_t >= 0`) | 161,557.900722912 | no improvement |
| corrected exact Hoffman ratio bound | **59,585,908** | rigorous rational interval; `hoffman_exact.py` |
| clique-coclique (`omega=2^10`) bound | 275,854 | exact integer `floor(7^10/2^10)` |
| gap `theta_floor - threshold` | **26,464** (19.59%) | exact |
| Gao two-layer d=5+d=5: best known gadget profile M | **134,753** | exact profile arithmetic on two verified gadgets |
| Gao two-layer d=5+d=5: certified profile-arithmetic ceiling with `alpha(C7^5)<=401` | 200,801 | exact profile arithmetic |
| Gao two-layer d=5+d=5: ceiling conditional on `alpha(C7^5)<=367` | 168,178 | exact profile arithmetic |
| Gao threshold requirement (under `a=s=367`) | `t1*t2 >= 404`; symmetric `t<=20` gives 135,089 < 135,093, `t=21` gives 135,130 | exact integers |

**Bottom line.** The full association-scheme Delsarte LP for `C7^⊠10` gives
exactly the Lovász-theta value `theta(C7)^10 ≈ 161,557.9007`, i.e. the integer
ceiling **161,557** (the same as `w04`'s published `theta^10` ceiling), which is
**26,464 above** the d10 baseline threshold and does not obstruct a d10 record.
Hoffman and clique bounds are far weaker. The Schrijver nonnegativity variant
does not improve the LP. The Gao two-layer profile formula can only beat 135,093
if a d=5 base gadget has `a=s=367` and the two selected private-pair counts
satisfy `t1*t2 >= 404` (e.g. `t≥21` for both layers); profile arithmetic plus the
certified `alpha(C7^5) <= 401` cannot rule this out (`t` is bounded only by
`floor(A/2)`), and even conditional on `alpha(C7^5)<=367` the arithmetic ceiling
is 168,178. All verified d=5 gadgets are far below the required private-pair
count (`t=4` for the campaign seed gadget, `t=8` for the canonical PS/Gao
gadget), giving the best actual two-layer value **134,753 = 367^2 + 8^2**.

## 1. Exact algebraic setting (`z7exact.py`)

`K = Q(s)` with `s = 2 cos(2π/7)`, minimal polynomial `s^3+s^2-2s-1=0`.
Elements are triples of Fractions `(a,b,c)` = `a + b s + c s^2` with exact
multiplication (used for the orbit-sum matrix) and rigorous sign tests via
rational interval bisection for `s` (200 bits). `theta(C7)` is the root in
`(3,4)` of `x^3+7x^2-49x+49` (bisection 260 bits), giving a rigorous rational
interval `[THETA_LO, THETA_HI]`; `theta^d` is bounded by interval power.

Computed table (`outputs/theta_powers_stdout.txt`, `bounds_summary.json`):

| d | floor(theta^d) = certified integer upper bound on alpha(C7^⊠d) | float theta^d |
|---:|---:|---:|
| 1 | 3 | 3.3176672073940954 |
| 2 | 11 | 11.006915699018135 |
| 3 | 36 | 36.51728326918373 |
| 4 | 121 | 121.1521932052919 |
| 5 | 401 | 401.94265850107064 |
| 6 | 1333 | 1333.5119773618055 |
| 7 | 4424 | 4424.1489579605195 |
| 8 | 14677 | 14677.853918452374 |
| 9 | 48696 | 48696.23462017037 |
| **10** | **161557** | **161557.9007229083** |
| 11 | 535995 | 535995.3493238237 |
| 12 | 1778254 | 1778254.1937673928 |

At d=10: `theta_floor - 135093 = 26,464`, and theta^10 is 19.590% above the
threshold; `theta_floor - 134705 = 26,852`.

## 2. Corrected exact Hoffman / spectral bounds (`hoffman_exact.py`)

Strong-product adjacency is `A(C7^⊠d) = ⊗_i (A(C7)+I) - I`, so eigenvalues are
`prod_i (1 + 2 cos(2π k_i/7)) - 1`. The single-coordinate factors in `Q(s)` are
`3`, `1+s`, `s^2-1`, `2-s-s^2`. Hence

- `lambda_max = 3^d - 1`,
- `lambda_min = (2-s-s^2) * 3^(d-1) - 1`  (one coordinate at `k=±3`, all others `k=0`),

and the Hoffman ratio bound is
`alpha <= 7^d * (-lambda_min) / (lambda_max - lambda_min)`
`= 7^d * (1 - (2-s-s^2) 3^(d-1)) / (3^d - (2-s-s^2) 3^(d-1))`.
An exact rational interval enclosure gives the integer floors:

| d | Hoffman floor bound | clique-coclique floor(7^d/2^d) | theta floor |
|---:|---:|---:|---:|
| 1 | 3 | 3 | 3 |
| 2 | 14 | 12 | 11 |
| 3 | 82 | 42 | 36 |
| 4 | 529 | 150 | 121 |
| 5 | 3599 | 525 | 401 |
| 6 | 24942 | 1838 | 1333 |
| 7 | 174005 | 6433 | 4424 |
| 8 | 1216655 | 22518 | 14677 |
| 9 | 8513351 | 78815 | 48696 |
| **10** | **59585908** | **275854** | **161557** |
| 11 | 417083741 | 965491 | 535995 |
| 12 | 2919545091 | 3379220 | 1778254 |

**Correction to prior art.** Prior worker `lq-p2-w06` used
`lambda_min(C7^⊠d) = (-2 cos(pi/7))^d`, which is not an eigenvalue of the strong
product and gave the wrong d=5 Hoffman value 1223. The correct d=5 value is
`3599.654256288148` (floor 3599), matching `w04`; d=10 is 59,585,908. All
spectral (Hoffman) bounds here are far weaker than the theta/LP bound and do
not constrain the 135,093 problem.

## 3. Delsarte / Fourier-multiplier LP (`delsarte_lp.py`)

Graph `Cay(Z7^d, B)`, `B = {-1,0,1}^d \ {0}`. By signed-coordinate-permutation
symmetry, functions depend only on the `C(d+3,3)` orbit types
`t=(n0,n1,n2,n3)` (counts of `|x_i| in {0,1,2,3}`); at d=10 there are **286**
types. The exact orbit-sum matrix `T` (entries in `Z[s]`, saved in
`outputs/orbit_sum_T_d10.json`) is built by the polynomial identity

`T[s,t] = [prod_i (sum_{b=0..3} w_{a_i,b} y_b)]_{y^t}`,
`w_{a,0}=1`, `w_{a,b}=2cos(2π a b/7)` for `b>=1`,

where `a_i` are the absolute coordinate classes of a representative character
`chi_s`. It satisfies `hat f(chi_s) = sum_t T[s,t] f_t`. The primal LP is

```
maximize   sum_t |O_t| f_t
s.t.       f_zero = 1,
           f_t = 0 for edge types (n2=n3=0, n1>=1),
           (T f)_s >= 0 for every type s.
```

Feasibility for an independent set `I`: `f_t = average over orbit t of
n_x/|I|`, `n_x = |{(p,q) in I^2 : p-q=x}|`, objective `|I|`. HiGHS solves the
LP (`linprog(method="highs")`). Results (`outputs/delsarte_lp_d*.json`,
`delsarte_lp_all.json`):

| d | #types | LP optimum (float) | floor | Schrijver variant (f>=0) | theta(C7)^d | LP − theta |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4 | 3.3176672073940954 | 3 | 3.3176672073940954 | 3.3176672073940954 | 0 |
| 2 | 10 | 11.00691569901814 | 11 | 11.00691569901814 | 11.006915699018135 | 5e-15 |
| 3 | 20 | 36.51728326918372 | 36 | 36.51728326918372 | 36.51728326918373 | ~1e-14 |
| 4 | 35 | 121.15219320529181 | 121 | 121.15219320529195 | 121.1521932052919 | ~1e-13 |
| 5 | 56 | 401.9426585010708 | 401 | 401.9426585010697 | 401.94265850107064 | 2e-13 |
| 6 | 84 | 1333.511977361799 | 1333 | 1333.5119773618094 | 1333.5119773618055 | ~6e-12 |
| 7 | 120 | 4424.148957960511 | 4424 | 4424.148957960515 | 4424.1489579605195 | ~8e-12 |
| 8 | 165 | 14677.853918451548 | 14677 | 14677.85391845249 | 14677.853918452374 | ~8e-10 |
| 9 | 220 | 48696.23462017295 | 48696 | 48696.23462017252 | 48696.23462017037 | 3e-9 |
| **10** | **286** | **161557.90072288044** | **161557** | **161557.900722912** | **161557.9007229083** | **−2.8e-8** |

So the association-scheme Delsarte LP reproduces `theta(C7)^d` (the LP and the
SDP Lovász theta, and its Schrijver `theta'` nonnegative variant, agree
numerically at d=10 to <1e-7); it **cannot improve on `floor(theta^10)=161557`**.
This is consistent with `w04`'s independent d=5 Delsarte value 401.9426585 and
d=10 theta ceiling 161557. The exact certified d=10 integer bound is 161,557
from the theta interval; the LP value is labelled numerical.

**Number-theoretic / antipodal remarks.** The LP already uses full evenness
(`x <-> -x`, from signed coordinate flips) and all Galois-conjugate eigenvalue
orbits (the matrix entries lie in `Z[s]`). For a true code, `n_x` are
nonnegative integers and `M*hat f(chi) = |sum_{p in I} zeta^{chi·p}|^2` is a
totally nonnegative algebraic integer in `Q(zeta_7)^+`, but these are
nonlinear/integrality constraints; adding the linear nonnegativity (`f_t>=0`)
is the Schrijver variant and gives the same optimum. The simple integer
strengthening `M <= floor(theta^10) = 161557` is the best certified bound from
this LP family, still 26,464 above the threshold.

## 4. Coset-partitioned / periodic blowups

For any subgroup `H <= Z7^10` with `H ∩ B = {0}`, a union of `H`-cosets that is
independent in the quotient lifts to an independent set in `C7^⊠10` of the
same total size. Hence:
- ambient ceiling: any `H`-periodic code has total size `<= floor(theta^10) = 161,557`;
- divisibility: its size is a multiple of `|H|=7^k`.
Checking multiples in `[135093, 161557]` (`bounds_summary.json`):
`k=1..5` each admit at least one multiple (e.g. `k=5`: only `9*7^5=151,263`;
`k=4`: `57*2401=136,857`; ...), while **`k>=6` has none** (`2*7^6=235,298 >
161,557`, `7^6=117,649 < 135,093`). Thus any coset-partitioned blowup with
subgroup order `>= 7^6` cannot beat the baseline; for `k<=5` the theta ceiling
drops to at most 161,553 (k=1) ... 151,263 (k=5), still above 135,093. No
stronger quotient-specific theta bound below threshold was found (a general
quotient graph `Cay(G/H, pi(B))` has `7^(10-k)` vertices; its eigenvalues are
not the product formula because `B -> G/H` may collide when `H∩B={0}` but
`(B-B)∩H != {0}`). For reference, `w04`'s d=5 line-quotient Hoffman ceilings
are in `w04/delsarte_bounds.json`.

## 5. Gao two-layer / outer-tree profile ceilings (`gao_ceiling.py`)

### 5.1 Exact profile arithmetic verified on the real gadgets

`gao_profile` from Tandon Lemma 1 (as verified in prior `lq-p3-w07` and sibling
`qd-p3-w02`):

```
a12=(a1-t1)(a2-t2)+t1 s2+s1 t2;  t12=t1 o2+o1 t2;  s12=s1 s2;
o12=o1 o2+(h1+v1)(h2+v2); h12=h1 o2+o1 v2; v12=v1 o2+o1 h2.
```

Verified d=5 gadget profiles (loaded from prior/sibling verified JSONs):
- campaign seed gadget `lq-p3-w07`: `(367, 4, 367, 349, 9, 9)` -> `w07×w07` M=134,705;
- canonical PS/Gao gadget (`qd-p3-w02`): `(367, 8, 367, 322, 26, 19)` -> `PS×PS` M=**134,753**.

All ordered pairs reproduce w02's numbers (`outputs/gao_ceiling.json`):
`PS×PS` 134,753 (best known); `PS×w07` 134,721; `w07×w07` 134,705.
**Best known two-layer Gao-profile M at d=10 is 134,753 = 367²+8², 340 short
of 135,093.** (This value was materialized and exact-verified by sibling
`qd-p3-w02`; this worker did not materialize any new witness.)

### 5.2 Definition-level numeric constraints

From the paper definitions the following unions are independent sets in
`C7^⊠d`, so each is `<= alpha(C7^⊠d)`: `a=|I|`, `s=|X|`, `o+t=|X0∪P^H|`,
`h+t=|XH∪P^V|`, `v+t=|XV∪P^H|`, `o+h+t=|(X0∪XH)∪P^V|`,
`o+v+t=|(X0∪XV)∪P^H|`; also `s=o+h+v`, `t<=a`. Using a certified upper bound
`A >= alpha(C7^⊠d)` these imply `t <= floor(A/2)` and the profile maxima
`a=A`, `s=A` are simultaneously feasible in profile arithmetic for every
`t <= floor(A/2)`.

For two d=5 layers, objective `(a1-t1)(a2-t2)+t1 s2+s1 t2` is monotone in each
`a_i,s_i`, so with `a_i=s_i=A` the ceiling is `A^2 + t1 t2`. Therefore:

- with the certified `A = floor(theta^5) = 401`: `t <= 200`, ceiling
  `401^2 + 200^2 = 200,801 > 135,093`;
- conditional on no d=5 baseline beat (`a,s <= 367`, since any d=5 code of size
  >=368 would itself beat the baseline): ceiling `367^2 + 183^2 = 168,178 >
  135,093`.

**Profile arithmetic plus the paper definitions alone therefore does NOT
establish a ceiling below 135,093**: it only forces the threshold condition
`367^2 + t1 t2 >= 135,093`, i.e. **`t1*t2 >= 404`** (and `a1=s1=a2=s2=367`).
Symmetric cap table: `t<=20` gives max `367^2+400=135,089 < 135,093`, while
`t=21` gives `367^2+441=135,130 >= 135,093`. If one layer has `t=8` (the
canonical PS gadget), the other needs `t >= 51` (`8*51=408>=404`).
So a beating two-layer Gao gadget would require **a d=5 independent set of
size 367 with at least 21 selected private pairs admitting independent
complementary transversals and a compatible auxiliary `X`** (or `t1*t2>=404`
asymmetrically) — a qualitatively new d5 base gadget, not merely a new 367-code.

### 5.3 Known-gadget caps and other outer tree shapes

Observed private-neighbour counts (exact censuses, not universal upper bounds):
d1 code of size 3: 2; d2 M10: 4; d3 M33: 4; d4 M108: 6; d5 seed: 7, canonical
PS: 8; d6 M1118: 219; d7 M3686: 1261; d8 M12143: 2194. With record sizes
`rec(d) = 3,10,33,108,367,1120,3686,12143,39636,134705` for d=1..10 and these
caps on `t`, the two-layer split ceilings are:

| split | pure record product | certified-A ceiling | record-size + observed-priv-cap ceiling |
|---|---:|---:|---:|
| 1+9 | 118,908 | 170,436 | undetermined (no d9 priv cap) |
| 2+8 | 121,430 | 198,137 | 130,206 (< threshold) |
| 3+7 | 121,638 | 199,080 | 126,682 (< threshold) |
| 4+6 | 120,960 | 201,253 | 122,274 (< threshold) |
| **5+5** | **134,689** | **200,801** | **134,753 (< threshold, best known)** |

All splits have certified-A ceilings above threshold; the `[2,8],[3,7],[4,6]`
splits are below threshold under the heuristic record-size+observed-priv-caps
universe (not a theorem because `rec(d)` and private counts are not proved
upper bounds). Outer trees of total dimension 10 (41 dimension partitions with
>=2 leaves) were bounded with the recursive caps
`a12 <= A1 A2 + T1 T2`, `t12 <= T1 A2 + A1 T2` (using `o,s <= a`). Because the
`t` caps at composed nodes are very loose, only 8 of 41 partitions are
provably below threshold in that loose recursion; the rest (including all
partitions using many d=1 leaves) are not excluded by this arithmetic. Within
*verified* gadgets, only d=5 gadgets exist in this campaign, so the only
verified d=10 candidates are the d10 seed (134,705) and two-layer d5+d5
compositions (max 134,753); every multi-leaf tree would need newly extracted
gadgets in other dimensions. Heterogeneous Theorem-1 updates have the same
`a12` formula, so they do not raise the two-layer M.

## 6. Structural feasibility around the seed's "+388"

Cross-checked exact facts from sibling `qd-p3-w05` (blocker-count structure of
the d10 M=134,705 Gao seed, reproduced in its `blocker_hist_out.json`): the
seed is maximal (no blocker-count-0 cell); blocker count `c=1` cells are
139,598 = 134,705 seed cells + 4,893 outside private neighbours on 4,863
centres (4,834 centres with 1, 28 with 2, 1 with 3; every multi-private centre
has private-set independence number 1, so no single-deletion gain). This worker
did not find any spectral/Hoffman/LP bound on the cavity subgraphs that changes
the global theta ceiling; the global bounds above dominate. Any independent set
of size >=135,093 must differ from the seed in at least 388 net additions, and
the Delsarte LP permits this in principle (ceiling 161,557).

## 7. Honest blockers / missing objects

1. **No witness >134,753 from this seat.** Best verified d10 values remain
   134,705 (seed) and 134,753 (canonical PS×PS, sibling w02). No baseline beat.
2. **Delsarte/LP/theta cannot close d=10:** all variants give floor 161,557,
   26,464 above the threshold. Improving the bound below 135,093 requires a
   mechanism outside the association-scheme LP (e.g. higher-order SDP /
   Lasserre / flag-type inequalities, not this seat).
3. **Gao two-layer ceiling is not provably below threshold from profile
   arithmetic alone.** To exclude >135,093 one needs an upper bound on the
   number of private pairs (or a proof no d=5 367-code has `t1*t2>=404`
   compatible with Gao transversals/auxiliary X). Without that, the profile
   ceiling is 168,178 (conditional on `alpha(C7^5)<=367`) or 200,801 (certified
   `alpha(C7^5)<=401`). Concrete missing object for a Gao win: a d=5 367-code
   with `t>=21` private pairs admitting two complementary independent
   transversals and an independent auxiliary `X` with the Gao partition
   (`s=367` ideally), or asymmetric `t1*t2>=404`.
4. All record-size caps outside d=5 are empirical, not theorems.

## 8. Commands (pinned Python, CUDA hidden)

Run from this directory:

```text
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error z7exact.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error hoffman_exact.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error delsarte_lp.py 1 2 3 4 5 6 7 8 9
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error delsarte_lp.py 10
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gao_ceiling.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_summary.py
```

Captured outputs: `outputs/*_stdout.txt`, `outputs/*_stderr.txt`,
`outputs/hashes.txt`. The d=10 LP took ~130 s (dominated by building the exact
286×286 orbit-sum matrix); all other steps take seconds.

## 9. Artifacts

- `z7exact.py` — exact `Q(2cos(2π/7))` arithmetic, rational sign tests, theta
  root isolation and powers.
- `hoffman_exact.py` — corrected exact strong-product Hoffman + clique bounds
  for d=1..12 (`outputs/hoffman_and_cheap_bounds.json`).
- `delsarte_lp.py` — Delsarte/Fourier LP for general d (exact orbit-sum matrix,
  HiGHS solve, Schrijver variant) (`outputs/delsarte_lp_d*.json`,
  `outputs/orbit_sum_T_d10.json`).
- `gao_ceiling.py` — Gao profile product verification, two-layer/split/tree
  ceilings, threshold tables (`outputs/gao_ceiling.json`).
- `build_summary.py` — consolidated `outputs/bounds_summary.json`.
- `outputs/hashes.txt` — SHA-256 of scripts and outputs.
- `submission.json` — machine-readable summary for the pod lead.

Status: `computer-assisted (exact arithmetic)` + `numerical LP`; all bounds
labelled upper bounds; no corridor movement claimed by this worker.
