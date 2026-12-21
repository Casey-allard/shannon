# qd-p3-w08 — Round 2: sharpened d=10 two-layer bounds and the missing-object problem

- **Agent:** `qd-p3-w08` (seat **d10**), Pod 3 (`pod3_d10_push`), Round 2.
- **Tree:** `tree-a7e8c2de89848c9d`; parent `qd-pod3`; root `lead`.
- **Write scope:** this directory only
  (`runs/round2/pod3_d10_push/agents/qd-p3-w08/`). Round-1 directory was read-only.
- **State:** verified best d10 **M=134,753** (canonical PS×PS Gao product, sibling
  `qd-p3-w02`); target **135,093**. No witness >134,753 was produced by this worker;
  no baseline beat.
- **Status:** exact arithmetic where stated; MILP/LP values explicitly labelled
  numerical where HiGHS float64 was used. All bounds are upper bounds.

## TL;DR

| Question | Answer | Label |
|---|---|---|
| (a) Can integer + parity + maximality-moment distance-distribution constraints tighten `α(C7^5) <= 401`? | **No**: an integer, antipodal-even, maximality-consistent distance distribution exists at **M=401** and satisfies every Delsarte/Fourier inequality exactly in `Q(2cos(2π/7))` | exact verification of relaxation feasibility; not a code |
| MILP feasibility at M=401? | plain/parity MILP timed out at 401; feasible at M=400,399,396,395,394,393,392,391,390 (parity MILP) and 400,368,367 (plain) | MILP feasibility = numerical; witnesses verified exactly |
| (b) Upper bound on number of outside private neighbours `P` of a 367-code (hence on `t`) | **P ≤ 8,574** for M=367 (and P ≤ 7,696 for M=401) via exact first/second moment identities + Delsarte LP for max second moment; per-direction theta LP gives weaker 54,209 | moment identities exact; LP values numerical |
| Does any bound reach `t≤20` (needed to kill binary Gao)? | **No**; the best bound is thousands; `t≤20` remains open | honest gap |
| (c) Ceilings for general two-layer nonuniform cross-independent fibres (inner bound A) | clique/fibre LP: `|V|A/ω = 525.21875·A` → **210,612** (A=401), **192,755** (A=367); with ambient theta cap **161,557** both. Nonuniform refinements of the Gao 7-block routing have size `≤ a12` (uniform profile formula) | exact rational LP bound (clique LP) / exact combinatorial bound |
| (d) Can any d10 two-layer block profile reach 135,093 under `α(C7^5)≤401` or `≤367`? | **Yes in principle**: profile-arithmetic ceilings are 200,801 (A=401) and 168,178 (A=367), both ≥135,093. No ceiling below 135,093 follows from either cap alone. Need additional structure (e.g. `t≤20`) | exact profile arithmetic |

No new witness; no corridor movement. `134,753` remains the best verified d10
value in the campaign (340 short of threshold).

---

## (a) Can α(C7^5) be tightened below 401?

Baseline (Round 1): `θ(C7)=3.3176672073940954...`, `θ(C7)^5=401.9426585010706...`,
so `α(C7^5) ≤ floor(θ^5) = 401` rigorously (`z7exact.py` from Round 1, copied here).

### Integer distance distribution (56 signed-permutation orbit types)

Let `N_t` be the total number of ordered pairs `(x,y) ∈ I²` with difference
`x−y` in signed-permutation orbit `t` (`t=(n0,n1,n2,n3)`). Valid linear
constraints:
- `N_t ∈ Z≥0`, `N_zero = M`, `N_t = 0` for edge types (`n2=n3=0, n1≥1`);
- `Σ_t N_t = M²`;
- `N_t ≤ M·|O_t|` (each `n_x ≤ M`);
- for every character orbit `s`:
  `Σ_t (N_t/|O_t|) T[s,t] ≥ 0` (exact orbit-sum matrix `T` in `Z[s]`,
  `s=2cos(2π/7)`), equivalent to summing `|hat 1_I(chi)|²` over an orbit;
- **antipodal parity:** `n_x = n_{−x}` and `x ≠ −x` for `x≠0` in `Z_7^5`
  (7 odd), hence `N_t` is **even** for every nonzero type `t`;
- **maximality second moment:** any maximum-size code `I` is maximal, so every
  outside cell has `c(q)=|N[q]∩I| ≥ 1`; with `N_out=7^5−M`, `S1=242M`,
  `S2_out=242M+Σ_{x≠y∈I}O(x−y)` (`O(z)=∏_i o(z_i)`, `o=(3,2,1,0)`),
  Cauchy gives `S2_out ≥ S1²/N_out`.

### Result: the relaxation still admits M=401 (exact certificate)

Script `alpha5_strengthen.py` builds the instance. The plain integer MILP
finds feasible integer `N_t` at M=400 (min Fourier residual 0.0152) and
M=368/367 (residuals 0.5376/0.1206); M=401 hit the time limit (40 s).
The parity MILP (`alpha5_parity_milp.py`, `N_t=2K_t`) finds feasible even
integer distance distributions at **M=400, 399, 396, 395, 394, 393, 392, 391,
390**; M=401, 398, 397 hit the resource limit (timeouts are NOT infeasibility).

Moreover, a heuristic local search found an **even integer distance
distribution at M=401**; `verify_m401_certificate.py` verifies it **exactly**
in `Q(s)` (all Fourier signs via rational interval arithmetic in `z7exact.py`):
- file `outputs/integer_even_distance_distribution_M401.json`;
- checks all true: sum=`160801=401²`, `N_zero=401`, edges 0, nonneg,
  `N_t≤401|O_t|`, zero even-parity violations, **0 negative exact Fourier
  values** (min float margin +0.1045), maximality second moment holds
  (`S2_out=624,582 > S1²/N_out=574,006.4`, ratio 1.088).

So the integer/parity/maximality-moment/Delsarte relaxation cannot improve on
401. A stronger bound below 401 needs higher-order (3-point/SDP/Lasserre)
constraints, not attempted here. **Certified bound remains 401.**

## (b) Rigorous upper bounds on private pairs t

Let `P = #{q∉I : |N[q]∩I| = 1}` be the number of outside private neighbours
of a code `I` (each is a Gao pair endpoint; selected pairs `t ≤ number of
centres with private neighbours ≤ P`).

### Second-moment bound

For `c(q)=|N[q]∩I|`, exact identities (`O` is the box overlap):
- `Σ_{q∉I} c(q) = M(3^5−1) = 242M = S1`;
- `Σ_{q∉I} c(q)² = 242M + Σ_{x≠y∈I} O(x−y) = 242M + U`,
  where `O(z)=∏_i o(z_i)`, `o(0)=3,o(1)=2,o(2)=1,o(3)=0`, and `O(z)≤81`
  for nonzero allowed difference types.
`U` is linear in the distance distribution; its maximum over Delsarte-feasible
distance distributions is an LP (`private_pair_bound.py`). Results (HiGHS,
numerical):

| M | `U_max` (LP) | `S2_out ≤ 242M+U_max` | P upper bound (moment LP) |
|---:|---:|---:|---:|
| **367** | 739,624.566 | 828,438.566 | **8,574** |
| 401 | 828,823.236 | 925,865.236 | 7,696 |

where the final step is: for integer `c(q)≥0`, `1_{c=1} ≤ (c−2)(c−3)/2`; the
sharp histogram LP with `Σh=N_out`, `Σc h=S1`, `Σc² h=S2_upper` maximises
`h_1` (same result with `c≤32`, where `α(P3^⊠5)=32` was checked by MILP in
`private_pair_bound.json`). With `S2_actual ≤ S2_upper`, `P ≤ 8,574`.

This is far from the `t≤20` needed to kill the binary Gao product. The moment
identities are exact; `U_max` and histogram LP are numerical (`HiGHS`). A
rational dual certificate for `U_max` was not produced, so the 8,574 bound is
labelled **numerical** (pending rationalization); the exact combinatorial
implication `P ≤ max_ones(N,S1,S2)` is exact.

### Per-direction theta (weaker)

For fixed direction `d ∈ B0\{0}`, centres `R_d={r∈I : r+d private}` are
independent in the Cayley graph with forbidden difference set
`F_d = B0 ∪ (d+B0) ∪ (−d+B0)` (minus 0). The Delsarte/theta LP reduced by the
automorphism group of `F_d` gives (numerical, HiGHS):

| support k of d | #directions | θ bound |
|---:|---:|---:|
| 1 | 10 | 255.62 |
| 2 | 40 | 255.62 |
| 3 | 80 | 226.64 |
| 4 | 80 | 210.56 |
| 5 | 32 | 201.63 |

Sum: `P ≤ 54,209` (numerical), weaker than the second-moment 8,574.
(`direction_theta_bound.py`, `outputs/direction_theta_bound.json`.)

**Blocker/private-pair structure:** For the d10 seed, sibling `w05` census:
maximal (no c=0), `c=1` cells = 134,705 seed + 4,893 outside private
neighbours on 4,863 centres; centres with 2 private neighbours: 28, with 3: 1,
all have private-set independence number 1 (no 1-deletion gain). For d5
M=367 seeds, private-neighbour counts are 7 (campaign seed) and 8 (canonical
PS code); these are instances, not universal bounds.

**Missing object (unchanged):** a d5 367-code with `t ≥ 21` compatible
private pairs (both layers) or `t1·t2 ≥ 404` asymmetrically, admitting
complementary independent transversals and a compatible auxiliary `X`.
No rigorous upper bound below 20 or `t1·t2 < 404` was found.

## (c) Ceilings for broader two-layer families (nonuniform cross-independent fibres)

### Model F — general two-layer nonuniform fibres

Code `C ⊂ Z7^5×Z7^5`; outer fibres `C_a={y:(a,y)∈C}`, weights `w_a=|C_a|`.
Necessary constraints:
- `w_a ≤ A := α(C7^5)` (each fibre independent inner);
- for any clique `Q` of the outer graph (`Q` a translate of `{0,1}^5`, size
  32), `Σ_{a∈Q} w_a ≤ A` (the union of the fibres over a clique is an
  independent set of the inner graph: within a fibre independent, across
  distinct outer-adjacent `a,a'` cross-independent);
- ambient code independent: `Σ_a w_a ≤ θ(C7)^10 = 161,557.9007...`.

The pure clique/fibre LP is exact by vertex transitivity:
`max Σ w_a = |V|·A/ω = (7^5/2^5)A = 525.21875 A` (uniform `w_a=A/32` attains
it). Hence:

| A | fibre-LP exact ceiling | with ambient theta cap | ≥135,093? |
|---:|---:|---:|---|
| 401 | `16807·401/32 = 210,612.71875` → floor 210,612 | **161,557** | yes |
| 367 | `16807·367/32 = 192,755.28125` → floor 192,755 | **161,557** | yes |

(`two_layer_ceilings.py`, `outputs/two_layer_ceilings.json`.) Ambient theta
is the dominating bound for arbitrary two-layer codes; the fibre LP itself is
weaker.

### Model G — nonuniform refinements of the Gao 7-block routing

The Gao binary product uses 7 full Cartesian blocks
(`B1×B2, R1×X2^0, P_H1×X2^H, P_V1×X2^V, X1^0×R2, X1^H×P2^V, X1^V×P2^H`),
each a product of two independent role sets; the 21 block pairs are
cross-independent (checked in prior `lq-p3-w07` and sibling `qd-p3-w02`).
Any **nonuniform** fibre family supported on these routing blocks is a
subfamily of the 7 full blocks, hence has size `≤Σ block sizes = a12 =
(a1−t1)(a2−t2)+t1 s2+s1 t2`. Nonuniform fibres cannot exceed the uniform
profile product.

### Model P — Gao profile arithmetic for d5+d5

Using derived profile inequalities (`a,s,o+t,h+t,v+t,o+h+t,o+v+t ≤ A`,
`t≤floor(A/2)`, `s=o+h+v`, `t≤a`), the maximum of
`(a1−t1)(a2−t2)+t1 s2+s1 t2` is attained at `a_i=s_i=A`, giving
`A² + tmax²`:

| A | tmax | profile ceiling | ≥135,093? |
|---:|---:|---:|---|
| 401 | 200 | **200,801** | yes |
| 367 | 183 | **168,178** | yes |

Conditional on `a=s=367`: `M = 367² + t1 t2 = 134,689 + t1 t2`. To beat/equal
threshold need `t1 t2 ≥ 404` (`367²+404 = 135,093` exactly). Symmetric caps:
`t≤20` → `135,089 < 135,093`; `t=21` → `135,130 ≥ 135,093`. If one layer is
the canonical PS gadget (`t=8`), the other needs `t ≥ 51` (`8·51=408`).

Known verified gadgets: w07 seed `(367,4,367,349,9,9)` (t=4); canonical PS
`(367,8,367,322,26,19)` (t=8). Best verified two-layer code **134,753**
(PS×PS = 367²+8², 340 short). `w07×w07` = 134,705; mixed = 134,721.

## (d) Verdict on reaching 135,093 in two-layer block profiles

- Under `α(C7^5) ≤ 401`: general nonuniform-fibre ceiling with ambient theta
  = **161,557** (fibre LP 210,612); Gao profile ceiling = **200,801**. Both
  exceed 135,093 → **not excluded**.
- Under `α(C7^5) ≤ 367`: general nonuniform-fibre ceiling = **161,557**
  (fibre LP 192,755); Gao profile ceiling = **168,178**. Both exceed 135,093
  → **not excluded**.
- Therefore **no exact ceiling below 135,093 follows from either `α(C7^5)`
  cap alone** (nor from profile arithmetic). Closing the gap requires extra
  structure: most concretely a rigorous private-pair bound `t≤20` (or
  `t1·t2≤403`), or constraints on block/fibre size rigidity not captured by
  the inequalities above. The known verified instances are all ≤134,753.

## Commands (pinned Python, CUDA hidden)

Run from this directory:

```text
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error alpha5_strengthen.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error alpha5_parity_milp.py 401 400 399 398 397 396 395 394 393 392 391 390
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error private_pair_bound.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error direction_theta_bound.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error two_layer_ceilings.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_m401_certificate.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_summary_r2.py
```

(The M=401 local search used to produce
`integer_even_distance_distribution_M401.json` was inline; its exact
verification is reproducible by `verify_m401_certificate.py`. The plain
`alpha5_strengthen.py` run uses a 40 s MILP time limit on M=401,400,368,367.)

## Artifacts

- `z7exact.py` — exact Q(2cos(2π/7)) arithmetic / sign tests / theta interval.
- `alpha5_strengthen.py` — d5 integer distance-distribution MILP (+ LP).
- `alpha5_parity_milp.py` — even (antipodal parity) integer distance MILP.
- `private_pair_bound.py` — second-moment + Delsarte LP private-neighbour bound.
- `direction_theta_bound.py` — per-direction theta LP bound.
- `two_layer_ceilings.py` — fibre-LP / nonuniform-Gao / profile ceilings.
- `verify_m401_certificate.py` — exact verification of M=401/M≤400 relaxation
  witnesses (not codes!).
- `build_summary_r2.py` — consolidated `outputs/bounds_summary_r2.json`.
- `outputs/` — all JSON results and captured stdout/stderr; `outputs/hashes.txt`
  has SHA-256 of scripts and outputs.
- `submission.json` — machine-readable Round-2 summary.

## Honest limitations

- No new witness >134,753; no baseline beat.
- (a) MILP timeouts at M=401/398/397 are not infeasibility proofs; the M=401
  even integer distance distribution is a relaxation witness, not a code.
- (b) Moment-`U_max` and per-direction theta bounds are numerical LP values
  (float HiGHS); the combinatorial moment reduction is exact. Best numerical
  private-neighbour bound is P≤8,574, nowhere near the needed t≤20.
- (c) Model F upper bound uses only inner `α(C7^5)≤A`, clique union
  independence, and ambient theta; Model G assumes the standard 7-block Gao
  routing; Model P uses the paper's profile definitions/derived inequalities.
- No git/installs/new agents; writes only under this Round-2 directory;
  no `__pycache__` or compiled binaries.
