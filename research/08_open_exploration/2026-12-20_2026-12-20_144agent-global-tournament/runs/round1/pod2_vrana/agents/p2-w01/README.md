# p2-w01 — `twisted_tensor`: non-standard tensor/algebraic composition rules on anti-blocking cones

| Field | Value |
| :--- | :--- |
| Agent | `p2-w01` |
| Pod / subteam | `pod2_vrana` / `twisted_tensor` |
| Assignment | Search non-standard composition rules on convex corners `C(G) ⊂ R_+^{V(G)}` attempting `C(G)⊗C(H) ⊆ C(G⊠H)` while breaking `E`-vs-`Ebar` symmetry; test Kronecker/Hadamard/symmetric/skew/exterior lifts, Z2-super and cocycle twists, non-bilinear means; check associativity/commutativity/tensor-closure on the 9 Species-2 gate graphs. |
| Overall status | **killed / refuted** — no viable symmetry-breaking rule found; two gate-passing objects are explicitly refuted as spectral points |
| Gate | shared `checks/verify_candidate.py` run on four candidate dirs (2 fail, 2 pass only as provisional/refuted objects) |
| Files written | only under this agent directory; no commits, no protected paths touched |

## 0. Verdict

No composition rule in the tested class produces a new spectral point with
`φ(C7) < vartheta(C7)`. The sweep gives seven exact structural kills and two
gate-passing-but-non-functorial objects:

* **Exterior/skew and Z2-graded (Koszul/super) sign lifts leave the positive orthant** on any full-support corner (exact witnesses below).
* **Positive cocycle twists are pure gauge**: `R_{>0}` is uniquely divisible, so every positive 2-cocycle is a coboundary; Aut-invariance (C4) forces the gauge constant on vertex-transitive graphs. Signed/phase cocycles are killed by positivity/realness.
* **Hadamard/diagonal lift** is non-surjective, has empty interior on `V×V`, and misses forced extreme points of the pinned perfect-graph simplex `C(Kbar_4)=Δ_4`.
* **Symmetric averaged lift** is not composable on triples and misses the pinned `Δ_4` extreme points (entropy at `δ_(0,1)` is 1 bit instead of 0).
* **Every non-bilinear homogeneous mean rule** (geometric mean `b^α c^{1-α}`, power mean, min-plus, max-plus, harmonic, and the non-homogeneous arithmetic sum even more strongly) violates validity already on `Kbar_2 ⊠ Kbar_2 = Kbar_4` (mass `2 > 1`, or `4 > 1` for arithmetic sum). For any spectral corner on `C7`, Gate 3 forces `c = 1/φ(C7) > 1/vartheta(C7) = 0.301417`, so the same rules give mass `> 3.014` on an explicit independent 10-set of `C7²`, contradicting validity.
* **Positive diagonal weights** `ω_(ij) b_i c_j`: the pinned simplex on `Kbar_n ⊠ Kbar_m = Kbar_nm` forces `max ω ≤ 1`; then the twisted corner is contained in the untwisted tensor corner, so `φ_twisted(G⊠H) ≥ φ(G)φ(H)` and submultiplicativity can only hold with equality (in the uniform-ray model this forces `ω ≡ 1`). Weights `> 1` can only survive on cliques; the resulting clique-weighted twist is non-associative and non-Aut-invariant.
* **Gate feasibility is not spectrality.** The nine scalar checks are satisfied by a non-functorial uniform-ray assignment (`P2-W01-BUDGETRAY`, refuted by C3/P3 with a `0.456106`-bit mismatch on `C5 ⊔ K1`) and by the non-associative clique twist (`P2-W01-DIAGTWIST`, refuted by associativity/C4). A gate pass here must be treated as provisional only.

## 1. Mandatory reads and prior-art / duplicate check

Read in full before any coding:

* `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/COMMON_BRIEF.md`
* `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (Buckets 1–28)
* `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/README.md`, `checks/verify_candidate.py`
* all files in `templates/` (`SUBMISSION_TEMPLATE.json`, `candidate_species1_manifest.json`, `candidate_species2_manifest.json`, `evaluator_species1_stub.py`, `evaluator_species2_stub.py`)
* `research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/README.md` and its `notes/literature.md` (Vrana P1–P4, killed candidates) and relevant `notes/theory_audit.md` §§ on convex corners
* read-only shared harness `runs/round1/pod2_vrana/shared/graphlib.py`

Also fetched the Vrana arXiv:1903.01857v1 TeX source to confirm the exact
definition of the corner tensor product: *"Their tensor product A⊗B is the
smallest convex corner on X×Y containing the tensor products a⊗b for all a∈A
and b∈B"* and the (C1)–(C4) axioms. No other pod's directory was read.

Prior-art searches were run with `rg` in `research/` for both the mechanism
phrases and the underlying primitives (list of queries is in the manifests'
`novelty.prior_art_queries` and includes):

`anti-blocking cone`, `antiblocking`, `convex corner`, `Kronecker cone`,
`tensor product of convex corners`, `geometric mean tensor`,
`power-mean composition`, `min-plus tensor`, `tropical tensor product`,
`exterior power/wedge theta`, `Z2 graded / super tensor product`,
`cocycle twist`, `coboundary tensor`, `twisted Kronecker`,
`diagonal weighted Kronecker`, `Hadamard strong product`.
`scripts/archive_search.py` is hard-wired to `/home/callard/shannon` and could
not create its state directory under the macOS path, so the FTS search was
performed with `rg` on `research/` (which is what the assignment requested).

Closest prior work found:

* **Curvature-asymmetry campaign (2026-12-20):** killed rank-inequality homotopy
  `C_a`, odd-hole+clique `φ_OH`, biclique-cover `φ_rect`, complement-reflection
  `F_t`, local saturation `C_loc`; no composition-rule search on arbitrary
  anti-blocking corners.
* **Cycle 8 `Thm B8.1`:** radial/geometric `TH`–`VP°` interpolations fail `C5²`;
  `⊗_min`-rigidity and complement-corner lock. Our kills are complementary:
  rule-level positivity, pinned-simplex, and homogeneous-mean obstructions.
* **Founding lab entropy notes:** convex-corner entropy / theta-corner
  reproduces `vartheta`; no twisted tensor rules.
* Buckets that are closest by *mechanism*: **Bucket 1** (nonnegative volume),
  **Bucket 3** (Hilbert/PSD/theta), **Bucket 6** (higher-degree tensor cones),
  **Bucket 14** (clique 3-tensor functor), **Bucket 24** (conic Bessel / scalar
  strong-product 3-tensor functors). None of the tested rules is a retry of those
  engines: they are non-bilinear / twisted / signed composition laws on convex
  corners, and the kills are exact axiom witnesses. **Duplicate-check verdict:
  no duplicate located.**

## 2. Framework and exact definitions

Let `C(G) ⊆ R_+^{V(G)}` be a convex corner (compact, convex, down-closed,
nonempty interior) with antiblocker `C(G)^*`. Vrana's axioms are:

* **(C1)** `C(K1)=[0,1]`;
* **(C2)** `C(G)⊗C(H) ⊆ C(G⊠H) ⊆ (C(G)^*⊗C(H)^*)^*`;
* **(C3)** `C(G⊔H)=C(G)⊕C(H)`;
* **(C4)** `φ:H̄→Ḡ` homomorphism ⇒ `φ^*(C(G))⊆C(H)`.

For a vertex-transitive graph the entropy is maximised at uniform, so the
functional is

```
φ(G) = 1 / max_{x∈C(G)} (∏_{v∈V(G)} x_v)^{1/|V(G)|}.
```

A rule `T: R_+^V × R_+^W → R_+^{V×W}` generates the product corner
`C_T(G⊠H)` as the smallest convex corner containing `{T(b,c): b∈C(G), c∈C(H)}`.

Two base-corner models are used:

* **Theta-budget uniform rays** (for structural kills): `C(C5)=conv(0,1/√5·1)`,
  `C(C7)=conv(0,1/vartheta(C7)·1)`, `C(Cbar7)=conv(0,1/vartheta(Cbar7)·1)`,
  `C(Kbar_m)=Δ_m` (pinned simplex).
* **Window rational rays** (for the two gate-passing objects):
  `C(C5)=conv(0,25/56·1)` (`φ=56/25=2.24`),
  `C(C7)=conv(0,10/33·1)` (`φ=33/10=3.30`),
  `C(Cbar7)=conv(0,100/213·1)` (`φ=213/100=2.13`).
  These yield `C7` margin `0.0176672074` and `Cbar7` margin `0.0200837358`,
  both far above the gate's `1e-9` rounding margin; the values are **not**
  rounding false positives.

Pinned perfect-graph simplex (exact consequence of C1–C4 / Vrana Prop. 5.11):
`C_f(Kbar_m)=Δ_m={b≥0: Σ_i b_i≤1}` for every spectral point `f`, because
`Kbar_m` is perfect and the fractional-clique-cover point has corner
`VP(K_m)=Δ_m`. Its entropy is the Shannon entropy `h(P)`.

## 3. Rule ledger (exact witnesses in `output.json → rule_checks`)

| Rule | Positive? | Bilinear? | Assoc.? | Comm.? | Pinned `Kbar_4`? | Verdict |
|---|---|---|---|---|---|---|
| Kronecker `b_i c_j` | yes | yes | yes | yes | yes | unique standard rule; no symmetry breaking |
| Diagonal/Hadamard `b_i c_i` on `i=i` | yes | yes | coassoc. map | yes | **no** | empty interior, `e_(0,1)` missing, `φ=∞` |
| Symmetric `(b⊗c+c⊗b)/2` | yes | yes | **no** (type) | yes | **no** | entropy at `δ_(0,1)` = 1 bit vs 0 |
| Exterior/skew `(b_i c_j-b_j c_i)/2` | **no** | yes | not a corner rule | no | — | entry `-3/100` on `C5×C5` |
| Z2 super sign `(-1)^{p_i q_j}` | **no** | yes | graded | graded | — | entry `-1/25` on `C5×C5` |
| positive cocycles | yes | yes | cocycle | if symmetric | gauge | pure gauge, no new point |
| cyclic phase `ζ^{ij}` | **no** | yes | cocycle | no | — | non-real; `Re(ζ^4)/49<0` |
| geometric mean `b_i^α c_j^{1-α}` | yes | **no** | **no** | only `α=1/2` | **no** | `Kbar_4` mass 2; `C7²` mass 3.014 |
| power mean `(αb^p+(1-α)c^p)^{1/p}` | yes | **no** | **no** | only `α=1/2` | **no** | same; non-assoc. `4,2,1` |
| min-plus `min(b_i,c_j)` | yes | **no** | yes | yes | **no** | `Kbar_4` mass 2 |
| max-plus `max(b_i,c_j)` | yes | **no** | yes | yes | **no** | `Kbar_4` mass 2 |
| harmonic `2b_i c_j/(b_i+c_j)` | yes | **no** | **no** | yes | **no** | `Kbar_4` mass 2 |
| arithmetic sum `b_i+c_j` | yes | **no** | yes | yes | **no** | `Kbar_4` mass 4; non-homog. |
| positive diagonal twist `ω_(ij)b_i c_j` | yes | yes | cocycle only | iff `ω` sym. | iff `max ω≤1` | `ω≤1` cannot beat submult.; clique weights pass gate but non-assoc./non-C4 |

Exact witnesses (all re-verified by `script.py`):

* exterior on `C5×C5`: `b=(3/10,3/10,1/5,1/10,1/10)`, `c=(1/10,3/10,3/10,1/5,1/10)` → entry `(1,0)=-3/100`.
* Z2 sign on `C5×C5`: parities `(0,1,0,1,0)`, uniform `b=c` → entry `(1,1)=-1/25`.
* geometric mean `α=1/2`: `b=c=(1/2,1/2)` on `Kbar_2` gives `T=(1/2,1/2,1/2,1/2)`, mass `2>1`; the explicit independent 10-set of `C7²` gives mass `10/vartheta(C7)=3.0141660917>1`; explicit independent 5-set of `C5²` gives `5/√5=√5=2.236>1`.
* associativity of geometric mean: scalars `(4,2,1)` → `2^(3/4)=1.68179` vs `2^(5/4)=2.37841`.
* power mean `p=2,α=1/2`, scalars `(4,2,1)` → `sqrt(11/2)=2.34521` vs `sqrt(37/4)=3.04138`.
* harmonic mean scalars `(4,2,1)` → `16/11=1.45455` vs `2`.
* diagonal twist with `ω>1`: pinned simplex mass `>1`; uniform-ray formula gives `φ_twisted=φ(G)φ(H)/geom(ω)`, so `ω≤1` nonconstant increases product values and fails submultiplicativity unless `ω≡1`.

Explicit independent sets used (verified exactly and MILP-certified `α`):

* `C5²` size 5: `(i ↦ 2i mod 5)`, flat `[0,7,14,16,23]`.
* `C7²` size 10: flat `[0,2,11,14,16,25,29,34,38,47]`.
* `C7 × Cbar7` size 7: diagonal `[(i,i)]`, flat `[0,8,16,24,32,40,48]`.

## 4. Structural lemmas (see `output.json → structural_lemmas`)

* **L1 pinned perfect corners** — `C(Kbar_m)=Δ_m`, `h(P)` entropy.
* **L2 signed lifts leave `R_+`** — witnesses above.
* **L3 positive cocycles are gauge** — `H²(G,R_{>0})=0`; Aut-invariance forces constant gauge.
* **L4 homogeneous-mean validity kill** — `c>1/vartheta(C7)=0.3014166` from Gate 3 vs `c≤0.1` from validity on `C7²`.
* **L5 diagonal-twist dichotomy** — `max ω≤1`; `ω≤1` gives `φ_twisted≥φ(G)φ(H)`; uniform-ray model forces `ω≡1`; `ω>1` only on cliques can pass the finite gate. MILP-certified max weighted independent sums: `C5² 5.015`, `C7² 10.8`, `C7×Cbar7 7.028` (theoretical `α−1+ρ`). Valid with window radii: masses `0.999481824`, `0.991735537`, `0.999857732`.
* **L6 uniform-ray non-functoriality** — constant ray entropy cannot satisfy C3/P3. On `C5⊔K1` at `p=5/6`: `h(5/6)+(5/6)log2(56/25)=1.6196047` bits vs ray entropy `log2(56/25)=1.1634987` bits; mismatch `0.4561059663` bits.
* **L7 gate feasibility ≠ spectrality** — `P2-W01-BUDGETRAY` passes the nine scalar checks but is refuted by L6.

## 5. Candidates, exact nine values, and shared-gate results

All four candidate directories contain `manifest.json`, self-contained
`evaluate.py`, exact captured `output.json`, and `gate_result.json` produced by
`checks/verify_candidate.py`.

| Candidate | `Kbar_2,3,4` | `C5` | `C7` | `Cbar7` | `C5_sq` | `C7_sq` | `C7_x_Cbar7` | Gate |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `P2-W01-GEOMEAN` | 2,3,4 | 2.2360679775 | 3.3176672074 | 2.1099162642 | 2.2360679775 | 3.3176672074 | 2.6457513111 | **FAIL** (`gate3.C7_below_vartheta`, `gate3.Cbar7_above_vartheta`) |
| `P2-W01-MIXDIAG` | 2,3,4 | 2.2360679775 | 3.3176672074 | 2.1099162642 | 9.7265494741 | 21.7046189968 | 13.8033521045 | **FAIL** (all 3 Gate-1 submult. + both Gate-3 strict) |
| `P2-W01-DIAGTWIST` | 2,3,4 | 2.24 | 3.30 | 2.13 | 5.0056614092 | 10.3798077052 | 7.0052719350 | **PASS** (provisional; refuted: non-assoc., non-C4) |
| `P2-W01-BUDGETRAY` | 2,3,4 | 2.24 | 3.30 | 2.13 | 5.0176 | 10.89 | 7.029 | **PASS** (control; refuted: C3/P3, C4) |

Details:

* **`P2-W01-GEOMEAN`** — geometric-mean `α=1/2` lift `T(b,c)=√(b_i c_j)` on
  theta-budget rays. Gate-1 submultiplicativity passes (`C5_sq=√5≤5`,
  `C7_sq=vartheta≤vartheta²`, cross `√7≤7`), Gate 2 passes with equality,
  duality `=7`; **only** Gate 3 strictness fails at margin `0.0` for both `C7`
  and `Cbar7`. Independently killed by validity on `Kbar_4` (mass 2) and `C7²`
  (mass 3.014). Exact stdout in `candidates/P2-W01-GEOMEAN/output.json`.
* **`P2-W01-MIXDIAG`** — `T_λ=λ(b⊗c)+(1-λ)diag(b,c)`, `λ=1/2`. Products are
  inflated by `2^{(n-1)/n}`: `C5_sq=5·2^{24/25}=9.72655>5`,
  `C7_sq=vartheta²·2^{48/49}=21.70462>11.00692`,
  cross `=7·2^{48/49}=13.80335>7`. Fails all submultiplicativity plus Gate 3
  strictness; also misses pinned `Δ_4` on `Kbar_4` (entropy at `δ_(0,1)` = 1 bit).
* **`P2-W01-DIAGTWIST`** — positive clique-weighted diagonal twist, window
  rational rays, cliques `Q(C5)={0,1}`, `Q(C7)={0,1}`, `Q(Cbar7)={0,2,4}`,
  weights `ρ=203/200, 9/5, 257/250`. Shared gate: **exit 0, passed true**,
  `C7` margin `0.0176672074`, `Cbar7` margin `0.0200837358`, product `7.029`,
  Gate-1 margins positive (`0.0119386`, `0.5101923`, `0.0237281`). **Not a
  spectral point**: (i) associativity fails at `C7³` coordinate `(0,0,2)` with
  the multiplicative clique-selector extension — left grouping has factor
  `ρ=9/5`, right grouping factor `1`; (ii) the generated corner on `C7²` is
  `conv(0, c7² ω)` and is not invariant under the diagonal rotation
  `(i,j)↦(i+1,j+1)` of `Aut(C7²)` (support `{0,1}²` maps to `{1,2}²`), violating
  C4. The symmetrized corner would use the arithmetic mean weight
  `(4ρ+45)/49=1.065306` instead of the geometric mean `ρ^{4/49}=1.049143`,
  changing the value to `10.2224`; the twisted rule itself is non-associative.
* **`P2-W01-BUDGETRAY`** — standard Kronecker on the same window rational rays.
  Shared gate: **exit 0, passed true**, all checks. Gate-feasibility control
  only: it passes because it is a uniform-ray assignment, which cannot satisfy
  C3/P3 (mismatch `0.456106` bits on `C5⊔K1`, L6). It is **not** a spectral point.

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Exterior/skew and Z2 sign lifts leave `R_+` | proved (exact arithmetic) | `-3/100`, `-1/25` witnesses in `script.py`/`output.json` |
| Positive cocycles are gauge; phase/sign killed | proved (written) + exact witness | `H²(G,R_{>0})=0`; `Re(ζ^4)/49<0` |
| Diagonal/Hadamard and symmetric lifts fail pinned `Kbar_4` | proved (exact arithmetic) | missing `e_(0,1)`; entropy mismatch 1 bit |
| Homogeneous mean rules fail validity on `C7²` under Gate 3 | proved (written) + exact witness | `c>0.30142`, mass `>3.014` on 10-set |
| Diagonal twist: `maxω≤1`; `ω≤1` cannot improve submult. | proved (written) + exact | pinned simplex; corner inclusion; uniform-ray formula |
| Clique-weighted twist passes gate but fails associativity/C4 | computer-assisted (exact arithmetic) + shared gate | `candidates/P2-W01-DIAGTWIST/*`; `ρ` exponent witness; rotation support witness |
| Uniform-ray gate control is non-functorial | proved (written) + exact numeric | `candidates/P2-W01-BUDGETRAY/*`; P3 mismatch `0.4561059663` bits |
| No viable symmetry-breaking rule in this sweep | killed/refuted (negative campaign result) | all entries above; corridor unchanged |

## 7. Reproduction

From the campaign root
`research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament`:

```bash
AG=runs/round1/pod2_vrana/agents/p2-w01
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error "$AG/script.py" > "$AG/output.json"
for c in P2-W01-GEOMEAN P2-W01-MIXDIAG P2-W01-DIAGTWIST P2-W01-BUDGETRAY; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error "$AG/candidates/$c/evaluate.py" > "$AG/candidates/$c/output.json"
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
    --manifest "$AG/candidates/$c/manifest.json" --json-out "$AG/candidates/$c/gate_result.json" >/dev/null
done
```

`script.py` runtime ≈ 2.6 s, deterministic, self-contained (numpy + scipy MILP
oracles only); no `__pycache__` created (run with `-B` and
`PYTHONDONTWRITEBYTECODE=1`). The shared gate ran each evaluator in
0.05–0.15 s.

Files: `script.py`, `output.json`, `README.md`, `submission.json`, and
`candidates/P2-W01-{GEOMEAN,MIXDIAG,DIAGTWIST,BUDGETRAY}/`.

## 8. Blockers / notes for integration

* No blockers to the assigned search; the negative result is complete.
* `scripts/archive_search.py` is hard-wired to `/home/callard/shannon` in this
  checkout (fails creating `.agents/state`); prior-art search used `rg` as
  instructed.
* `P2-W01-DIAGTWIST` and `P2-W01-BUDGETRAY` satisfy the current shared gate
  (`STRICT_MARGIN=1e-9`, margins `~0.0177`/`~0.0201`) but are **not** spectral
  points. If the lead wants only provisional survivors, these should be
  recorded as gate-passing refuted objects, not promoted candidates.

## 9. Gate v5 update (final, `2026-12-20-v5`)

The shared verifier was updated to `GATE_VERSION 2026-12-20-v5`. Species-2
evaluators must now emit **14 keys**: the original nine plus `P3`, `C4`, `P6`
(validity `>= 2, 2, 3`) and `C9`, `Pet` (validity `>= 4, 4`), and the gate adds
`gate0.known_lower_bound.*` checks for `C5_sq >= 5`, `C7 >= 3.258840066218353`,
`C7_sq >= 10`, `C7_x_Cbar7 >= 7`, and the five new graphs.

All four `evaluate.py` files were updated, their `output.json` refreshed, and
every `gate_result.json` regenerated with the v5 verifier. The five extra values
are computed from the same corner functional:

* `P3=2`, `C4=2`, `P6=3` — perfect graphs; every spectral point's corner is
  pinned, so the uniform-ray extension takes the pinned values `alpha=2,2,3`
  (the simplex/theta corner at `1/alpha` gives the same `phi`).
* `C9 = vartheta(C9) = 9 cos(pi/9)/(1+cos(pi/9)) = 4.360089581434065` — the
  theta-budget odd-cycle ray (`alpha(C9)=4`).
* `Pet = 4 = theta(Pet) = alpha(Pet)` — Petersen graph theta ray
  (`10*2/(3+2)=4`, Hoffman equality for this edge-transitive graph).

Updated v5 gate results:

| Candidate | Gate version | Passed | Failed checks |
|---|---|---:|---|
| `P2-W01-GEOMEAN` | `2026-12-20-v5` | **False** | `gate0.known_lower_bound.C5_sq`, `gate0.known_lower_bound.C7_sq`, `gate0.known_lower_bound.C7_x_Cbar7`, `gate3.C7_below_vartheta`, `gate3.Cbar7_above_vartheta` |
| `P2-W01-MIXDIAG` | `2026-12-20-v5` | **False** | `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq`, `gate1.submultiplicative.C7_x_Cbar7`, `gate3.C7_below_vartheta`, `gate3.Cbar7_above_vartheta` |
| `P2-W01-DIAGTWIST` | `2026-12-20-v5` | **True** | none (provisional; still refuted structurally) |
| `P2-W01-BUDGETRAY` | `2026-12-20-v5` | **True** | none (control; still refuted by C3/P3 axiom) |

Notes:

* `GEOMEAN` now additionally fails the new Gate-0 lower bounds because its
  product values are *too small* (`C5_sq=2.236<5`, `C7_sq=3.3177<10`,
  `C7_x_Cbar7=2.6458<7`); it is not an upper bound on the known independence
  numbers. `MIXDIAG`'s failed set is unchanged.
* `DIAGTWIST` and `BUDGETRAY` **do pass** the new numeric checks on the graph
  `P3` (`phi(P3)=2`) and `C4` (`phi(C4)=2`), because their extension to perfect
  graphs is the pinned value `alpha`. Clarify terminology: the **gate key
  `P3` is the path graph on 3 vertices**, whereas the **Vrana axiom (P3)** is
  disjoint-union additivity. `BUDGETRAY` is refuted by the Vrana axiom
  (P3)/C3 (mismatch `0.4561059663` bits on `C5⊔K1`), not by the gate key `P3`.
  `DIAGTWIST` remains refuted by non-associativity and C4/Aut-invariance of the
  generated `C7²` corner; its gate-key `C4` value is the pinned `alpha(C4)=2`.
* Overall verdict is unchanged: `status=killed`, `is_candidate=false`;
  `submission.json` carries the v5 gate results in `gate_v5_results`.
