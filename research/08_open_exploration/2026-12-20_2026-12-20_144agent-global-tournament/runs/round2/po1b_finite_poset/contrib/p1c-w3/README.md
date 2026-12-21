# Round-2 PO-1b / p1c-w3 — Product & Kronecker side of POD1C-FINITE-POSET-ANSATZ

**Task:** Round-2 ORD-3, PO-1b (product/Kronecker side). Round-1 artifacts are frozen.
**Directory:** `runs/round2/po1b_finite_poset/contrib/p1c-w3/`
**Artifacts:** `script.py` (self-contained), `output.json`, `output.txt`, `README.md`,
`submission.json`, plus provenance `pair_search_lib.py`, `alpha_cbar7_cube.py`,
`alpha_cbar7_cube.json`, `alpha_cbar7_cube.log`.
**Reproduce:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`
(14.4 s, exit 0, stderr empty, no `__pycache__`).

## Object tested

`c = 0.30685`, `x = 1/c = 3.258921297050676`, `y = 7c = 2.14795` (`xy = 7`).
`C(C7) = conv_down(TH(C̄7) ∪ {c·1₇})`,
`C(C̄7) = TH(C7) ∩ {b ≥ 0 : Σ b ≤ 1/c}`, `C(C5) = TH(C̄5)`,
`C(P6)=TH(P̄6)`, `C(C9)=TH(C̄9)`, `C(Pet)=TH(Petbar)`.
Necessary product validity: for all `G,H`, `b∈C(G)`, `b'∈C(H)` and every independent set
`I` of `G⊠H`, `Σ_{(i,j)∈I} b_i b'_j ≤ 1` (equivalently `C(G)⊗C(H) ⊆ STAB(G⊠H)°`).

## Result: NO product-validity violation found; product side is not the refutation

### Proved (written proof in `script.py` → `lemmas`)

**Theta-product lemma.** For all graphs `G,H`,
`TH(Ḡ) ⊗ TH(H̄) ⊆ TH(\overline{G⊠H}) ⊆ STAB(G⊠H)°`.
Proof: `b_i=|⟨u_i,c⟩|²` from an orthonormal representation `u` of `Ḡ`,
`b'_j=|⟨v_j,d⟩|²` from `v` of `H̄`. For distinct pairs adjacent in
`\overline{G⊠H}` (i.e. non-adjacent in `G⊠H`), at least one coordinate is a
non-edge-and-distinct in `G` or `H`, so `u_i⊥u_{i'}` or `v_j⊥v_{j'}`; hence
`u_i⊗v_j` is an orthonormal representation of `\overline{G⊠H}` with handle `c⊗d`
and values `b_i b'_j`. ∎

**Reduction.** Every body except the `C(C7)` apex term is a subset of a theta body of
a complement: `C(C̄7)⊆TH(C7)=TH(\overline{C̄7})`, `C(C5)=TH(C̄5)`,
`C(P6)=TH(P̄6)`, `C(C9)=TH(C̄9)`, `C(Pet)=TH(Petbar)`. Hence products of any two
factors from `{C̄7,C5,P6,C9,Pet}` are valid by the lemma. The apex×apex term on
`C7×C7` is `c²·1₄₉`; the maximum independent set of `C7²` is `α(C7²)=10`, so
`c²·10 = 0.9415692250 < 1`. Therefore **only apex × C(H) needs checking**.

### Numerical screens (feasible lower bounds on the suprema; no value > 1)

Apex-specific alternating MWIS/SDP (`apex_screen`):

| H | max `m·b` over screened `I,b` | `c·max` | verdict |
|---|---:|---:|---|
| C5 | 3.196557663 | 0.9808637188 | ≤1 (matches map 3.196558 pinch) |
| C̄7 | 3.258921297 | **1.0000000002** | **exactly tight at 1** (diagonal, sum cut) |
| C7 | 3.083872385 | 0.9462862414 | ≤1 |
| P6 | 3.000000044 | 0.9205500134 | ≤1 |
| C9 | 3.046519689 | 0.9348245666 | ≤1 |
| Pet | 3.223716665 | 0.9891974586 | ≤1 |

For `H=C̄7` the supremum is exactly `1`: take `I={(v,v)}` (size 7) and
`b=(1/(7c))·1 ∈ TH(C7)` (sum `1/c`, uniform radius of `TH(C7)` is
`ϑ(C7)/7=0.473952 > 1/(7c)=0.465560`); then `c Σ_v b_v = 1`.
So the ansatz sits exactly on the validity boundary at `C7⊠C̄7` — any larger `c`
would violate product validity there.

Alternating bilinear search over all 11 base pairs with `|V(G⊠H)|≤49`
(`pair_search`; `C5×Pet=50`, `P6×C9=54`, `C7×Pet=70`, etc. excluded by the
≤49 bound, but apex×Pet was covered separately above): all best values are
`1.0000000` up to solver tolerance `5e-8` (e.g. `P6×P6 1.000000016`,
`C7×C7 1.000000047`, `C7×C̄7 1.000000001`, `C̄7×C̄7 1.000000006`). No
violation above `1+1e-5`; the `~1+1e-8` values are CLARABEL/MILP tolerance.

### C7^⊗n validity (uniform apex tensor `c^n·1` over independent sets)

Exact arithmetic checks (`C7_tensor_power_uniform_checks`), all `<1`:

| record | `α` | `c^n α` | margin |
|---|---:|---:|---:|
| d=1 | 3 | 0.9205500000 | 0.07945 |
| d=2 | 10 | 0.9415692250 | 0.05843 |
| d=3 | 33 | 0.9534377051 | 0.04656 |
| d=4 | 108 | 0.9574768139 | 0.04252 |
| d=5 | 367 | **0.9983819078** | 0.001618 |
| d=6 | 1109 | 0.9257384705 | 0.07426 |
| d=7 | 3670 | 0.9400456792 | 0.05995 |
| d=7 | 3686 | 0.9441439710 | 0.05586 |
| d=700 audited root 3.2588407547 | — | `(c·root)^700 = 0.982848` | 0.01715 |

(The d=7 row with `3686` and the d=700 entry are in `output.json`; tightest is
the d=5 record `367` at `0.9983819078`.)

### C̄7^3 and sum-cut tensors

* `C(C̄7) ⊆ TH(C7)=TH(\overline{C̄7})`; by the theta-product lemma any tensor
  product of `C̄7` body elements is already in `TH(\overline{C̄7^3}) ⊆ validity`.
  So the sum cut causes **no** pure-`C̄7` product-validity issue.
* `α(C̄7^3)` MILP (HiGHS, 343 vertices/21266 edges, 120 s time limit):
  incumbent independent set **8** (verified in script), dual bound **9**;
  hence `8 ≤ α(C̄7^3) ≤ 9`. Uniform tensor `(1/(7c))^3·1` has weight
  `≤ 9/(7c)^3 = 0.9081759702 < 1` (and `8/(7c)^3=0.8072675` at incumbent).

## What remains unproved / not refuted

* No global definition of `C(G)` for all finite graphs.
* No proof of `C(G)⊗C(H) ⊆ C(G⊠H)` into the actual product bodies (we only
  address the necessary validity inclusion `⊆STAB(G⊠H)°`); product *bodies* on
  `C7²`, `C7⊠C̄7`, `C5²` were not constructed as global rules.
* No proof of apex×theta(`C7^{n-1}`) pinches for `n≥3`, nor of arbitrary products
  beyond the finite poset. Numerically all screened apex pinches are ≤1 and
  `C7⊠C̄7` is exactly tight at 1.
* Therefore **the finite ansatz is not refuted on the product/Kronecker side by
  this track**; it is also not globalized. (Co-homomorphism side is p1c-w1's
  track.)

## Falsifier

Any `G,H ∈ {C7,C̄7,C5,P6,C9,Pet}` (or products/tensor powers), `b∈C(G)`,
`b'∈C(H)`, independent set `I` of `G⊠H` with `Σ_I b_i b'_j > 1` refutes the
product-validity screen; none was found. A global `Axiom (V1)-(V4)` family
extending these bodies would globalize the candidate; that is still open.
`script.py` recomputes all tables above; `alpha_cbar7_cube.py` recomputes the
MILP record.
