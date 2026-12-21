# p2-w05 — PO-1 refutation (gadget_composition)

**Verdict: REFUTED (proof-level).** For the frozen Round-1 object
`P2-W04-CLOSEDWALK-FCC`,
\[
C(C_7)\otimes C(C_7)\;\not\subseteq\;C(C_7\boxtimes C_7).
\]
Hence Vrana tensor closure (axiom C2) fails on the single pair `G=H=C7`, and the
corner cannot define a spectral point below \(\vartheta(C_7)\) regardless of its
14-key scalar gate values. This is an explicit verified counterexample, not a
finite-gate numerical hint.

## Files

- `script.py` — self-contained deterministic reproduction (~9 s). Recomputes the
  exact certificate, the `C(G)` vertices for `C5,C7,Cbar7,P6,C9,Pet`, and the
  closure scan on 12 base strong-product pairs; writes JSON to stdout.
- `output.json` — captured output of `script.py`.
- `exact_counterexample.py` — standalone short exact-rational certificate check
  (requires only `fractions`/`itertools`).
- `explore_*.py`, `closure_scan.py`, `inspect_*.py`, `ms_exact.py`,
  `audit_checks.py` — exploratory provenance scripts (the authoritative run is
  `script.py`).

## 1. Exact rational counterexample on C7 × C7

For `C7`, `c4=19`, `c5=51`, so
\[
w(C_7)=19^3\cdot 51^{-2.23}=\frac{19^3}{51^{223/100}}.
\]
Exact integer arithmetic verifies
\[
w(C_7)>\frac{427}{400}
\quad\Longleftrightarrow\quad
(19^3\cdot 400)^{100} > 427^{100}\cdot 51^{223},
\]
which is `True`.

Take the rational vectors
\[
b=c=\left(\frac{27}{200},\frac{73}{100},\frac{73}{100},
\frac{27}{200},\frac{27}{200},\frac{27}{200},\frac{27}{200}\right).
\]

**Membership `b ∈ STAB(C7)°`.** The seven maximal independent sets of `C7` have
`b`-sums `1` (six of them) and `81/200` (the set `{0,3,5}`); every independent set
is a subset of one of these, so all `b(I) ≤ 1`.

**Membership `b ∈ D_w QSTAB(C7)°`.** Put edge coefficients
\[
\mu=(27/400,\;53/80,\;27/400,\;27/400,\;27/400,\;27/400,\;27/400)
\]
on the seven cycle edges `(i,i+1)`. Then at every vertex `v`,
\[
\sum_{e\ni v}\mu_e = b_v
\]
(verified exactly; e.g. `v=1: 27/400+53/80=73/100`), and
\[
\sum_e \mu_e = \frac{427}{400} < w(C_7).
\]
Therefore `y=b/w = Σ_e (μ_e/w) 1_e` with total clique weight
`Σ μ_e/w < 1`, so `y ∈ downconv{1_edges} = QSTAB(C7)°`. This proves
`b ∈ D_w QSTAB(C7)°`, and together with the STAB° membership, `b ∈ C(C7)`.
The same vector is `c ∈ C(C7)`.

**Violation in `C7 ⊠ C7`.** The 10 pairs
\[
I=\{(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,1),(4,5),(5,3),(6,5)\}
\]
form an independent set in `C7 ⊠ C7` (checked exactly: no two pairs are
strong-product adjacent). Its `(b⊗c)` weight is
\[
\sum_{(u,v)\in I} b_u c_v
=5\alpha^2+4\alpha\beta+\beta^2
=\frac{40729}{40000}=1.018225>1,
\qquad \alpha=\frac{27}{200},\ \beta=\frac{73}{100}.
\]
Thus `b⊗c ∉ STAB(C7⊠C7)°`, so `b⊗c ∉ C(C7⊠C7)`.

## 2. Closure scan on the six base graphs

`C(G)` was enumerated as a polytope via its H-representation: `b≥0`,
`b(I)≤1` for maximal independent sets `I`, and `b·q/w ≤1` for every extreme
point `q` of `QSTAB(G)`. For each pair `(G,H)`, maximal independent sets of
`G⊠H` were enumerated and the bilinear weight `b^T M_I c` was maximized over
all `(vertex b, vertex c)` pairs (a bilinear maximum over polytopes is attained
at vertices). Maximum weights before the Round-2 redirect:

| Pair | product n | # maximal indep. sets | max weight | strict violation? |
|---|---:|---:|---:|---|
| C5 × C5 | 25 | 535 | 0.959956 | no |
| C5 × C7 | 35 | 4865 | 0.979773 | no |
| C5 × Cbar7 | 35 | 1015 | 0.950081 | no |
| C5 × P6 | 30 | 2195 | 0.979773 | no |
| C5 × C9 | 45 | 50220 | 0.979773 | no |
| C5 × Pet | 50 | 39325 | 0.923136 | no |
| C7 × Cbar7 | 49 | 11921 | 0.969695 | no |
| C7 × P6 | 42 | 25529 | 1.0 + 4.4e-16 | boundary only (no) |
| **C7 × C7** | **49** | **83181** | **1.018240169987** | **YES** |
| Cbar7 × Cbar7 | 49 | 1715 | 0.940308 | no |
| Cbar7 × P6 | 42 | 5327 | 0.969695 | no |
| P6 × P6 | 36 | 8197 | 1.0 + 4.4e-16 | boundary only (no) |

Smallest pair found: `C7 × C7` (product order 49) is the unique strict violation
among all scanned pairs; every scanned pair with product order `<49` is below 1
(strictly below 1 except the exact boundary equalities on `P6×P6` and `C7×P6`).
No claim of global minimality over all finite graphs is made; the redirect
stopped the search.

## 3. Propagation to Vrana axioms

- **Tensor closure C2 fails:** `b⊗c ∈ C(C7)⊗C(C7)` but `b⊗c ∉ C(C7⊠C7)`.
  Equivalently the anti-blocking corner family `G↦C(G)` is not tensor-closed.
- Therefore the induced entropy functional
  `F_C(G,P)=min_{b∈C(G)} Σ_v P_v log_2(1/b_v)` cannot be a spectral point;
  Vrana's correspondence requires `C(G)⊗C(H)⊆C(G⊠H)` for all `G,H`.
- **Scalar gate blindness:** the uniform-radius functional
  `φ(G)=1/max_{b∈C(G)} min_v b_v` still satisfies
  `φ(C7⊠C7)=φ(C7)^2` numerically (Round-1 gate passed all 14 keys), because the
  closure failure is at the non-uniform boundary witness `b=c`, not at the
  uniform optimal vector. This is why finite scalar gate multiplicativity was a
  false positive for closure.
- The v7 co-homomorphism failures of `P2-W04-CLOSEDWALK-FCC` are separately
  reproduced in `runs/round2/refutation_audit/contrib/p2-w05/`.

## 4. Status

`proved (written proof)` / `computer-assisted (exact arithmetic)` for the
counterexample (all inequalities rational/integer-exact); PO-1 is **refuted and
killed**. No Θ(C7) bound moved.
