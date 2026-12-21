# Phase 2 / W4 — asymmetric corners beyond TH: exact Kbar2 obstructions

**Worker:** `c7-pod-s/c7-s-w4` (task-61, tree-6be26c8968d658d3)
**Date:** 2026-12-21
**Read-only inputs:** `PHASE1_SYNTHESIS.md`, `runs/phase0/...`, `runs/phase1/...`
**Write scope:** `runs/phase2/pod_s_spectral/w4_asymmetric_corners/` only.

## 0. Bottom line

I tested asymmetric convex-corner mechanisms beyond `C_theta(G)=TH(Gbar)`. No new
C1–C4 admissible corner with a strict sub-theta C7 value was found. The main exact
results are:

1. **Kbar2 forcing theorem.** For every convex-corner functor satisfying C1 and C3,
   `C(Kbar_m) = simplex {x>=0 : sum x <= 1}` for every `m`, hence `f(Kbar_m)=m`.
   Kbar2 is the minimal exact witness killing wrong-side/asymmetric operations:
   `VP(G)`, `TH(G)`, the antiblocker `C_theta(G)*`, and the enlargement family below
   all violate C3/validity already on Kbar2.
2. **Exact asymmetric enlargement family `C_lambda(G)=conv(TH(Gbar) ∪ lambda VP(G))`.**
   For vertex-transitive `G`,
   `max geo C_lambda(G)=max(1/theta(G), lambda alpha(G)/n)` and
   `f_lambda(G)=1/max(...)`.
   It is C5-tight for all `lambda<=1` (value `sqrt5`) and gives `f_lambda(C7)<theta`
   for `lambda>7/(3 theta(C7))=0.703306...`. But:
   - C3 fails already on `Kbar2` for every `lambda>1/2`: `(lambda,lambda)` is in
     `C_lambda(Kbar2)` (sum `2 lambda>1`) and outside the forced simplex.
   - `f_lambda(Kbar2)=1/lambda<2=alpha(Kbar2)` for `lambda>1/2` (validity failure).
   - `f_lambda(C7)f_lambda(C7bar)<7=alpha(C7⊠C7bar)` for every `lambda>7/(3 theta)`,
     i.e. exactly whenever `f_lambda(C7)<theta`; this is a W32.3/product violation.
   - `C_lambda(C7^n)` also over-kills `alpha(C7^n)` at powers: e.g. `lambda=1/2`
     gives `f(C7²)=49/(0.5*10)=9.8<10=alpha(C7²)`.
   Hence **no `lambda` simultaneously keeps Kbar2/C3, C5 tightness, and a
   spectral-consistent C7 drop**. The binding conflict is an exact rational interval:
   `C7<theta` needs `lambda>0.703306...`, while Kbar2 validity/C3 needs
   `lambda<=0.5`.
3. **Tensor-root sets (idea a).** For
   `D_k^A(G)={x:x^{⊗k}∈C_theta(G^k)}` and
   `D_k^B(G)={x:x^{⊗k}∈TH(Gbar^{⊠k})}`:
   - both are down-closed and satisfy C1; for A, C2-left is proved; for B, C4 is
     proved; convexity and the remaining axioms are open (details in §4);
   - for every vertex-transitive `G`, every point of either set has
     `geo≤1/theta(G)`, and the uniform point attains equality, so the sup of geo over
     the set is `1/theta(G)`; if convexity holds the corner value is exactly
     `theta(G)` for every `k` (C5=`sqrt5`, C7=`theta`, G27=`9`, C7 ladder `theta^n`);
     never below theta;
   - `D_2^A(C5)` is nevertheless **strictly larger than TH(C5)** as a set:
     explicit numeric witness `x=(0.8,0.4,0,0,0.4)` is outside TH(C5) (CLARABEL and SCS
     infeasible) while `x⊗x∈C_theta(C5²)=TH(overline{C5²})` (both solvers optimal).
     If convexity and the remaining axioms held this would be a new spectral point
     (still with value theta on C7, not a sub-theta point).
4. **Audit of claim (d).** The set-level claim "any convex corner on C5 with
   `max geo=1/sqrt5` must equal `TH(C5)`" is **false**: `conv(TH(C5) ∪ {x})` with the
   above witness `x` is strictly larger and has the same max geo `1/sqrt5` (CLARABEL
   and SCS; optimum attained at `t≈0`, value `0.447213595`). The claim for the full
   class of **C1–C4 corner functors** is open; Kbar2 forcing is proved and kills all
   naive wrong-side/asymmetric operations tested. `P6`/other posets are not needed
   for these kills: Kbar2 already suffices.

## 1. Definitions and standard corner facts

A convex corner on a finite set `X` is a compact convex down-closed `A⊂R_+^X` with
nonempty interior; `A*` is its antiblocker. The entropy is
`H_A(P)=min_{a∈A} -Σ P_x log a_x`, and for a vertex-transitive `G` with uniform `U`:

```
log f(G) = H_{C(G)}(U) = -log max_{a∈C(G)} geo(a),  geo(a)=(∏_v a_v)^{1/n},
max geo C_theta(G)=1/theta(G)  (since C_theta(G)=TH(Gbar), θ(G)θ(Gbar)=n on VT graphs),
max geo VP(G)=alpha(G)/n.
```

Corner axioms (Vrana Thm 5.10), reproduced from phase-0 w2:

- C1 `C(K1)=[0,1]`;
- C2 `C(G)⊗C(H) ⊂ C(G⊠H) ⊂ (C(G)*⊗C(H)*)*`;
- C3 `C(G⊔H)=C(G)⊕C(H)` (direct sum = conv of the two embedded corners);
- C4 if `φ:Hbar→Gbar` is a homomorphism then `φ*(C(G))⊂C(H)`.

For `Kbar_m=K1⊔...⊔K1`, C1+C3 immediately give
`C(Kbar_m)=[0,1]^{⊕m}=simplex {x>=0:Σx<=1}`.

## 2. Exact Kbar2 obstructions and wrong-side operations

All of the following fail already on `Kbar2` (2 vertices, no edge), an exact rational
witness (no numerics needed):

| operation | C(Kbar2) | max geo / value | failure |
|---|---|---|---|
| `C_theta(G)=TH(Gbar)` (baseline) | `TH(Kbar2)=TH(K2)=simplex Σx<=1` | `1/2`, `f=2` | OK |
| `VP(G)` (wrong side) | square `[0,1]^2` (contains `(1,1)`) | `1`, `f=1` | `f<alpha=2`; C3 fail `(1,1)∉simplex` |
| `TH(G)` (wrong side) | `TH(Kbar2)=[0,1]^2` | `1`, `f=1` | C3 fail; `f(C7)=theta(C7bar)=2.1099<3` |
| `C_theta(G)*` (antiblocker) | `(simplex)*=[0,1]^2` | `1`, `f=1` | C3 fail; `f(C7)=7/theta=2.1099<3` |
| `C_lambda`, `lambda>1/2` | `conv(simplex ∪ lambda[0,1]^2)` | contains `(lambda,lambda)`, sum `2lambda>1` | C3 fail; `f=1/lambda<2` |

`Kbar2` is the smallest nontrivial graph and already forces C3; this explains why
"enlarge by `/lambda VP(G)`" and wrong-side/polar operations cannot be repaired by
small tweaks.

## 3. Asymmetric enlargement `C_lambda`

**Definition.** For `0<lambda<=1`,
`C_lambda(G) = down-closed convex hull of TH(Gbar) ∪ lambda·VP(G)` on `V(G)`.

**Vertex-transitive values [Proved].**
By invariance and concavity of `log geo`, the maximum is at the uniform point; the
uniform slices of `TH(Gbar)` and `lambda VP(G)` reach `1/theta(G)` and
`lambda alpha(G)/n` respectively. Hence

```
f_lambda(G) = 1 / max(1/theta(G), lambda*alpha(G)/n).
```

Exact calibration:

| G | n | alpha | theta | 1/theta | alpha/n | threshold in lambda |
|---|---:|---:|---:|---:|---:|---|
| C5 | 5 | 2 | sqrt5 | 0.4472136 | 0.4 | `lambda<=sqrt5/2=1.118` -> value sqrt5 (tight for all lambda<=1) |
| C7 | 7 | 3 | 3.3176672 | 0.3014166 | 0.4285714 | `lambda>7/(3theta)=0.703306` -> f=7/(3lambda)<theta; valid iff lambda<=7/9=0.777778 |
| C7bar | 7 | 2 | 2.1099163 | 0.4739573 | 0.2857143 | unchanged value 2.1099163 for lambda<=1 |
| Kbar2 | 2 | 2 | 2 | 0.5 | 1 | valid/C3 iff lambda<=1/2; f=1/lambda for lambda>1/2 |
| G27 | 27 | 6 | 9 | 0.1111111 | 0.2222222 | valid iff lambda<=3/4; f=9/(2lambda)<=7 iff lambda>=9/14 |

**Exact incompatibility [Proved].**

- `f_lambda(C7)<theta` iff `lambda > 7/(3theta) = 0.7033058...`.
- Kbar2 validity/C3 requires `lambda <= 1/2`.
- `f_lambda(C7) f_lambda(C7bar) >= 7` requires
  `[7/(3lambda)]*theta(C7bar) >=7`, i.e. `lambda <= theta(C7bar)/3 = 7/(3theta)`;
  equality at the same threshold. So every `lambda` that lowers C7 below theta
  violates the product constraint `x*y>=7` and the W32.3 window.
- Sample `lambda=3/4`: C5=`2.236068` (tight), C7=`3.111111` (`<theta`, `>=alpha=3`),
  G27=`6.0` (`>=alpha=6` and `<=7`), but Kbar2=`1.3333<2` invalid and
  `f(C7)f(C7bar)=6.56418<7`. This is the deceptive "passes C5/C7/G27" point; Kbar2
  and the product constraint kill it exactly.
- Even for smaller `lambda`, powers can fail: `lambda=1/2` gives
  `f(C7²)=49/(0.5*10)=9.8<10=alpha(C7²)` (since `1/theta²=0.090851` and
  `lambda*10/49=0.102041>0.090851`).
- G27-quality window `[9/14,3/4]` (valid and `<=7`) is nonempty but entirely inside
  the Kbar2-forbidden region `lambda>1/2`.

Verdict: **KILLED** as a corner functor; exact C3/validity/product witnesses above.

## 4. Tensor-root corners (idea a)

For `k>=1` define on graphs:

```
D_k^A(G) = { x>=0 : x^{⊗k} ∈ C_theta(G^k) },        C_theta(F)=TH(Fbar),
D_k^B(G) = { x>=0 : x^{⊗k} ∈ TH(Gbar^{⊠k}) }.
```

**Law-by-law status.**

| axiom | `D_k^A` | `D_k^B` |
|---|---|---|
| down-closed | PROVED | PROVED |
| convex | **OPEN** (mixed tensor products not controlled by pure powers) | **OPEN** |
| C1 | PROVED (`x^k∈[0,1] ⇔ x∈[0,1]`) | PROVED |
| C4 | **OPEN** (a hom `Hbar→Gbar` does not obviously induce `overline{H^k}→overline{G^k}`) | PROVED (pull back along `φ^{⊠k}: Hbar^k→Gbar^k` via C4 for TH) |
| C2-left | PROVED (`C_theta(G^k)⊗C_theta(H^k)⊂C_theta(G^k⊠H^k)`) | **OPEN** (`overline{G⊠H}^k ≠ Gbar^k⊠Hbar^k`) |
| C2-right | OPEN | OPEN |
| C3 | OPEN (no counterexample found; holds on edgeless tests) | OPEN |
| spectral point | NOT proved | NOT proved |

**Value of the sets [Proved].** For every `x∈D_k^A(G)` or `x∈D_k^B(G)` and
vertex-transitive `G`, `geo(x)^k=geo_{G^k}(x^{⊗k})` and the `k`-th tensor power lies in
a theta corner/theta body on a vertex-transitive graph with max geo `(1/theta(G))^k`:

- `D_k^A`: `geo(x)^k ≤ max geo C_theta(G^k)=(1/theta(G))^k` (theta multiplicative).
- `D_k^B`: `geo(x)^k ≤ max geo TH(Gbar^{⊠k}) = theta(Gbar)^k/n^k
  = (theta(Gbar)/n)^k = (1/theta(G))^k` using `theta(G)theta(Gbar)=n`.

The uniform point `x=(1/theta(G))1` belongs to both sets (its tensor power is the
uniform point at the maximal uniform coordinate), so the supremum of geo over each
set is exactly `1/theta(G)`. **If** `D_k` is convex (open) the corner value is
`theta(G)`. Values: C5=`sqrt5`, C7=`theta=3.3176672`, C7^n=`theta^n` (ladder
`3.3177, 11.0069, 36.5173`), G27=`9` (fails the `<=7` quality gate). The root
constructions are **dead for a strict sub-theta value**, though they may define
distinct spectral points if all open axioms hold.

**Strict enlargement witness at C5 (numeric, two solvers).**
`x=(0.8,0.4,0,0,0.4)` (rational `(4/5,2/5,0,0,2/5)`):
- `x∉TH(C5)` (CLARABEL `infeasible`, SCS `infeasible`);
- `x⊗x ∈ TH(overline{C5²}) = C_theta(C5²)` (CLARABEL `optimal`, SCS `optimal`);
so `x∈D_2^A(C5)` but `x∉C_theta(C5)=TH(C5)`. Thus `D_2^A(C5)` is strictly larger
than the theta corner on C5 while having the same max geo `1/sqrt5`. This is why
tensor roots deserve the open status rather than being trivially equal to TH.

## 5. Audit of claim (d): "C5 tight forces TH on C5"

- **Single convex corners (set-level): FALSE.** The corner
  `A=conv(TH(C5) ∪ {x})` with the same `x=(0.8,0.4,0,0,0.4)` is strictly larger than
  `TH(C5)` and, by SDP maximization of `log geo` over the homogenized convex hull
  (`z∈lambda TH`, `lambda+t=1`, objective `Σlog(z+t x)/5`), its max geo is
  `0.447213595` (CLARABEL) / `0.447213834` (SCS), i.e. `1/sqrt5` to solver tolerance.
  So tight value does not force equality of a single convex corner.
- **C1–C4 functors: OPEN.** We found no corner functor satisfying C1–C4 with
  `C(C5)⊋TH(C5)` and `f(C5)=sqrt5`. Tensor root `D_2^A` is strictly larger on C5
  and has C1,C2-left, but convexity/C4/C2-right/C3 are unresolved.
- **What is proved:** `Kbar2` forcing (`C(Kbar2)=simplex`) from C1+C3, and the exact
  kills of all wrong-side/asymmetric operations in the table of §2. Minimal finite
  witnesses for our operations are `Kbar2` and `K1`; `P6` is not needed for these
  particular failures (it was relevant to prior PO-1 pullback/C4 examples).

## 6. Weighted-type corners (idea c)

No weighted-type enlargement satisfying P1–P4 emerged. Constraints:
(i) at the uniform type, the weighted problem reduces to the unweighted corner, so
the Kbar2 forcing and the C_lambda interval obstruction apply;
(ii) prior phase-0 w1 found `theta=alpha` on all tested exact types (`n<=4`) and
`Schrijver theta'=theta` on tested types; there is no finite type where the weighted
theta corner is known to have slack to enlarge;
(iii) any P-dependent enlargement would still need the C2-right/C4 pullback
constraints and the W32.3 window. We did not find a P-independent construction; no
candidate is claimed.

## 7. Calibration summary

| object | C5 | C7 | C7² | C7³ | G27 | closure/spectral status |
|---|---:|---:|---:|---:|---:|---|
| `C_theta` (baseline) | sqrt5 | 3.317667 | 11.006916 | 36.517283 | 9 | theta spectral point |
| `C_lambda` lambda=.5 | sqrt5 | 3.317667 | 9.8 (<alpha=10) | — | 9 | dead at C7²/Kbar2 boundary |
| `C_lambda` lambda=.75 | sqrt5 | 3.111111 | 6.533 (<10) | — | 6 | C5/C7/G27 look good, Kbar2/product fail exactly |
| `C_lambda` lambda=7/9 | sqrt5 | 3=alpha(C7) | — | — | 5.786<6 | G27 invalid |
| `D_k^A`,`D_k^B` | sqrt5 | theta | theta² | theta³ | 9 | value dead; C2-right/C3 open |
| `VP(G)` wrong | — | 7/3<alpha | — | — | — | Kbar2 f=1<2 |
| `TH(G)` wrong | — | 2.1099<alpha | — | — | — | Kbar2 f=1<2 |
| `C_theta*` antiblocker | — | 2.1099<alpha | — | — | — | Kbar2 f=1<2 |

C7 alpha ladder reference: `3,10,33` (`alpha(C7³)=33` recorded). W32.3 product
`x*y>=7` is violated by every `lambda` that gives `f_lambda(C7)<theta`.

## 8. Files and reproduction

Scripts:
[01_asymmetric_enlargement.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase2/pod_s_spectral/w4_asymmetric_corners/scripts/01_asymmetric_enlargement.py>),
[02_tensor_root_corners.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase2/pod_s_spectral/w4_asymmetric_corners/scripts/02_tensor_root_corners.py>),
[03_claim_audit.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase2/pod_s_spectral/w4_asymmetric_corners/scripts/03_claim_audit.py>),
[04_corner_ledger.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase2/pod_s_spectral/w4_asymmetric_corners/scripts/04_corner_ledger.py>).

Outputs:
[01_asymmetric_enlargement.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase2/pod_s_spectral/w4_asymmetric_corners/outputs/01_asymmetric_enlargement.json>),
[02_tensor_root_corners.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase2/pod_s_spectral/w4_asymmetric_corners/outputs/02_tensor_root_corners.json>),
[03_claim_audit.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase2/pod_s_spectral/w4_asymmetric_corners/outputs/03_claim_audit.json>),
[corner_ledger.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase2/pod_s_spectral/w4_asymmetric_corners/outputs/corner_ledger.json>).

From this directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_asymmetric_enlargement.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_tensor_root_corners.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_claim_audit.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_corner_ledger.py
```

All prior campaign files and protected paths were read-only; no git, no package
installs, no compiled artifacts, no `__pycache__`.
