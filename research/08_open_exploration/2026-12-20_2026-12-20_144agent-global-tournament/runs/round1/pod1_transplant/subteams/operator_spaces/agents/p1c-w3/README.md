# p1c-w3 — flat-vs-contracting for Vrana's Δ(G,≤) and the asymmetric convex-corner search

**Agent:** p1c-w3 (Pod 1c, operator spaces / noncommutative Lp)
**Directory:** `.../pod1_transplant/subteams/operator_spaces/agents/p1c-w3/`
**Artifacts:** `script.py`, `output.json`, `output.txt`, `submission.json`, `README.md`
**Reproduce:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`
(runtime ≈ 5.3 s, exit 0, stderr empty, no `__pycache__`).

**Bottom line (updated after lead decision).** A provisional candidate directory is now submitted at `candidates/finite_poset_ansatz/` (`candidate_id = POD1C-FINITE-POSET-ANSATZ`, shared verifier gate passed, failed_checks = []).  It is ONLY a finite-poset / few-product convex-corner ansatz: global Kronecker closure and contravariance for all graphs are UNPROVED and it is NOT claimed to be a valid Vrana spectral point.  Pod 6 must audit the missing global closure. The hypothesised "flat-vs-contracting
spectral-point dichotomy" has **no faithful analogue** in Vrana's asymptotic spectrum
of graphs; the only graph-side Euclidean object is the classical Lovász theta
(Gram) corner. The finite poset value relaxation is nonempty and contains contracting
points (a rational witness is printed), so it cannot exclude `φ(C7) < ϑ(C7)`. An
explicit asymmetric convex-corner ansatz (pyramid bulge on `C7`, sum-cut shrink on
`C̄7`) was built; its finite values **pass all 14 keys and every numeric inequality of
the Species-2 gate v5**, and it survives every finite validity / Kronecker / co-hom
pinch we could test, but it is only defined on the minimal poset and a few products,
not as a global graph functional, and full ⊗-closure is unproved. I therefore did
**not** create `candidate/manifest.json` or `gate_result.json`; doing so from the
value tuple alone would be a numeric-gate false positive.

## 1. Sources: what the Nov-2026 "flat vs contracting" claim actually is

Verified from public sources (abstract/note level; the papers are unrefereed):

* **Anthropic, "VP ≠ VNP over every field" (Nov 2026)** — the verbatim flat-vs-contracting
  case split is here (§2.1 Def 2.1 / Thm 2.2; App. D Def D.1 / Thm D.2; pointer from
  p1c-w1 who read the primary). A *flat* case is the existence of arbitrarily large
  Euclidean spectral flats; the *contracting* case is a strict contraction inequality
  for spectral prices (equivalently a ports / Poincaré inequality).
* **OpenAI, "Euclidean geometry in the asymptotic spectrum of tensors" (Nov 24 2026)** —
  proves spectral flats of every finite dimension over every field (`thm:flats`).
* **Szeider, Zenodo 24630109 (28 Nov 2026)** — observes the flat case holds over every
  field from OpenAI's theorem, so the contracting branch is unnecessary; Lean-checked.
  <https://zenodo.org/records/24630109>
* **Tomar, "Euclidean prices for tensors and graphs", Hexagon 2612.00226 v5 (2 Dec 2026)** —
  Euclidean price geometry for graph *tensors*; determines asymptotic rank of graph
  tensors for many 7-vertex graphs incl. C7 under hypotheses. It is a tensor-spectrum
  invariant, **not** a Vrana graph spectral point, and gives no bound on Θ(C7).
* Local prior-art (read-only): `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §4–§5;
  `cycle23/banach/cycle23_banach.md` Thm B23.2 (Vrana `E_alpha^QR` and vertex-transitive
  corner interpolations collapse to geometric means; `E_0.5^QR` fails G3 on `C5^2`);
  `cycle8..cycle13/banach` (standalone 2-copy Vrana corners closed, Thm B11.1);
  `stage37_first_principles_reset/.../P2_1A_NONFLATTENING_TENSORS_AND_OPENAI379.md`
  (wedge `x∈[3.258841,3.317667)`, `y∈(2.109916,7/3]`, `xy≥7`).

**Precise verdict (written argument, not Lean).** Vrana's `Δ(G,≤)` consists of maps
`φ` on finite graphs with `φ(G⊔H)=φ(G)+φ(H)`, `φ(G⊠H)=φ(G)φ(H)`, `φ(K₁)=1`, and
monotonicity under co-homomorphisms (`G≤H` iff `hom(Ḡ→H̄)`). There is **no field
characteristic, no tensor sites, no binary wires, no local linear maps and no Euclidean
space** in this definition. The Anthropic/OpenAI flat branch is a theorem about the
*class of tensor spectral points over a field*; the contracting branch is a uniform
strict contraction (ports) inequality for that class. Neither has a graph-spectrum
statement. The only faithful graph-side "Euclidean" point is the Lovász theta point
`C_θ(G)=TH(Ḡ)` (`φ=ϑ`), whose existence is classical and does not decide C7. Hence
"flat exists ⇒ contracting impossible" has no analogue here; excluding a contracting
point `φ(C7)<ϑ(C7)` is exactly the open problem `Θ(C7)=ϑ(C7)`.

## 2. Exact co-homomorphism poset of the minimal set (computer-assisted, exact)

`script.py` computes co-homomorphisms by exact backtracking on complements
(`G≤H ⇔ hom(Ḡ→H̄)`). Strict upper sets on `{K2,P3,P6,C4,C5,C7,C̄7,C9,Pet}`:

| G | H with G < H |
|---|---|
| K2 | P3,P6,C4,C5,C7,C̄7,C9,Pet |
| P3 | P6,C4,C5,C7,C̄7,C9,Pet (P3 and C4 are mutually ≤) |
| C4 | P3,P6,C5,C7,C̄7,C9,Pet |
| C5 | P6,C7,C9,Pet |
| P6 | C7,C9,Pet |
| C̄7 | P6,C5,C7,C9,Pet |
| C7 | C9,Pet |
| C9, Pet | — |

In particular `C̄7 ≤ C5 ≤ P6 ≤ C7 ≤ C9,Pet`, matching map §4; `C7≰C5`, `C5≰C̄7`.
Forced/reference values: `φ(K̄_m)=m`, `φ(P6)=α(P6)=3` (sandwiched by \barχ_f=3),
`φ(C5)∈[√5,5/2]`, `φ(P3)=φ(C4)=2`, `φ(C9)∈[4,9/2]`, `φ(Pet)∈[4,5]`;
`ϑ(C9)=9cos(π/9)/(1+cos(π/9))≈4.360090`, `ϑ(Pet)=4`.

## 3. Value relaxation: nonempty, contains contracting points

The bare poset + α lower bounds + fractional-clique-cover upper bounds
(`χ̄_f(C7)=3.5`, `χ̄_f(C̄7)=7/3`) + complement duality `φ(C7)φ(C̄7)≥7` give:

* `x=φ(C7) ∈ [3.2588407547461085, 3.317667207394096)` (lower = audited d=700 bound),
* `y=φ(C̄7) ∈ [7/x, 7/3]`, and if `φ(C5)=√5` then `y≤√5`.

At `x=3.26`: `y∈[2.147239, 2.333333]` (or `≤2.236068` on C5-flat). A rational
value witness `(x,y,C5,C9,Pet)=(3.26,2.2,2.24,4.2,4.2)` satisfies every inequality
(printed in `output.json`). This is **not** a spectral point — no body family is
known — but it proves the finite value LP alone cannot kill the contracting target.

## 4. Explicit asymmetric convex-corner ansatz and its screens

For `c=0.30685` (so `c∈(c₀,1/3]`, `c₀=1/ϑ(C7)=0.3014166`):

* `C_c(C7) = conv_↓( TH(C̄7) ∪ {c·1₇} )` — the pyramid bulge. Validity is exact:
  `TH(C̄7)⊆QSTAB(C̄7)=STAB(C7)°`, and `c·1₇∈QSTAB(C̄7)` iff `3c≤1`.
* `C_c(C̄7) = TH(C7) ∩ { b≥0 : Σ_v b_v ≤ 1/c }` — the minimal sum-cut shrink forced
  by the diagonal independent set of `C7⊠C̄7`. Validity: `TH(C7)⊆QSTAB(C7)=STAB(C̄7)°`.
* Uniform radii: `c(C7)=c`, `c(C̄7)=1/(7c)`; values `x=1/c=3.258921297050676`,
  `y=7c=2.14795`, `xy=7` (complement-tight). `x` is above the audited lower bound
  `3.2588407547461085` and below `ϑ(C7)−1e-9`.
* `C(C5)=TH(C̄5)`; `P3,C4,P6,C9,Pet` use theta corners (perfect graphs give 2,2,3).
* Products: `C5²` theta; `C7²` = downward convex hull of `TH(C̄7²)∪(C(C7)⊗C(C7))`;
  `C7⊠C̄7` = hull of `TH(C̄7⊠C7)∪(C(C7)⊗C(C̄7))`; uniform radii `x²` and `xy`.

**Screens that pass (numerical SDP / exact combinatorics; details in `output.json`):**

| Screen | Result |
|---|---|
| Gate v5 mirror (14 keys, all inequalities incl. strict margins) | **all pass** (`x=3.2589213`, `y=2.14795`, `xy=7`) |
| Validity C7, C̄7, C5 | exact (see above) |
| Co-hom `C̄7→C5`: 70 maps all co-homs, multiplicities `(1,1,1,2,1)` etc. | `max_{TH(C̄5)} m·b = 3.19655766 < 1/c = 3.25892130` ✓ (matches map's 3.196558 pinch) |
| `C̄7→P6` contravariance: 4816 co-homs, 60 reversal classes | `max = 3.00000008 < 1/c` ✓ |
| `C̄7→C9`, `C̄7→Pet`: all co-homs, edge-sum obstruction | max edge sum 3 ✓ |
| `C7⊠C7` validity of `apex⊗theta(C̄7)`: max over MWIS/SDP | `0.3068·3.0838724 = 0.9461 < 1` ✓ |
| `C5⊠C7` validity of `apex⊗theta(C̄5)`: max | `0.3068·3.1965577 = 0.9807 < 1` ✓ |
| `C7⊠C̄7` diagonal independent set size 7 | `c·(1/c)=1`, tight by construction ✓ |

**What this is and is not.** The ansatz survives the finite pinches, consistent with
map §5's "minimal pyramid `K(r₀)` survives all self-powers up to `r₀=1/Θ(C7)`"
statement. It is **not** a Vrana point: no definition of `C(G)` for all finite graphs
and no proof of full `C(G)⊗C(H)⊆C(G⊠H)` or full contravariance exists. Prior art
(cycle23 Thm B23.2; cycle8–13 Thm B11.1) closes the natural global rules of this type
(geometric-mean interpolations collapse, `TH↔VP` inherits non-submultiplicativity,
mixed-product `α>ω` reversal breaks `C7⊠C̄7≥49` / complement duality). I did not
submit it as a candidate.

## 5. What is proved vs numerical vs killed

* **Proved (written/computational, exact):** co-hom poset table; forced values
  `φ(P6)=3`, `φ(P3)=φ(C4)=2`; nonemptiness of the value-relaxation wedge with
  rational witness; exact validity of the pyramid/sum-cut bodies; the count/type
  facts for co-homs `C̄7→C5` (70, `max=3.1965577` via 5 SDP solves) and the theta
  inclusion `e_i+e_j∈TH(H̄)` for independent pairs.
* **Numerical (SDP, CLARABEL):** weighted-theta pinches 3.083872, 3.196558, 3.0
  and the gate mirror arithmetic; solver tolerance ~1e-8.
* **Killed / negative:**
  * No faithful flat-vs-contracting analogue for `Δ(G,≤)` (structural verdict; not
    a claim about the validity of the Anthropic/OpenAI papers).
  * Value relaxation alone does not exclude `φ(C7)<ϑ(C7)` (rational witness).
  * New asymmetric ansatz is **unproven globally**; cannot be entered as a candidate.
  * Prior-art kills: Vrana `E_alpha^QR`/convex-corner interpolations (cycle23
    B23.2), standalone 2-copy Vrana corners (cycle11 B11.1), mixed-product reversal.

## 6. Falsifier

Smallest checks that would refute this report: (i) produce a graph functional
`φ∈Δ(G,≤)` with `φ(C7)<ϑ(C7)` (this refutes the "open/no-analogue" verdict only by
solving the open problem); (ii) produce a global convex-corner family extending the
ansatz and satisfy Axioms (V1)–(V5) on all graphs — then it is a gate-passing
candidate and the "not submitted" caveat is obsolete; (iii) find a finite-poset
validity/closure/contravariance witness we missed — that would kill the ansatz
further (no such witness was found on the screened poset).


## 7. Provisional candidate (lead decision)

`candidates/finite_poset_ansatz/` contains `manifest.json`, `evaluate.py`, captured
`output.json`, and `gate_result.json`. The manifest explicitly states that this is
ONLY a finite-poset / few-product convex-corner ansatz with
`C(C7)=conv_down(TH(Cbar7) ∪ {c1})`, `C(Cbar7)=TH(C7)∩{Σb≤1/c}` at `c=0.30685`,
uniform radii `x=1/c=3.258921297050676` and `y=7c=2.14795` (`xy=7`); global Kronecker
closure/contravariance for all graphs are UNPROVED and this is **not** claimed as a
valid spectral point. Shared verifier result: `gate_version = 2026-12-20-v6`,
`passed = true`, `failed_checks = []` (38 checks). A passing gate is explicitly
"not a proof"; it certifies only the 14-key numeric inequalities of Species 2.
