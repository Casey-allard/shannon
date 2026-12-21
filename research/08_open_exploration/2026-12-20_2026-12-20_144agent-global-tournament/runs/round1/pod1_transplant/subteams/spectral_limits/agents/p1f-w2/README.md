# p1f-w2 — Flat-vs-contracting test for Vrana's asymptotic spectrum on `C7` vs `Cbar7`

**Agent:** `p1f-w2` · **Pod:** `pod1-limits` / `pod1_transplant` · **Subteam:** `spectral_limits`
**Status:** negative result / exact obstructions (no gate-passing spectral point found).

Reproduce (from this directory, ~12 s):

```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

`output.json` is the exact JSON printed by `script.py`; `run.log` is empty (exit 0).

---

## 0. Bottom line

1. **The flat-vs-contracting dichotomy does not transfer as a theorem to Vrana's graph
   spectrum from the Nov-2026 tensor preprint.** The verifiable primary source (OpenAI Math,
   *Euclidean geometry in the asymptotic spectrum of tensors*, Nov 24 2026, read-only mirror on
   wick) defines a **tensor** "spectral flat" (wire prices = Euclidean lengths, mean-width
   theorem) and a tensor-space compression dichotomy. Its companion `omega=9/4` preprint only
   says *"Prices coming from Euclidean flats give ratio two. A different geometry is needed to
   reach 9/4."* Neither states a theorem about Vrana's `Δ(G,≤)` or about `C7` vs `Cbar7`.
   The verbatim flat/contracting cases in the complexity literature are in Anthropic's
   *VP ≠ VNP over every field* Def 2.1/D.1 and Thm 2.2/D.2, and Szeider (Zenodo 24630107)
   proves the flat case via OpenAI spectral flats while the contracting case remains open;
   the OpenAI tensor paper alone is the source of spectral flats.
2. **On the graph side the analogue is exact but one-directional.** Every known flat
   (Hilbert/ℓ2-Bessel/PSD) point equals `ϑ` on the minimal poset `{Kbar_2,Kbar_3,Kbar_4,P6,C5,C7,Cbar7,C9,Pet}`
   and satisfies `φ(C7)=ϑ(C7)`; no flat point contracts `C7`. A contracting point would have to
   bulge `C7` to uniform radius `c ∈ (0.301417, 0.306858]` and dent `Cbar7` below `0.473952`,
   i.e. leave the theta body `TH(G)` while keeping all five axioms. That is equivalent to
   breaking the PSD/ℓ2-Bessel (E-vs-Ebar symmetric) certificate — the closed assumption of
   Buckets 3, 13, 17, 20, 26, 27.
3. **Every parametric family tested is killed** (grids + exact symbolic dichotomies):
   - `F1` Vrana log-convex interpolation of known points: `C7` value `≥ ϑ` always → Gate 3a fails.
   - `F2` power family `ϑ^{1-a} χ̄_f^a`: `C7<ϑ ⟺ a<0`, but then `C5<√5`, `Cbar7<ϑ̄`, product `<7`
     → Gates 2, 3b, duality all fail. No `a` works.
   - `F3` affine / geometric `α`–`ϑ` blends (`α` is not a spectral point): `t<1` fails Gate 2 and
     complement duality; `t=1` is `ϑ` and fails strict Gate 3.
   - `F4` complement-reflection theta mixture `f_t(G)=ϑ(G)^{1-t}ϑ(Ḡ)^t` (the rank-2 primal/dual
     reflection perturbation): `t>0` passes Gates 2, 3, duality and the three submultiplicativity
     checks but **fails Gate 1 validity** on `Kbar_m` (`m^{1-t}<m`, smallest witness
     `Kbar_2=2^{1-t}<2`, deficit `2-2^{1-t}>0`); `t≤0` fails Gate 3a. No real `t` works.
4. **Gate caveat (important for the lead):** the 60-second Species-2 gate
   (updated to `GATE_VERSION 2026-12-20-v5`: 14 keys `Kbar_2,Kbar_3,Kbar_4,P3,C4,P6,C9,Pet,C5,C7,Cbar7,C5_sq,C7_sq,C7_x_Cbar7`
   with alpha lower bounds `P3>=2,C4>=2,P6>=3,C9>=4,Pet>=4`, `C5_sq>=5`, `C7>=3.258840066218353`,
   `C7_sq>=10`, `C7_x_Cbar7>=7` and strict Gate-3 margin `1e-9`) is *necessary, not
   sufficient*. The nine-number table
   `{Kbar_2..4:2,3,4; C5:√5; C7:3.29; Cbar7:2.13; C5_sq:5; C7_sq:10.82; C7_x_Cbar7:7}`
   passes **all** formal gate checks (`gate_only_table_witness.gate_passed = true`) yet is not a
   spectral point: it is strictly submultiplicative on `C7^2` (`10.82 < 3.29^2 = 10.8241`),
   whereas multiplicativity requires equality. It has no definitions and is **not** submitted as a
   candidate. A passing Species-2 gate result must therefore be audited for an actual
   multiplicative functional, not just nine numbers.

---

## 1. Value table (exact where stated; SDP values checked to ≤1.3e-7)

Minimal poset plus the three gate power graphs. `ϑ` from the primal SDP
`max ⟨J,X⟩ s.t. Tr X=1, X_ij=0 (edges), X⪰0` and closed forms; `χ̄_f` from exact rational
clique-cover LP (HiGHS, all deviations 0); `α` from exact MILP (included only as a
non-spectral calibration).

| graph | n | ϑ exact / closed form | ϑ SDP | χ̄_f exact | α |
|---|---:|---|---:|---:|---:|
| Kbar_2 | 2 | 2 | 2.0000000 | 2 | 2 |
| Kbar_3 | 3 | 3 | 3.0000000 | 3 | 3 |
| Kbar_4 | 4 | 4 | 4.0000000 | 4 | 4 |
| P3 | 3 | 2 | 2.0000000 | 2 | 2 |
| C4 | 4 | 2 | 2.0000000 | 2 | 2 |
| P6 | 6 | 3 | 3.0000000 | 3 | 3 |
| C5 | 5 | √5 = 2.23606797749979 | 2.2360680 | 5/2 | 2 |
| C7 | 7 | 7cos(π/7)/(1+cos(π/7)) = 3.31766720739410 | 3.31766721 | 7/2 | 3 |
| Cbar7 | 7 | 1+sec(π/7) = 2.10991626417474 = 7/ϑ(C7) | 2.10991627 | 7/3 | 2 |
| C9 | 9 | 9cos(π/9)/(1+cos(π/9)) = 4.36008957 | 4.36008957 | 9/2 | 4 |
| Pet | 10 | (no closed form used; SDP) 4.00000001 | 4.00000001 | 5 | 4 |
| C5_sq | 25 | 5 | 5.0000000 | 25/4 | 5 |
| C7_sq | 49 | ϑ(C7)^2 = 11.00691568… | 11.006916 | 49/4 | 10 |
| C7×Cbar7 | 49 | 7 | 7.0000000 | 49/6 | 7 |

**Exact identities verified numerically** (`script.py` section `theta_exact_checks`):
`ϑ(C7)·ϑ(Cbar7) = 7` (abs diff ~1e-15), `(√5)^2 = 5`, `ϑ(C7^2)=ϑ(C7)^2`,
`ϑ(C7×Cbar7)=ϑ(C7)ϑ(Cbar7)=7`, `ϑ(C5^2)=5=ϑ(C5)^2`.
For vertex-transitive `G`: `ϑ(G)ϑ(Gbar)=|V(G)|`; complement SDPs confirm
`ϑ(overline{C5^2})=5`, `ϑ(overline{C7^2})=ϑ(Cbar7)^2=4.45174664`,
`ϑ(overline{C7×Cbar7})=7` to ≤1.3e-7.

**Schrijver `ϑ'`** (Lovász SDP + entrywise `X≥0`) equals `ϑ` on all nine minimal-poset graphs;
max gap `1.5e-8` (`schrijver_theta_prime`). This numerically confirms Bucket 10's
`ϑ'=ϑ=ϑ⁺` statement on the poset (Szegedy `ϑ⁺` is cited from Bucket 10/exp99, not re-SDP'd here).
**`α` is not a spectral point:** `α(C5^2)=5>4=α(C5)^2`, `α(C7^2)=10>9`, `α(C7×Cbar7)=7>6`.
**`Θ` (Shannon capacity) is not a spectral point either** (it is additive under disjoint union
but not normalized/ monotone as needed? — it is the infimum of the spectrum, not an element in
general); only `f ≥ α` is used.

**H_f^F (fractional Haemers):** from the map / prior record only: `H_f(C5)=5/2`, `H_f(C7)=7/2`,
`H_f(C9)=9/2`, `H_f(Cbar7)≥7/3`, `H_f(P6)=3` (perfect `P6`: `α=χ̄_f=3`). On the gate graphs its
`C7` value is `7/2>ϑ`; `H_f` is a genuine spectral point and cannot enter the window.
`F_STAB` = fractional clique cover `χ̄_f` (corners `VP(G)`); the naive `QSTAB(G)` corner is **not**
a spectral point: `QSTAB(C7)` has uniform radius `1/2` hence entropy value `2<α(C7)=3`, violating
the validity/axiom check (consistent with Step-21 `spectral_synth` trap; map §5).

---

## 2. Co-homomorphism poset (exact backtracking; `G≤H ⟺ hom(Ḡ→H̄)`)

Computed over the nine minimal graphs; equivalence classes are singletons. Required chain:
`Cbar7 ≤ C5 ≤ C7` — both verified (`hom(C7→C5)` and `hom(C5→Cbar7)` exist),
`Cbar7 ≤ C7`, `P6 ≤ C7`, `C7 ≤ C9`; non-relations `C7≰C5`, `C5≰Cbar7`, `P6≰Cbar7`, `C9≰C7`.
Full strict relation list is in `output.json:poset_strict_relations`.

Monotonicity `G≤H ⇒ f(G)≤f(H)` holds for `ϑ` (0 violations), `χ̄_f` (0), `α` (0) on this poset.

---

## 3. Affine-cone signature (map §4, recomputed exactly)

`x=φ(C7)`, `y=φ(Cbar7)`, `c=φ(C5)`.

- **Complement squeeze:** `7/x ≤ y ≤ min(c, 7/3)`, `c ∈ [√5, 5/2]`, `x ∈ [Θ_lo, ϑ)` with
  `Θ_lo = 3.2588407547461085`, `ϑ=3.31766720739410`.
- Values (see `affine_cone_signature.squeeze_grid`):

| x | y_lower=7/x | excess over ϑ(Cbar7)=2.109916 | δ7=log2(x/3) | δ̄ lower=log2((7/x)/2) | δ̄ upper (uncond / G1-tight) |
|---:|---:|---:|---:|---:|---:|
| 3.258841 | 2.148003 | +0.038087 | 0.119396 | 0.102996 | 0.222392 / 0.160964 |
| 3.28 | 2.134146 | +0.024230 | 0.128733 | 0.093659 | 0.222392 / 0.160964 |
| 3.29 | 2.127660 | +0.017743 | 0.133125 | 0.089267 | 0.222392 / 0.160964 |
| 3.30 | 2.121212 | +0.011296 | 0.137504 | 0.084889 | 0.222392 / 0.160964 |
| 3.31 | 2.114804 | +0.004887 | 0.141869 | 0.080524 | 0.222392 / 0.160964 |
| ϑ=3.317667 | 2.109916 | 0 | 0.145207 | 0.077186 | 0.222392 / 0.160964 |

- **7th-vertex curvature asymmetry:** `F(C7,P6)=log2 3`, `F(Cbar7,P6)=log2 2` for every spectral
  point (both proper induced subgraphs perfect). Jumps at uniform:
  `ϑ`: `δ7=0.1452066772`, `δ̄=0.0771857465`, sum `0.2223924237 = log2(7/6)` (residual 1.7e-16);
  `χ̄_f`: both jumps `0.2223924213 = log2(7/6)`.
  A window point must satisfy `δ7 < 0.145207` (more concave on `C7`) and `δ̄ > 0.077186`
  (less concave on `Cbar7`), with lower `δ̄ ≥ log2((7/x)/2)` and upper cap `0.160964` if
  `c=√5` or `0.222392` unconditionally. All map §4 numbers reproduced.

---

## 4. What is proved vs numerical vs killed

**Exact / written-proof level (no numerics):**
- Closed forms `ϑ(C5)=√5`, `ϑ(C7)=7cos(π/7)/(1+cos(π/7))`, `ϑ(Cbar7)=1+sec(π/7)=7/ϑ(C7)`,
  `ϑ(P6)=3`, `ϑ(Kbar_m)=m`, `ϑ(C9)=9cos(π/9)/(1+cos(π/9))`;
  `χ̄_f(C5)=5/2`, `χ̄_f(C7)=7/2`, `χ̄_f(Cbar7)=7/3`, `χ̄_f(P6)=3`, `χ̄_f(Cbar_m)=m`,
  `χ̄_f(C5^2)=25/4`, `χ̄_f(C7^2)=49/4`, `χ̄_f(C7×Cbar7)=49/6`.
- `ϑ` and `χ̄_f` are spectral points; `α` is not (multiplicativity fails exactly).
- **F1 obstruction:** for any Vrana log-convex interpolation `F_h=Σλ_iF_{f_i}` of points with
  `f_i(C7)≥ϑ`, `h(C7)=max_P exp(Σλ_iF_{f_i}(C7,P)) ≥ exp(Σλ_i log f_i(C7)) ≥ ϑ` since uniform is
  a maximizer for each `F_{f_i}` on vertex-transitive `C7`. Gate 3a can never hold. Same for
  any interpolation involving `χ̄_f` or `H_f` (values `≥ϑ` on `C7`).
- **F2 obstruction:** `φ_a(C7)=ϑ^{1-a}(7/2)^a`; `φ_a(C5)=√5·(5/(2√5))^a`;
  `φ_a(C7)φ_a(Cbar7)=7·(7/6)^a`. For `a≥0`, `φ_a(C7)≥ϑ` (Gate 3a fails). For `a<0`,
  `φ_a(C5)<√5` (Gate 2), `φ_a(Cbar7)<ϑ̄` (Gate 3b), product `<7` (duality). Exhaustive.
- **F3 obstruction:** as above; exact endpoint analysis.
- **F4 obstruction (all real `t`):**
  - `t>0`: `f_t(Kbar_2)=2^{1-t}<2`, `f_t(Kbar_m)=m^{1-t}<m` → Gate 1 validity fails
    (smallest witness `m=2`, deficit `2-2^{1-t}`, at `t=0.01` value `1.986185`). Equivalently
    additivity fails on `Kbar_2=K_1⊔K_1`: `2^{1-t} ≠ 1+1`.
  - `t=0`: `f_0=ϑ`; strict Gate 3 fails (`C7=ϑ`, `Cbar7=ϑ̄`).
  - `t<0`: `f_t(C7)=ϑ(ϑ/ϑ̄)^{-t}>ϑ` → Gate 3a fails (also `Cbar7<ϑ̄`).
  - `f_t` passes Gates 2, 3, duality and the three submultiplicativity checks for `0<t≤1`
    (with exact complement values `ϑ(overline{G})=|V|/ϑ(G)` for vertex-transitive `G`).
- **Five-axiom target:** a contracting point needs corner `C(G)` with `c(C7)∈(0.301417,0.306858]`
  (bulge beyond `TH` radius `1/ϑ(C7)=0.301417...`) and `c(Cbar7)≤1/(7c(C7))<0.473952` (dent below
  `1/ϑ(Cbar7)=0.473952...`), i.e. a **non-Bessel** corner family. The flat `TH` sits at the
  equality endpoint.

**Numerical (SDP, CLARABEL, verified ≤1.3e-7 against closed forms):**
- `ϑ`, `ϑ'` values on minimal poset and products; complement theta values; `Pet` theta = 4.0.

**Killed:**
- Families `F1`–`F4` (0 grid passers over 101/201/101/100(+100) parameter points each).
- `QSTAB` corner as a spectral point (value 2<α(C7)=3).
- The "flat point contracts C7" hypothesis: no known Hilbert/ℓ2-Bessel point does; all equal `ϑ`.

**Gate-tested kill record:** `failed_candidates/POD1F-W2-complement-reflection/` holds a real
Species-2 manifest + evaluator for `F4` at `t=0.01`. The shared verifier (`GATE_VERSION
2026-12-20-v5`) exits 2 and returns `passed:false` with the five failed checks
`gate0.known_lower_bound.P6`, `gate0.known_lower_bound.Pet`, `gate1.validity.Kbar_2`,
`gate1.validity.Kbar_3`, `gate1.validity.Kbar_4` (values `P6=2.987861`, `Pet=3.981244`,
`Kbar_2=1.986185`, `Kbar_3=2.967222`, `Kbar_4=3.944931`); it passes Gates 2, 3, complement
duality, all three submultiplicativity checks and the remaining v5 alpha anchors.

**Not claimed / open:** existence of any genuinely new non-Bessel spectral point in Vrana's
`Δ(G,≤)`; whether a graph-spectrum analogue of the tensor "no non-Euclidean spectral point ⇒
compression contradiction" exists. The tensor preprint does not prove one for graphs.

---

## 5. Closed-bucket check

Closest buckets: **3** (Hilbert/PSD/orthogonal reps → `ϑ`), **13** (Schatten-p pinching &
ℓp-Bessel), **17** (single-kernel L^{2q} Hölder / Bohr bias), **20** (degree-2/Shor SDP),
**26** (UOR degree-4 frame operator / 2-point cuts), **27** (fixed-level Terwilliger/Lasserre).
All flat/Euclidean points collapse to `ϑ` on the minimal poset and the products. Any candidate
must break the **PSD/Hilbert-space Gram certificate / ℓ2-Bessel symmetry**
(`Σ_{v∈I}⟨c,u_v⟩² ≤ ‖c‖²` for an orthonormal representation with `u_v⊥u_w` on edges), which
forces `C(G)⊆TH(G)` and hence E-vs-Ebar symmetry; no closed family in Buckets 3/13/17/20/26/27
escapes it.

**Primary source check:** `Euclidean geometry in the asymptotic spectrum of tensors`
(OpenAI Math, Nov 24 2026) and `The matrix multiplication exponent is nine fourths` are present
in the read-only wick mirror `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/preprints/`.
The "flat-vs-contracting spectral-point dichotomy" of the seminar position paper
(`research/01_spectral_and_upper_atlas/c7_frontier_v2/seminar1/algebra_complexity_pos1.md`) is a
proposed tensor-complexity analogy, not a theorem in those texts and not a theorem about
Vrana's graph spectrum. The verbatim flat/contracting cases are in Anthropic's *VP ≠ VNP over
every field* Def 2.1/D.1, Thm 2.2/D.2 and Szeider (Zenodo 24630107), which proves the flat case
via OpenAI spectral flats (the contracting case is open).

The verbatim two-case dichotomy (flat case vs contracting case over spectral points/prices: Definition 2.1 / D.1, Theorem 2.2 / D.2) is in Anthropic's 'VP != VNP over every field' (Claude, Anthropic, Hexagon 2611.00954v1; no human referee), and Szeider's Zenodo note 24630107 (28 Nov 2026) shows OpenAI's spectral-flats theorem implies the flat case over every field while the contracting case remains open; neither states a theorem about Vrana's graph spectrum.
