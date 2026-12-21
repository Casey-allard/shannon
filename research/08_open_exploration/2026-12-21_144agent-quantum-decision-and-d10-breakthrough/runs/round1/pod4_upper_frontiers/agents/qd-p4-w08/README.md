# qd-p4-w08 — Asymptotic-spectrum / Strassen–Zuiddam–Vrana duals survey & spectral-point screening on C7

**Agent:** `qd-p4-w08` (Pod 4, Round 1, isolated).
**Assignment:** catalogue every known/proposed spectral point other than θ
(fractional Haemers, quantum functionals, fractional clique cover, asymptotic
subrank/support functionals, Rényi-type and tensor-based points), state its
direction, screen against Buckets 1–37 for the exact closed assumption, identify
any genuine unclosed candidate that could give a valid submultiplicative bound
below θ(C7), check the spectral-point axioms numerically on small graphs, and
attempt a finite-dimensional family/dual search.  Not duplicating w01–w05
(fractional Haemers) or w06–w07 (quantum functionals).

**Verdict:** Survey/screening complete — **no new sub-θ spectral point or upper
bound on Θ(C7) was found**.  Every *known* upper-bound spectral point and
submultiplicative upper bound gives value ≥ θ(C7) = 3.3176672073940954 on C7
(most give 3.5).  The only live sub-θ route through Δ(𝒢) is a genuinely new
point: S1 weighted-pentagon type-adaptive spectral point, S2 tracial asymptotic
limit, S3 mixed Lovász–Motzkin proportional-rank family, S4 convex-corner
functor framework, or a non-quantum tensor spectral point ζ ∈ Δ(𝒯₃) \ {F_θ}.
None was constructed here.  This is a negative/diagnostic result, not a proof
that Θ(C7) = θ.

## Files

| file | content |
|---|---|
| `SCREENING.md` | 43-row kill/live ledger (rendered table) |
| `outputs/screening_ledger.json` | machine-readable ledger |
| `run_axiom_calibration.py` | builds C5, C7, C̄7, K2, K̄2, K̄3, K̄4, P3, P6, G27, C5², C7², C7⊠C̄7, P3², P3⊠C5; solves θ SDP (CLARABEL) and χ̄_f LP (HiGHS); tests normalization, ⊠-multiplicativity, co-hom monotonicity, additivity for θ, χ̄_f and 8 mixture candidates |
| `outputs/axiom_calibration.json` / `.log` | captured numeric results |
| `run_window_and_family_search.py` | W32.3 window table, abstract spectral-point value LP (log-space), and (p,t) power-mean family search over θ, χ̄_f |
| `outputs/window_and_family_search.json` / `.log` | captured numeric results |
| `screening_ledger.py` | renders the catalogue / ledger |

Run (pinned Python, no bytecode):
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_axiom_calibration.py
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_window_and_family_search.py
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error screening_ledger.py
```

## Calibration / axiom checks (numerical, from `outputs/axiom_calibration.json`)

Graph values: θ(C7)=3.31766721043, θ(C̄7)=2.10991626759 (product = 7.0000000000),
θ(C5)=2.23606797934, θ(K2)=1, θ(K̄2)=2, θ(K̄3)=3, θ(K̄4)=4, θ(P3)=2, θ(P6)=3,
θ(G27)=9 (Haemers rank 7 positive control still holds), θ(C5²)=5, θ(C7²)=11.0069157247,
θ(C7⊠C̄7)=7, θ(P3²)=4, θ(P3⊠C5)=4.472135990.  Max |SDP − known| = 9.24e−8.

Fractional clique cover χ̄_f (LP, independent reproduction):
C5=2.5, C7=3.5, C̄7=2.333333, G27=9, C5²=6.25, C7²=12.25, C5⊠C7? not needed,
C7⊠C̄7=8.166667 (=3.5·7/3), P3=2, P6=3, P3²=4.

Axiom screens:
- **θ:** normalization, ⊠-multiplicativity (5 product pairs, error ≤1e−6), and
  all 6 verified co-homomorphism monotonicities pass.
- **χ̄_f:** normalization, multiplicativity and monotonicity pass (it is a genuine
  spectral point, closed at 3.5 on C7).
- **Verified co-hom maps** (all 6 reconstructed/checked): P3→K̄2 `[0,0,1]`,
  C4→K̄2 `[0,0,1,1]`, P6→K̄3 `[0,0,1,1,2,2]`, P6→C7 `[0,0,2,2,4,4]`,
  C̄7→C5 `[0,2,0,2,4,1,3]`, C5→C7 `[0,0,2,2,4]`.
- **Mixtures φ = f(θ, χ̄_f):** all have φ(C7) > θ (since χ̄_f(C7)=3.5 > θ):
  geometric t=.5 gives 3.407614, arithmetic 3.408834, power-mean(p=2) 3.410052.
  Arithmetic (p=1) is additive but **fails multiplicativity**; geometric (p→0,
  i.e. θ^{1−t}χ̄_f^t) is multiplicative but **fails mixed additivity**
  (C5⊔C7 violation +5.884e−4 at t=.5); finite power means fail both.

## Window / abstract-axiom LP / family search

- **W32.3 corridor** x·y ≥ 7 with y ≤ min(√5, 7/3): non-empty at all sampled
  x ∈ [Θ_lo, θ); at x=3.30, y∈(2.121212, 2.236068]; at x=Θ_lo,
  y∈(2.148003, 2.236068].  θ sits at the corner x=3.317667, y=2.109916,
  gap to √5 = 0.126152.
- **Abstract spectral-point value LP** (logs; variables φ(C7), φ(C̄7), φ(C5),
  φ(P3), φ(P6); constraints: validity φ≥α, normalization φ(K̄_m)=m,
  co-hom monotonicity, multiplicativity φ(C7^d)=φ(C7)^d, and certified lower
  bounds α(C7^d)≥M_d for d=1..10 plus the audited d=700 floor):
  minimum φ(C7) = **3.258840754746108** (equals the certified lower bound to
  4.4e−16).  θ is feasible (max constraint violation <1e−10).  Hence the
  entire corridor [3.2588407547, 3.3176672] is consistent with the finite
  axiom system: **no linear dual of these necessary axioms can certify
  φ(C7) < θ**; a new point must use structure beyond them.  (Max α root for
  d≤10 is 3.2579047; the d=700 C23 floor is the binding constraint.)
- **Finite family search** φ_{p,t}(G)=((1−t)θ(G)^p+tχ̄_f(G)^p)^{1/p},
  p∈{0.25,0.5,1,2}, t=0,0.05,…,1 (84 points): min φ(C7)=3.317667 (=θ) at t=0;
  **no grid point beats θ**; the only points passing both multiplicativity and
  additivity tests are the endpoints t=0 (θ) and t=1 (χ̄_f), min value θ.
  This is a concrete obstruction: convex/Rényi interpolation of two upper
  spectral points is ≥θ on C7 and the two semiring-homomorphism axioms cannot
  both hold on the interior.

## Kill / live ledger (full table in `SCREENING.md`, 43 entries)

Closed/killed families (representative): θ; Schrijver θ′/Szegedy θ⁺; fractional
Haemers H_f^F (all fields, 3.5); Haemers minrank (≥4); fractional/projective
rank (≥3.5); fractional clique cover (3.5); fractional biclique cover (7, not
monotone); Strassen quantum/support/slice/subrank/CVZ functionals (≥3.5);
entropic Shannon/ZY/Ingleton LP (3.5); Mghirbi–Douglas Rényi continuum (all ≥θ);
O_p (3.5); Vrana quantum-Rényi E_α^QR (≥3.7); Vrana probabilistic refinement
(geometric mean ≥θ); tracial Schatten-L_p (≥θ); tracial fractional Haemers
(≥3.5); tracial-NC fixed level (supermultiplicative); Körner entropy (3.5);
spectral-consistency LP; catalysis; directed O_p; p-Laplacian Hoffman
(unsound, 3.248 < Θ_lo); Delsarte/Hoffman (θ); higher-order Lasserre/Schrijver/
Terwilliger (fixed level → θ asymptotically); degree-2 RLT/Shor and OOR (1.0 at
d≥4); Schatten/Bessel/CB/Haagerup cones; curvature-asymmetry candidates;
zerosumfree/Gurvits–Sinkhorn/ℓ_p→ℓ_q/Hashimoto/Motzkin–Straus/hypergraph 3-clique
Rényi; Lee–Yang/root potentials and hard-core cluster expansions; skew-field /
II₁-factor fractional Haemers (3.5); CVZ/P3-fitting tensors (3.5).

Live / genuinely unclosed (none solved here):
1. **S1** weighted-pentagon fixed-type gap / type-adaptive spectral point
   (STEP21 S1; missing weighted spectral point).
2. **S2** tracial-NC limit (roots 3.0, 3.20958, 3.27864 at n=1,2,3; n=4 datum missing).
3. **S3** mixed Lovász–Motzkin proportional-rank Θ_mix(θ) (STEP21 S3).
4. **S4** Vrana convex-corner functor framework (no concrete new corner).
5. Non-quantum tensor spectral point ζ ∈ Δ(𝒯₃)\{F_θ} (Stage 11).

## Honest limitations

- All numeric checks are float SDP/LP (CLARABEL/HiGHS), not rational certificates;
  the theoretical claims (θ and χ̄_f are spectral points; known closures) are
  cited from prior art, not reproved here.
- The catalogue's "closed" status relies on Buckets 1–37 / prior repo proofs;
  no new Bucket was opened or refuted.
- Only a small graph set and one concrete parametric family were searched.
  Absence of a sub-θ point in these tests is not a theorem.
- The abstract value LP is a necessary-condition relaxation, not equivalent to
  the full asymptotic spectrum; its optimum being the lower ladder is expected
  and only shows that *no axiom-only linear dual* can improve θ.
- No `__pycache__`, binaries, git commands, or writes outside this directory.
