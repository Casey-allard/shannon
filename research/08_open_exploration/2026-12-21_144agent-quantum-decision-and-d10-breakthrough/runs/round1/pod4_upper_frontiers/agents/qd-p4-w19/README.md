# qd-p4-w19 — Asymmetric subrank & Strassen support functional on C7^⊠3 tensors

**Agent:** `qd-p4-w19` (Pod 4, Round 1)
**Status:** screened kill — **no sub-theta point, no corridor move**.
**Scripts:** `run_analysis.py` (3.5 s), `verify_exact_counts.py` (exact integers).
**Outputs:** `outputs/analysis_results.json`, `outputs/run_log.txt`, `outputs/exact_counts.json`, captured stdout logs.

---

## 1. Assignment and bottom line

Assigned: compute the Strassen support functional ζ^θ, CVZ quantum-functional
analogues F_θ, asymptotic-subrank/rank duals and related invariants on explicit
tensors derived from C7^⊠3 (clique/adjacency/slice/group tensors), test whether
the tensor-product structure can give a sub-theta point or a finite-d bound
below θ(C7)^3, and check C7^⊠2 for patterns without duplicating closed families.

**Bottom line (honest):** every *valid* (sound, ⊠-closed) 3-tensor on C7^⊠d is
already proved in prior art (`Thm W2-12`, `gen23/wild2`, see §2) to satisfy
ζ^θ(T) ≥ F_θ(T) ≥ H_f(C7^d) = (7/2)^d for every θ. At d=3 this floor is
**42.875**, strictly above **θ(C7)^3 = 36.517283269…** (the brief's
`36.517666` is a 3.8e-4 rounding slip; both are below 42.875). No computation in
this seat can therefore produce a sub-theta point from these functionals on
valid tensors; the explicit natural tensors computed here give 343 (clique,
ℰ12+, group) or are floored ≥ 42.875 by the theorem.

Small values **below** θ^3 do occur only for tensors that **fail fitting /
diagonal positivity** (e.g. the slice tensor B⊗e₀ has ζ^{e₃}=1, ζ^{sym}=7^{2/3},
subrank Q=1), or for finite-d quantities that are not spectral points
(α(C7^3)=33; Terwilliger/Lasserre-3 ϑ₃(C7^3)=35.127881 → ratio to θ^3 tends to
1 asymptotically, Bucket 27). None yields an all-d Θ(C7) upper bound.

**Exact assumption broken:** none. The candidate assumption
“a tensor-product/non-product admissible tensor on C7^3, or its Strassen support
/ CVZ quantum functional, can dip below θ(C7)^3” is **refuted/blocked** by the
prior W2-12 classification + floor. A genuine escape must use a strictly
sub-CVZ/non-support spectral point (border-subrank Q̃ below partition rank, the
open W1-TENSOR-03 frontier) or a new amplification mechanism; not a new tensor
in the closed support family and not these functionals.

---

## 2. Prior art / closed mechanisms screened

- **`research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`**
  Buckets **8** (char-p P3 slice rank), **11** (CLP/Tao polynomial slice rank),
  **14** (clique 3-tensor functor), **30** (signed/chiral/P3 k-tensor diagonal
  slice floor: every flattening carries a Haemers matrix ⇒ rate ≥ H_f=3.5),
  **2/16** (fractional Haemers H_f^𝔽=7/2), **27** (Terwilliger/Lasserre-3:
  ϑ₃(C7^3)=35.127881 is finite-d and ratio →1; fixed-level asymptotic kill),
  **28** (C7^2 rank/minrank/catalytic Haemers).
- **`research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/wild2/gen23_wild2_report.md`**
  `Thm W2-12(a)–(c)`: exact maximal ⊠-closed sound 3-tensor supports are the
  three asymmetric **edge-pair supports ℰ_{ab}^+(G)** (for C7: 112 free, 119
  nnz; for C7^3: 3,068,135 entries); for **every** T ∈ ℰ_{ab}^+(G) and every
  θ ∈ Δ₃, ζ^θ(T) ≥ F_θ(T) ≥ rk_G(T) → H_f^ℂ(G). On C7, floor 3.5 > θ(C7);
  on C7^3, floor 3.5^3 = 42.875 > θ(C7)^3. The proof uses LP-dual Jensen
  (ζ^θ ≥ rk_G), Kempf–Ness and the geometric-rank fiber peeling
  (rk_G ≥ ½ sr ≥ ½ gr ≥ ½ minrk). Our computations numerically confirm the
  counts and the floor pattern; they do not attempt to re-prove W2-12.
- **`search/upper/UPPER_RESEARCH_REPORT.md` §3.2 Probe 1**: Strassen support
  functionals ρ^θ, Sawin–Tao slice-rank LP ST and CVZ F_θ on the circulant
  clique 3-tensor of C_n collapse to n (7) after DFT/support analysis; χ̄-type
  convex combinations certified. Also `cycle7/banach/cycle7_banach.md`
  (`minrank_ℂ(C7)=4`, clique-cover CVZ=4), `cycle19/banach` (Sawin–Tao ρ_supp
  on closed-clique tensors = 7; DFT/GL/Tucker pruning floor), `cycle21/banach`
  (asymmetric wing-support slice-rank collapse, C7^2 values ≥13.7), and
  `W1_TENSOR.md` W1-TENSOR-03 (open residual: non-CVZ asymptotic subrank /
  border-subrank below partition rank).
- **Kill-list screened:** did not re-run d5/d6 Bragg polishing, circulant Bragg,
  non-symmetric Haemers minrank on C7^2, single-copy CLP slice rank, Bukh–Cox
  k=2, or the unreduced 4957-var K-lift. This seat is a pure upper-frontier
  tensor-invariant screen.

---

## 3. Definitions and computations actually executed

Graph G = C7^⊠d (N=7^d vertices in Z7^d; strong product; degrees 3^d−1).
All values below are for explicit tensors on d=1 (and product/cube for d=2,3).

**Tensors**
1. `T_clique` — closed-clique 3-tensor (T_{ijk}=1 iff {i,j,k} is a clique in the
   reflexive closure). Support 49^d (d=1:49, d=2:2401, d=3:117649).
2. `T_ℰ12+` — all-ones on the maximal ⊠-closed sound support
   ℰ12^+(G) = {ij∈E(G)} ∪ {i=j, ik∈E(G)} ∪ {i=j=k}.
   Support: 119 (d=1), 19,649 (d=2), 3,068,135 (d=3); each vertex occurs in
   17 / 401 / 8945 triples (exact integers; independent script).
3. `T_clique_cover` — disjoint clique-cover tensor (partition of C7 into
   {0,1},{2,3},{4,5},{6}). Support 25 (d=1).
4. `T_slice = B ⊗ e₀`, B = I + A(C7) (only k=0 slice nonzero; support 21).
5. `T_group` on Z7^3: T_{abc} = 1_{a+b+c≡0 mod 7}, |G|=343 (support 117,649).
   Fourier transform = 343²·⟨343⟩ (diagonal tensor, GL-equivalent).

**Invariants**
- **Strassen support functional** ζ^θ(Φ) = exp(max_{P∈Δ(Φ)} Σ_j θ_j H(P_j)),
  solved exactly (convex, CLARABEL) in the identity and DFT bases, for
  θ = (1/3,1/3,1/3), e₁, e₃, (0.6,0.3,0.1); sampled GL search (10 unitaries).
- **Sawin–Tao** ρ_supp = min_θ ζ^θ.
- **CVZ quantum functional** F_θ(T) evaluated at identity and DFT transforms
  (values are *lower bounds* on the supremum over GL) via flattening density
  eigenvalues; product/multiplicativity checks at d=2.
- **Derksen G-stable rank** rk_G at identity-basis support LP (scipy HiGHS).
- **Subranks/ranks**: flattening ranks, algebraic diagonal restriction for
  clique tensors (α), exact Q=343 for the group tensor.

---

## 4. Key results (captured in `outputs/analysis_results.json`)

| d | N | θ(C7)^d | H_f floor (7/2)^d | α(C7^d) | Lasserre-3/Terwilliger |
|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 3.317667207 | 3.5 | 3 | 3.0 |
| 2 | 49 | 11.006915699 | 12.25 | 10 | 10.259283 |
| 3 | 343 | **36.517283269** | **42.875** | 33 | 35.127881 |

Support counts (exact integers): clique 49/2401/117649;
ℰ12+ 119/19649/3068135; uniform-marginal 17/401/8945.

Single-copy (C7) explicit-tensor values:

| tensor | support | flattening ranks | F_id | F_dft | ζ^{sym}_id | ζ^{e1}, ζ^{e3} | rk_G(id LP) | fitting? |
|---|---:|---|---:|---:|---:|---|---:|---|
| T_clique | 49 | [7,7,7] | 4.871223 | 4.871223 | 7.000000 | 7, 7 | 7.0 | yes |
| T_ℰ12+ | 119 | [7,7,7] | 3.439265 | 3.439265 | 7.000000 | 7, 7 | 7.0 | yes |
| T_clique_cover | 25 | [4,4,4] | 3.396046 | 3.552266 | 7.000000 | 7, 7 | 7.0 | yes |
| T_slice = B⊗e₀ | 21 | [7,7,1] | 2.519110 | 2.519110 | 3.659306 | 7, **1** | 1.0 | **no** |

- For every fitting tensor in identity basis, uniform-on-diagonal gives
  marginally uniform P ⇒ **ζ^θ = N exactly** for every θ (verified numerically
  7.0 within 2e-9, and for d=2: ζ^{sym}=49.0). Likewise rk_G=N at identity.
  Only nontrivial GL transforms could lower ζ; 10 sampled unitaries on T_clique,
  T_ℰ12+, T_clique_cover all returned ζ=7.0 (no reduction found).
- **T_slice** achieves ζ^{e₃}=1 and ζ^{sym}=7^{2/3}=3.659 (< θ^3), but it is not
  fitting: T_{vvv}=0 for v≠(0,0,0), support has only one occupied third leg,
  flattening rank 1, subrank Q=1 < α(C7^3)=33. It yields no Θ bound.
- **CVZ multiplicativity / C7^2 pattern:** T_clique(C7^2) = T_clique(C7)^⊗2 gives
  F_id(d=2)=23.728810 = 4.871223² (abs diff 0), F_dft=22.944895,
  ζ^{sym}=49.0; at d=3 F_id = 4.871223³ = 115.60, still ≥42.875. This matches
  F_θ(T⊗T') = F_θ(T)F_θ(T') and shows the product structure cannot create a
  sub-theta point: it only cubes values that are already ≥ floor per copy.
- **Group tensor Z7^3:** flattening ranks [343,343,343]; rows of the zero-sum
  flattening are exactly orthogonal (checked exactly for Z7; analytic for
  Z7^3), so rho_j = I/343 ⇒ F_θ=343 for all θ; ζ^θ=343; DFT gives 343²⟨343⟩ ⇒
  **Q = Q̃ = border-subrank = asymptotic rank = 343** exactly. It is not
  fitting for C7^3 (support not closed-clique) and its per-copy cube root
  343^{1/3}=7 > θ.
- **C5 calibration:** T_clique(C5) support 35, F_id=3.473954, ζ=5.0,
  H_f(C5)=2.5 > √5=2.236068. Consistent (no over-kill).

---

## 5. Exact assumption broken / why the screen is final for this mechanism

No new assumption was broken. The screen **kills** the proposed mechanism
“Strassen support / CVZ quantum functional on a fitting C7^3-derived tensor can
give a sub-theta point or an all-d bound below θ^3”:

1. Any tensor usable via its own tensor powers to bound Θ(C7) must be sound and
   ⊠-closed; W2-12 classifies these exactly as subsets of the maximal
   edge-pair supports ℰ_{ab}^+(C7^3), and proves ζ^θ,F_θ ≥ H_f(C7^3)=42.875 for
   all θ, all T in that family (our computed 343 for all-ones ℰ12+ and T_clique
   is consistent).
2. Tensors outside the family can show values < θ^3 (slice:1, 7^{2/3}; weak
   non-closed supports; group:343 already >) but either fail fitting/validity
   or have no valid amplification (their powers contain independent triples);
   explicitly the slice tensor has subrank Q=1 and is not diagonal-positive.
3. Finite-d scalar values below θ^3 (α=33, ϑ₃=35.127881) are not spectral
   points; the Terwilliger ratio ϑ₃(C7^3)/θ^3=0.9620→1 as d grows (Bucket 27
   asymptotic fixed-level kill), so they cannot be promoted to an all-d bound.

**What would be needed instead:** a strictly sub-CVZ asymptotic-spectrum point
on non-tight fitting tensors (border-subrank Q̃ < partition rank; open
W1-TENSOR-03), a non-conic dual corner breaking the complement-symmetry trade,
or a genuinely new amplification not confined to the ℰ12^+ family — none is
established here.

---

## 6. Limitations

- Numerical F_θ values are **lower bounds** on the supremum over GL (evaluated
  at identity/DFT); they are not used as upper bounds on Θ. The only upper-bound
  statements rest on prior proved theorems (W2-12, Bucket 30, Bucket 27) plus
  exact integer counts and exact algebraic identities (group tensor).
- The GL search for ζ is sampled (10 unitaries per tensor), not a global
  minimization; it is illustrative, not a proof of the spectral point value.
- α(C7^3)=33, ϑ₃ values and H_f multiplicativity are quoted from prior state,
  not independently re-certified here.
- d=3 supports are counted by the product/vertex-transitivity formula and
  verified by brute force at d=1,2; no 343^3 brute-force enumeration was run.
- No Lean/formal certificate in this seat; it is a screening/kill record.

---

## 7. Reproduce

```bash
cd runs/round1/pod4_upper_frontiers/agents/qd-p4-w19
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_analysis.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_exact_counts.py
```

Evidence files: `run_analysis.py`, `verify_exact_counts.py`,
`outputs/analysis_results.json`, `outputs/run_log.txt`,
`outputs/exact_counts.json`, `outputs/run_stdout.log`,
`outputs/exact_counts_stdout.log`, `submission.json`.
