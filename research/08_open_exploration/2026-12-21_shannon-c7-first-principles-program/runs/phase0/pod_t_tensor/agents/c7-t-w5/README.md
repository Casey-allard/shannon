# c7-t-w5 — Obstruction theory and adversarial audit of Pod T

Direct worker of Pod T (`c7-pod-t`), first-principles program on Θ(C7).
All writes are confined to this directory.  No git/installs/network/pycache/binaries used;
Python is the pinned `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1`.

## What this seat did

Independently re-derived and verified the two structural facts (Fact A, Fact B) for the
corrected **sound pattern-fitting** class of `ADDENDUM_T_FITTING.md`, quantified the known-family
barriers, audited the Pod-4 / Stage-30 / Stage-34 / w4 claims that bear on the obstruction, and
proved several new obstruction theorems.  The main output is **`OBSTRUCTION.md`**; the claim ledger
is **`CLAIM_LEDGER.md`**; machine-readable deliverable is **`submission.json`**.

## Headline exact results

1. **Fact A (proved, self-contained).**  For every sound `C7`-fitting tensor `T` (any order
   `s>=2`, connected pattern, any field) and every functional `H` that is restriction-monotone
   (M1), submultiplicative (M2) and normalized `H(⟨m⟩)>=m` (M3):
   `H(T) >= Θ(C7) >= 3.2588407547461085`.  Additivity on direct sums is **not** needed; all
   loopholes (normalization, domain closure, field, submultiplicativity-only) are checked in
   `OBSTRUCTION.md` §1.  Integer-valued such `H` (cut ranks, tensor/border/slice/partition rank)
   satisfy `H(T) >= 4`.

2. **Fact B (proved).**  Every nontrivial cut-flattening rank of every sound `C7`-fitting tensor is
   `>= minrank_F(C7) = 4` (via the diagonal-slice Haemers fitting submatrix and Stage-34
   Thm 34-T2.3(1); in fact `>= H_f^F(C7)=7/2`).  Hence any monotone function of the multiset of
   cut ranks normalized on unit tensors is `>=4`; any weighted geometric mean `∏ R_S^{w_S}`
   (`Σw=1`) or convex combination is `>=4`; limits of convex/geometric combinations of the cut
   ranks of `T^{⊗n}` are `>=3.5`.  The paper's Gaussian cut integral
   `H_cut = (√(2π)/2) E_g ∫ log_2 R_{S_t}(T) dt` equals `Σ_S \tilde w_S log_2 R_S(T)` with
   `\tilde w_S >= 0`, `Σ \tilde w_S = W(P)` (normalized mean width).  At the paper's normalization
   `W(P)=1` (or after dividing by `W(P)`), `2^{H_cut}` is a weighted geometric mean of cut ranks
   with weights summing to 1, hence `>=4`; if `W(P)<1` the unnormalized functional is
   subnormalized and only gives the scaled bound `H_cut(T) >= W(P) Θ(C7)`.  No normalization
   loophole.

3. **`T_cover` pinned at 4.**  `T_cover = Σ_{C∈{{0,1},{2,3},{4,5},{6}}} u_C^{⊗3}` is GL-equivalent
   to `⟨4⟩` (exact invertible 7×7 matrix `A` with `(A⊗A⊗A)T_cover = den^3 ⟨4⟩` over Q, verified
   mod 1000003).  Every spectral point (additive) gives `φ(T_cover)=4`; every (M1)–(M3) `H` gives
   `H(T_cover)=H(⟨4⟩)>=4`.  In particular prior w06's `F_θ(T_cover) ∈ [3.3960464,4]` is tightened
   to **exactly 4** (entropy filter value `3.39604645` is non-tight).  Our independent entropy
   audit reproduces w06's `F_id(T_clique)=4.87122263`, `F_id(T_ℰ12+)=3.43926539` [numerical].

4. **Stage-34 seals audited and used.**  The proof of Thm 34-T2.2 (all orders, all
   graph-universal `⊠`-sound supports, all fields/blowups) was checked step by step; no gap found.
   Consequences: `sr(T)>=3.5`, `sr~(T)>=3.5`, `ρ^θ(T)>=3.5`, `F_θ(T)>=3.5` (over C) on every
   sound `C7`-fitting tensor.  The Mergen-inference for `F_θ` has no analytic gap under the
   weak-fitting class hypothesis but is unnecessary given the local Stage-34 theorem.

5. **P3-star monomial frontier (verified).**
   - Adapted generic-P3 certificate `D={(2,2,1),(3,4,2),(6,6,0),(4,5,5)}`,
     `α=(0,-60,60,0)`, `β=(60,59,-60,-59)`, `γ=(-60,1,0,59)`: all four diagonal sums 0; all six
     non-diagonal P3-allowed selected triples have exponent `>=1` (per-`i` minima
     `[61,1,1,118]`).  Hence every P3-fitting `T` nonzero on those four triples (in particular the
     all-ones P3 tensor and every generic P3 tensor) satisfies `⟨4⟩ <=_deg T`, so every
     degeneration-monotone spectral point gives `>=4`.
   - **New theorem:** no universal monomial degeneration from the seven true diagonals exists
     (`7^4=2401` choices all infeasible); proved analytically via repeated-vertex summation and
     adjacent-pair exponent contradiction.
   - w4's `8470` coordinate-weight 4-matchings independently verified (structural defects 0;
     true-diagonal histogram `{0:5278,1:2800,2:378,3:14}`); weight certificate
     `α=(0,-2,-4,-6,2,10,10)`, `β=γ=(1,2,3,4,4,5,0)` (indexed 0..6) verified exactly: exponents
     `>=0` on all 63 P3 triples with unique zero set `{(0,6,6),(1,0,0),(2,1,1),(3,2,2)}`.
     Hyperedges `E_D=D\true-diag`: `7952` distinct, sizes `{1:14,2:322,3:2338,4:5278}`.
     **Minimum hitting set size = 36** (HiGHS MILP status 0; LP relaxation 35).  Hence a P3-fitting
     tensor with at least **21** nonzero off-diagonal allowed triples always admits a monomial
     `⟨4⟩`-degeneration; degeneration-free supports have at most **20** nonzero off-diagonal
     triples (support size ≤27).
   - **Audit findings:** w4's `outputs/p3_hitting_set.json` is stale (`Z` length 56, `O=[]`),
     although the relayed value 36 is correct; w4's `p3_universal_witness.json` docstring
     overclaims (`D_e={e}` + three diagonal triples) — the actual 56 certificates have `47`/`9`
     with 0/1 true-diagonal triples, so that file does **not** prove every non-diagonal P3 tensor
     degenerates.
   - **Symmetric escapes:** exactly 9 of the 256 `D7`-circulant P3 supports are
     coordinate-weight-degeneration-free: `∅`, four size-7 supports `{(±1,0)},{(0,±1)}`, four
     size-14 supports `{(0,±1)},{(±1,0)},{(0,1),(1,0)},{(0,−1),(−1,0)}`.  All have flattening ranks
     7 over Q; the size-7 ones have exact `⟨7⟩ <= T` for char `≠2` (so `Q=7`, not low-subrank).
     Size-14 subrank not computed (limited hill-climb inconclusive; some F_2 `⟨4⟩` certificates
     found numerically/exactly).

6. **New equivalence and necessary conditions.**
   For a fixed sound fitting `T`:
   `∃ spectral point φ with φ(T)<θ ⇔ ∃ (M1)–(M3) H with H(T)<θ ⇔ Q~(T)<θ`.
   Proof: `Q~(T) <= H(T)` for every (M1)–(M3) `H` (take `Q(T^{⊗k}) <= H(T^{⊗k}) <= H(T)^k`);
   conversely take `H=Q~`; Strassen compactness gives `Q~ = min_Δ φ`.  Consequently a winning `T`
   must satisfy `Q(T)=3` (integer and `3<=Q(T)<θ<4`), `Q(T^{⊗k})<θ^k` for all `k`
   (e.g. `Q(T^{⊗2})∈{10,11}`, `Q(T^{⊗3})∈{33,34,35,36}`), `R~(T)>=4` and be a sparse escape
   support.  A spectral point with `φ(T)<θ` also forces any direct-sum decomposition of `T` into
   nonzero tensors to have at most 3 summands (φ(nonzero)>=1 and additivity).  No known theorem
   forces `Q~(T)>=3.5` or `>=θ` for all fitting `T`; such a theorem would be a new major
   obstruction (`Q~>=θ` for all `T` would imply `Θ(C7)=θ`).

7. **Calibration (exact).**  `C7`: `α=3`, support sizes `21,49,105,217`, `α(C7^2)=10` (HiGHS MILP
   optimal + explicit witness).  `C5`: `α=2`, `θ=√5`, clique tensor ranks 5, random fitting min
   rank 5 (floors not over-killed).  `K2`: rank-1 all-ones fitting, `Θ=1`.  Edgeless-2: diagonal
   only, rank 2.  `G27`: SRG(27,10,1,5) verified; `rank_Q(I−A)=7 < θ=9`.  `T_P3_ones` flattening
   ranks `7` over Q but `6` over `F_3` in modes `1|02, 2|01` (genuine char-3 drop; still `>=4`).

## Files

| File | Content |
|---|---|
| `OBSTRUCTION.md` | Full proof document, theorems, loopholes, barriers, audit findings |
| `CLAIM_LEDGER.md` | Claim → status → evidence table |
| `submission.json` | Machine-readable claims / statuses / evidence paths |
| `scripts/lib_exact.py` | Exact rank / tensor / restriction helpers |
| `scripts/verify_obstruction.py` | Facts A/B evidence, Λ_S identity, T_cover GL, S30 cert, subrank, CVZ entropy audit, G27, α(C7²) |
| `scripts/verify_adapted_certificates.py` | Adapted P3/K3 certificates + true-diagonal no-go counts |
| `scripts/audit_w4_escapes.py` | w4 8470 matchings / weight cert / 36 hitting set / symmetric escapes |
| `scripts/calibration.py` | C5, K2, edgeless-2, G27 calibration |
| `outputs/*.json`, `outputs/*.log` | Captured exact results/logs (see `OBSTRUCTION.md` references) |

## Reproduction

```bash
cd "research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_t_tensor/agents/c7-t-w5"
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/verify_obstruction.py > outputs/verify_obstruction.log 2>&1
$PY -B -W error scripts/verify_adapted_certificates.py > outputs/verify_adapted_certificates.log 2>&1
$PY -B -W error scripts/audit_w4_escapes.py > outputs/audit_w4_escapes.log 2>&1
$PY -B -W error scripts/calibration.py > outputs/calibration.log 2>&1
```

## Honest status / open items

- All lower-bound obstruction theorems above are proved (written proofs, exact checks) or
  explicitly quoted prior local theorems.  The *positive* frontier `Q~(T)<θ` is **not** reached;
  the only open route left is a sparse P3-star escape support (≤20 nonzero off-diagonal entries)
  with `Q~(T)<θ` (missing lemma: `Q~>=4` for all P3-fitting tensors is unresolved).
- Mergen's external theorem is used only conditionally and is unnecessary given Stage-34.
- Numerical-only items are the CVZ entropy diagnostics and the complex hill-climb/size-14 subrank
  probes; they are not used in any lower/upper theorem.
- w4 file discrepancies noted in §5.3 of `OBSTRUCTION.md` and in `outputs/audit_w4_escapes.json`.
