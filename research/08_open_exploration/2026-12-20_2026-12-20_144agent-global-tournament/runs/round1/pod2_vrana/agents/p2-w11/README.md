# p2-w11 — Magnetic / non-even Fourier PSD cone symbols on circulant graphs

**Pod 2 (`pod2_vrana`), subteam `magnetic_fourier`, Round 1.**  
**Verdict: the assignment's family is KILLED.** Every conjugacy-invariant Hermitian /
magnetic Fourier symbol candidate collapses to the real-even Lovász theta LP
(exact margin 0 at Gate 3), and the non-symmetric/asymmetric candidates violate
validity, submultiplicativity, complement duality, or the inherited float margin.
All four runnable candidate records fail the shared **v5** gate.
Status of the main theorem: `proved (written proof)`; numerical tables and
witnesses: `numerical`/`computer-assisted (exact arithmetic)`; candidates: `killed`.

## 1. Objects tested

All gate graphs are Cayley graphs on a finite abelian group:

- `C5 = Cay(Z5,{±1})`, `C7 = Cay(Z7,{±1})`, `Cbar7 = Cay(Z7,{±2,±3})`,
  `C4 = Cay(Z4,{±1})`, `C9 = Cay(Z9,{±1})`, `Kbar_m = Cay(Z_m,∅)`.
- Strong products: `G ⊠ H = Cay(Z_m × Z_n, S_G×{0} ∪ {0}×S_H ∪ S_G×S_H)`
  (verified edge-for-edge against the shared read-only `shared/graphlib.py`
  `strong_product` for all three product gate graphs).
- The v5 gate's non-abelian poset graphs `P3`, `P6`, `Pet` are handled in the
  candidate evaluators by the full Lovász theta SDP as the unique natural
  extension of the same functional family.

For a Hermitian circulant kernel `K(i,j)=h(i-j)` with `h(-d)=conj(h(d))`, the
Fourier symbol is real: `hat h(k)=Σ_d h(d) ω^{k·d} ∈ R`. It is **non-even** when
`hat h(k) ≠ hat h(-k)` for some `k` (equivalently `h(d)` is genuinely complex).
The Delsarte/Lovász dual LP over such symbols is

```
phi(G) = min_h  max_k [ hat h(k) + N·1_{k=0} ],
  h(0)=0,  supp(h) ⊆ S,  h(-d)=conj(h(d)),  N=|A|.
```

(`phi(Kbar_m)=m` follows from the same LP with `S=∅`.)

## 2. Proved kills (written proofs)

### K1 — Reflection/conjugation symmetrization (non-even Hermitian = real-even = theta)

Let `h_e(d) = Re h(d) = (h(d)+conj(h(d)))/2`. Since `h(-d)=conj h(d)`, `h_e` is
real, even and supported in `S` with `h_e(0)=0`, and

```
hat h_e(k) = (hat h(k) + hat h(-k))/2.
```

At `k=0` this equals `hat h(0)`; for `k≠0` it is an average of values of `hat h`.
Therefore `max_k(hat h_e(k)+N·1_{k=0}) ≤ max_k(hat h(k)+N·1_{k=0})`: every
non-even Hermitian symbol is dominated by its real-even part. Hence
`phi_non-even(G) = phi_real-even(G) = theta(G)` on every abelian Cayley graph.
Numerically, over all fourteen v5 gate graphs:

```
max |LP_non-even − LP_real-even| = 1.24e-14
max |LP_non-even − exact theta|  = 1.78e-15
```

The real/complex SDP agreement is also explicit: complex Hermitian
`X ⪰ 0` adds nothing because `Re(X)` is real PSD with the same trace, edge zeros
and objective; `max |SDP_complex − SDP_real| ≤ 6.3e-10` on `C5,C7,Cbar7,C5_sq`
(CLARABEL residuals in `output.json`).

### K2 — Pure magnetic (pure imaginary-odd) symbol gives only the trivial bound N

If `h(-d)=−h(d)=conj h(d)` (equivalently `u_d=0` in `h(d)=u_d+i v_d`), then
`hat h` is real, odd in `k`, and `hat h(0)=0`. The multiset `{hat h(k): k≠0}` is
symmetric under negation, so `max_{k≠0} hat h(k) ≥ 0` and the LP objective is at
least `N`. `h=0` attains `N`. Hence **`phi_sine(G)=N=|V(G)|`** on all abelian
Cayley graphs. Numerically this gives `C5=5, C7=7, Cbar7=7, C5^2=25, C7^2=49,
C7⊠Cbar7=49` (plus `Kbar_m=m`, `C4=4`, `C9=9`, `P3=3`, `P6=6`, `Pet=10`).
Phase scans confirm the picture: with `h(1)=r e^{iφ}` on `C7`, the LP value runs
from `theta(C7)=3.317667` at `φ=0 (mod π)` up to `7` at `φ=π/2`; on `Cbar7` the
2-phase grid `(φ2,φ3)` attains `theta(Cbar7)=2.109916` at real phases and `7` at
`(π/2,π/2)`.

### K3 — Non-Hermitian real symbols are not PSD kernels

If `h` is real non-even, then `K(i,j)=h(i-j)` satisfies `K ≠ K†`; "PSD" is not
defined for it, and every real quadratic form sees only `(K+K†)/2`, which erases
the entire antisymmetric/magnetic part. Explicit minimal witness on `Z7`:
`h(1)=1, h(-1)=0` gives

```
||K − K†||_F = √14 = 3.7416573867739413,
max |Im eigenvalue| = 0.9749279121818233,
hermitian-part min eigenvalue = −0.9009688679024191  (not PSD).
```

A genuinely PSD non-even Hermitian symbol exists — Fourier eigenvalues
`λ=(0,1,2,0,0,0,3)` give `K⪰0` with `max |Im h(d)| = 0.402518` and
`||K−K*||_F = 0` — but its real symmetrization has eigenvalues
`(λ_k+λ_{-k})/2 = (0, 0.5,0.5,1,1,1.5,1.5)` and the same domination as K1.

### K4 — Magnetic Peierls flux cannot beat theta on odd cycles, and the ratio bound is not submultiplicative

For an odd cycle `C_n` (`n≥5`), any Hermitian circulant weighted adjacency with
zero diagonal and first-neighbour entries `a ∈ C` (`a_{-1}=conj a`) has eigenvalues
`λ_k = 2|a| cos(2πk/n + arg a)`. In the valid regime `λ_0 > m:=min_{k≠0} λ_k`, the
`n` equally spaced angles force `max_k cos ≥ cos(π/n)` and the global minimum
to be `m ≤ −2|a|cos(π/n)`; also `λ_0=2Re(a) ≤ 2|a|`. Therefore the circulant
ratio bound obeys

```
B = n(−m)/(λ_0 − m) ≥ n cos(π/n)/(1+cos(π/n)) = theta(C_n),
```

with equality at `a>0` real (zero flux). A 2001-point flux scan confirms
`min_φ B(C7)=theta(C7)` at `φ=0` and `min_φ B(C5)=√5` at `φ=0`
(`output.json: magnetic_flux_ratio`). On products the same bound is not
submultiplicative: `B(C5^2)=6.5737865167 > 5`, `B(C7^2)=14.6315606023 > 11.0069156990`,
`B(C7⊠Cbar7)=12.9131386325 > 8.3533350737`.

### K5 — Gauge/character twists

Constant-phase gauge twists `K → D K D*` are unitary conjugations: they preserve
Hermiticity, PSD and the spectrum. The explicit check on `C7` confirms
`A_φ` and `A_{φ+2π/7}` have identical sorted spectra (error `<1e-14`), and the
character twist `h'(d)=h(d)e^{2πi m d/n}` maps `hat h'(k)=hat h(k+m)` with error
`<1e-13`. Because the Delsarte LP minimizes over the entire Hermitian symbol
class, these twists cannot lower its optimum.

### Product closure (explicit)

For θ (and hence for the non-even Hermitian LP = θ), if `X_G, X_H` are feasible
theta SDP matrices, then `X_G ⊗ X_H` is feasible for `G⊠H`: trace 1, PSD, and
every edge entry vanishes because at least one tensor factor is an edge-zero
entry. Numerically on the three product gate graphs the Kronecker product of
CLARABEL optima has

```
min eigenvalue ≥ −3.8e-10,  max edge entry ≤ 3.6e-16,  trace = 1 ± 1e-13,
objective − product_of_factors ≤ 8.9e-16.
```

The pure-sine functional `N=|V|` is multiplicative (`N(G⊠H)=N(G)N(H)`), so it
passes all Gate-1 submultiplicativity checks (25=25, 49=49, 49=49) but fails
Gate 3 at C7. The asymmetric mode-weighted and magnetic-ratio candidates fail
submultiplicativity outright (numbers above).

## 3. Asymmetric mode-weighted kill record

Weighting modes asymmetrically, `w_k = 1 + 0.2·(1/d) Σ_t sin(2πk_t/n_t)`,
breaks reflection symmetry at the level of the dual norm. At `beta=0.2` the LP
emits `C5=2.218880`, `C7=3.304478` (indeed below `vartheta(C7)` by `0.013189`),
`Cbar7=2.067290`, `C5^2=4.980798`, `C7^2=10.985052`, `C7⊠Cbar7=7.163190`.
It still fails: Gate 2 (`C5<√5`), Gate 3 Cbar7 (`2.067290 < 2.109916`),
complement duality (`C7·Cbar7=6.831313 < 7`) and all three Gate-1
submultiplicativity inequalities (excesses `+0.057371, +0.065477, +0.331876`).
This is the cleanest demonstration that an asymmetric Fourier weight can produce
a sub-vartheta C7 number only by destroying valid submultiplicative upper-bound
structure.

## 4. Shared v5 gate results

Every candidate directory contains `manifest.json`, self-contained `evaluate.py`
(14 keys), captured `output.json`, and `gate_result.json` produced by
`checks/verify_candidate.py` (v5, 60 s timeout). All four **fail**.

| candidate_id | C5 | C7 | Cbar7 | C5_sq | C7_sq | C7⊠Cbar7 | v5 result |
|---|---:|---:|---:|---:|---:|---:|---|
| `P2-W11-NONEVEN-HERMITIAN-DELSARTE` | 2.2360679775 | 3.3176672074 | 2.1099162642 | 4.999999999999998 | 11.0069156990 | 7.000000000000001 | FAIL: `gate3.C7_below_vartheta`, `gate3.Cbar7_above_vartheta` (margins 0 and +4.4e-16 < 1e-9) |
| `P2-W11-PURE-MAGNETIC-SINE` | 5 | 7 | 7 | 25 | 49 | 49 | FAIL: `gate3.C7_below_vartheta` only |
| `P2-W11-ASYMMETRIC-MODE-WEIGHTED` | 2.2188797088 | 3.3044780422 | 2.0672897127 | 4.9807981724 | 10.9850521670 | 7.1631896841 | FAIL: gate0 C5_sq, all 3 submult, Gate2, Gate3 Cbar7, complement duality |
| `P2-W11-MAGNETIC-PEIERLS-RATIO` | 2.2360679775 | 3.3176672074 | 2.5178339332 | 6.5737865167 | 14.6315606023 | 12.9131386325 | FAIL: all 3 submult, `gate3.C7_below_vartheta` (margin 0) |

Gate exit codes were 2 (formal failure), evaluator exit codes 0, runtimes
2.8–4.6 s each. `C7` values equal to `vartheta(C7)` within `1e-15` are rounding
equalities, not separations, and are recorded as exact-margin kills.

## 5. Prior-art placement (Buckets 1–28)

- **Bucket 3** (Hilbert-space / PSD / orthogonal rep): non-symmetric ℓ2 norms and
  numerical radius already symmetrize via `(M+M†)/2` to `vartheta`.
- **Bucket 10** (non-self-dual matrix cones): the optimal `X_th` is entrywise
  nonnegative; Delsarte LP = `vartheta'` = `vartheta`.
- **Buckets 9, 17, 21** (Fourier hypercontractivity, single-kernel/Bohr, Parseval
  water-filling): Fourier-only bounds cannot separate the flat spectrum.
- **Stage 34/35 Phase-Erasure Lemma** (`research/05_exact_theta_stages/stage34_k2_hoc_spectral/STAGE34_REPORT.md`,
  `.../stage35_chiral_flux_sos_exact/STAGE35_REPORT.md`, `.../00_ADVERSARIAL_DIRECTION_AUDIT.md`):
  every 2-point Hermitian PSD matrix relaxes by `Re(M)`, erasing all magnetic
  phases; only ≥3-body or non-convex holonomy could evade it.
- **Stage 17 flat U(1) holonomy** (`research/02_discovery_stages/stage17/round1/holonomy_r1.md`):
  the curved-space 1-form bundle Lovász functional gave `C7=3.25`, `C7^c=2.0`
  and died on complement duality (`6.5<7`), submultiplicativity, and
  `H^1_inv(Ind(C7^2))=0`.
- **Curvature-asymmetry campaign** (`research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/README.md`):
  no convex-corner / odd-hole / biclique-cover / complement-reflection candidate
  survived Gate 1 + W32.3.

This worker adds the explicit Fourier-symbol kill records with minimal witnesses
and confirms them under the v5 14-key gate; no candidate enters the pool.

## 6. Files

- `script.py` — self-contained deterministic computation; emits `output.json`.
- `output.json` — all exact numbers, witnesses, phase/flux scans, product checks,
  extended poset values (`P3,C4,P6,C9,Pet`) and `v5_candidate_extended_values`.
- `submission.json` — machine-readable summary.
- `candidates/<CANDIDATE_ID>/` — `manifest.json`, `evaluate.py`, `output.json`,
  `gate_result.json` for the four killed candidates listed above.

Reproduce (from repo root):

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  checks/verify_candidate.py \
  --manifest runs/round1/pod2_vrana/agents/p2-w11/candidates/P2-W11-NONEVEN-HERMITIAN-DELSARTE/manifest.json \
  --json-out runs/round1/pod2_vrana/agents/p2-w11/candidates/P2-W11-NONEVEN-HERMITIAN-DELSARTE/gate_result.json
```

## 7. Falsifier & blockers

- Falsifier of K1: exhibit a gate graph where the non-even Hermitian Delsarte LP
  differs from the real-even LP or from `vartheta` by `>1e-9`, or a runnable
  v5-gate pass with C7 `< vartheta(C7)-1e-9` and Cbar7 `> vartheta(Cbar7)+1e-9`.
- Falsifier of K4: any Hermitian circulant magnetic weighted adjacency on `C5`
  or `C7` with ratio bound strictly below `theta(C_n)`.
- No blockers; no outside-directory writes; no commits/pushes; no `__pycache__`.
