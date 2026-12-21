# P2-W16 — Fraction-graph / circulant-limit perturbations of θ and the dual corner

- **Agent:** `p2-w16` (Pod 2 `pod2_vrana`, subteam `graph_limits`)
- **Status:** **killed** — no survivor; no candidate passed the shared gate. Corridor unchanged:
  `3.258840066218353 <= Θ(C7) <= vartheta(C7) = 3.3176672073940954`.
- **Artifacts:** `script.py`, `output.json` (full captured data), `README.md`, `submission.json`,
  `candidates/P2-W16-FRACLIMIT/` and `candidates/P2-W16-WBLOWUP/` (each with `manifest.json`,
  `evaluate.py`, `output.json`, `gate_result.json`, gate version `2026-12-20-v5`).
- **Reproduce:** from `agents/p2-w16/`:
  `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`
  (≈12 s, writes `output.json`; scratch-free, deterministic). Candidate gates were run from the
  campaign root with the exact command in the assignment.

## 1. Question and method

Replacing `C7` by finite **fraction graphs** `E_{p/q} = C_p^{q-1}` (vertices `Z_p`, adjacency iff
cyclic distance `< q`) or by **weighted blow-ups** `C7[Kbar_w]` with unequal orbit weights, can a
parameter built from `θ` of the approximants enter the target window
`φ(C7) < vartheta(C7) = 3.3176672073940954`, `φ(Cbar7) > 1 + sec(π/7) = 2.1099162641747427`,
while satisfying the Species-2 gate? Prior work: de Boer–Buys–Zuiddam arXiv:2404.16763v2
(asymptotic spectrum distance, fraction-graph sequence to `C7`, no new `C7` bound), Vrana
arXiv:1903.01857 (co-homomorphism monotonicity, corner axioms), Buys–Polak–Zuiddam
arXiv:2506.14654 (fraction graphs), and the repository curvature-asymmetry campaign
(`research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/README.md` and
`notes/literature.md`).

**Circulant θ LP.** For a circulant graph on `Z_N` with symmetric connection distances `S`,
averaging any optimal θ-SDP matrix over the cyclic automorphism group gives a real symmetric
circulant `X = F diag(λ) F*`; the SDP reduces to the exact LP
`max N λ_0` s.t. `λ_j = λ_{N-j} ≥ 0`, `Σ_j λ_j = 1`, and
`Σ_j λ_j cos(2π j d/N) = 0` for all `d ∈ S`. `script.py` solves this LP with HiGHS and
cross-checks against the full CLARABEL SDP on `E_{7/2}, E_{10/3}, E_{14/4}, E_{21/6}`
(differences `≤ 9.7e-9`; LP dual violations `≤ 6.3e-15`, primal residuals `≤ 1e-15`).

## 2. Main result: exact-ratio fraction covers collapse to θ with zero residual asymmetry

Let `E_k := E_{7k/2k} = C_{7k}^{2k-1}` (`N=7k` vertices, connection distances `1,...,2k-1`).
The exact-ratio sequence `E_k → C7` (de Boer–Buys–Zuiddam) is the natural circulant cover of `C7`.

**Theorem-like collapse (computer-assisted + written lift).**
For every `k ≥ 1`,
`θ(E_{7k/2k}) = θ(C7)` and `θ(\overline{E_{7k/2k}}) = 7k/θ(C7) = k·θ(\overline{C7})`.
Equivalently, after normalising the complement value by `k` (the cover multiplicity),
`(θ(E_k), θ(\bar E_k)/k) = (vartheta(C7), vartheta(\bar C7))` with product exactly `7`.

Evidence in `output.json → exact_ratio_collapse` for `k = 1..8` (`N = 7..56`):

- `max_k |θ(E_k) − vartheta(C7)| = 1.47e-14` (LP primal/dual gap residual).
- **Explicit primal lift certificate:** if `λ^(C7)` is the optimal Fourier weight vector of `C7`
  (`λ_0 = 0.47395246…`, `λ_3 = λ_4 = 0.26302377…`, zero otherwise), then
  `λ^(k)_j := λ^(C7)_{j mod 7}/k` (`j = 0..7k−1`) is feasible for the `E_k` LP:
  `|Σ_j λ^(k)_j − 1|` and edge residuals `≤ 1.84e-15`, objective `7k·λ^(k)_0 = θ(C7)`.
  (This proves the lower bound `θ(E_k) ≥ θ(C7)` rigorously up to the algebraic input `λ^(C7)`;
  the matching upper bound is the certified LP dual solution with violation `≤ 1.0e-13`.)
- `(θ(\bar E_k)/k) − vartheta(\bar C7)` lies in `[−2.2e-15, +4.9e-15]`.
- `θ(E_k)·θ(\bar E_k) = 7k` exactly (Marton identity for vertex-transitive graphs), checked to
  `≤ 1e-12` for every `k`.

**Consequence.** Any spectral point `f` (in particular `θ`) is continuous in the asymptotic
spectrum distance, so `f(E_k) → f(C7)`; for `θ` this is manifest: the limit is the Lovász point
itself, with **zero** residual asymmetry. There is no new point here.

**Non-exact approximants.** For `p/q = 7/2 ∓ 1/(2q)` (`q` odd) the LP values converge to
`vartheta(C7)` from below/above: at `q=101`, `θ(E_{353/101}) = 3.3056408` (`−0.01203`) and
`θ(E_{354/101}) = 3.3191381` (`+0.00147`); at `q=31`, `3.2896479` / `3.3243589`. The limit as
`p/q → 7/2` (with `p → ∞`) is `vartheta(C7)`; no limiting asymmetry survives.

**Finite-approximant pairs can look like the window — but do not transfer.** Using
`θ(\bar E_{p/q}) = p/θ(E_{p/q})` and normalising by `p/7`, the pair is
`(x, 7/x)`. For `E_{45/13}`: `x = θ(E_{45/13}) = 3.2653472227 ∈ (3.2588407547, vartheta(C7))` and
`7/x = 2.1437230171 > vartheta(\bar C7)`. Seven further approximants (`E_{52/15}` …
`E_{251/71}` in `output.json → window_pairs.inside_corridor`) also lie in the target window and
above the certified `Θ(C7)` lower checkpoint. They are different graphs (fractional cycle
length `2p/q = 6.923… ≠ 7`); `θ` on a finite approximant does not pin `θ(C7)`. Any transfer
taking `p/q → 7/2` converges back to `vartheta(C7)`, and values below
`3.2588407547461085` (e.g. `E_{38/11}` gives `3.2586555031`) cannot be spectral-point values at
`C7` because they violate the certified lower bound. **This is the residual-asymmetry kill:**
the finite window entries are resolution artefacts of `p/q < 7/2`, not a spectral point.

## 3. Weighted blow-ups with unequal orbit weights

Let `B_w = C7[Kbar_w]`: independent parts of sizes `w_i`, complete bipartite between adjacent
`C7` parts. Mean-orbit-weight-renormalised value `R(w) = θ(B_w)/(W/7)` with `W = Σ w_i`.

- **Exhaustive binary search:** all `128` weight vectors `w ∈ {1,2}^7` were solved by the
  primal θ-SDP (`output.json → weighted_blowups.binary_weights_exhaustive`; 3.2 s).
  `min_w R(w) = 3.3176672104` attained at `w = (1,1,1,1,1,1,1)` (uniform); the only other
  near-equality is the uniform `w = (2,…,2)`. **Zero** of 128 vectors satisfy
  `R(w) < vartheta(C7) − 1e-7`. The smallest non-uniform integer blow-up `w = (2,1,1,1,1,1,1)`
  gives `θ(B_w) = 4.000000067`, `R(w) = 3.5 > vartheta(C7)` (excess `+0.1823328`).
- **Complement stays put:** for the selected unequal patterns,
  `θ(\overline{B_w}) = 2.1099163… = vartheta(\bar C7)` within SDP tolerance `≤ 3.1e-7`
  (`\overline{B_w} = \bar C7[K_w]`, a clique blow-up); the C7 side rises, so no window entry.
- **Claim status:** numerical SDP observation (128 binary + selected 3-valued weights), not a
  proof that `w = 1` is the global minimiser over all real weights. No counterexample was found;
  the unequal-weight direction moves `φ(C7)` up, the wrong way.

## 4. Candidate ledger (shared gate `2026-12-20-v5`, 14 Species-2 keys)

| Candidate | Formula | Gate result | Failing checks / smallest falsifying witness |
|---|---|---|---|
| `P2-W16-FRACLIMIT` | `φ(G)=lim_k θ(G⊠E_k)/θ(E_k) = θ(G)` | **FAIL** (`exit 2`) | `gate3.C7_below_vartheta` margin `0.0`; `gate3.Cbar7_above_vartheta` margin `0.0` (strict margin required `1e-9`). Witness: `C7` with `φ=θ=3.317667207394096` exactly equals `vartheta` (float-identical expression; rounding-equality kill, not a survivor); `E_2=E_{14/4}` lift residual `4.2e-16`. All 14 keys emitted; extra keys `P3=2`, `C4=2`, `P6=3`, `C9=θ(C9)=4.3600895814`, `Pet=4` pass the gate-0 lower bounds. |
| `P2-W16-WBLOWUP` | `φ(G)= n·θ(G[Kbar_(2,1,…,1)])/(n+1)` | **FAIL** (`exit 2`) | Only `gate3.C7_below_vartheta`: value `3.5000000588`, margin `−0.1823328514`. Smallest witness: `C7` with one vertex doubled (`W=8`), `θ(B_w)=4`, `φ(C7)=3.5`. All Gate-1 product/normalisation checks, Gate 2 (`C5=2.5`), `Cbar7` (`2.625`) and complement product (`9.1875≥7`) pass. All 14 keys emitted; extra keys `P3=2.2499998382`, `C4=2.3999998364`, `P6=3.4285714475`, `C9=4.5000001735`, `Pet=4.5454544962` pass the gate-0 lower bounds. |

Both candidate manifests have `source.agent=p2-w16`, `source.pod=pod2_vrana`, and all fourteen
gate-v5 Species-2 key values come from self-contained evaluators (latest verifier runtimes:
`2.62 s` and `12.19 s`, well under 60 s). The refrozen v5 checks added `P3>=2, C4>=2, P6>=3,
C9>=4, Pet>=4`; both candidates pass those and all other non-Gate-3 checks, failing only the
listed strict Gate-3 inequalities. Neither candidate enters the pool.

**Prior-art control (not a new candidate).** The dual-corner reflection mixture
`F_t=(1-t)log θ(G)+t log θ(\bar G)` (`t=0.01`: `C7=3.3026849250`, `Cbar7=2.1194876771`,
product `7`, enters the scalar window) was known killed in the curvature-asymmetry campaign:
`φ_t(Kbar_2)=2^{1-t}=1.986185<2` and `φ_t(P6)=3^{1-t}2^t=2.987861<3`. `script.py → reflection_control`
reproduces it only as a calibration/duplicate check; it is not submitted as a candidate.
No fraction-graph renormalisation cures this: `Kbar_2` and `P6` are perfect graphs on which every
spectral point is pinned to `α`, while any nontrivial reflection tilt moves those values.

## 5. What is proved vs numerical vs killed

- **Proved / exact algebra:** θ is strong-product multiplicative (`θ(G⊠H)=θ(G)θ(H)`); θ is
  co-homomorphism monotone; for vertex-transitive `H`, `θ(H)θ(\bar H)=|V(H)|`; the Fourier LP
  reduction for circulant θ. The explicit lift gives `θ(E_k) ≥ θ(C7)` for all `k ≥ 1`
  (numerically checked `k=1..8`), with dual certificates establishing equality to LP precision.
- **Numerical (high-precision LP/SDP with residuals recorded):** `θ(E_{7k/2k}) = θ(C7)` for
  `k=1..8`; convergence from both sides; the 128-pattern weighted blow-up search; SDP gate values.
- **Killed:** the fraction-limit perturbation (`FRACLIMIT`: exact collapse to θ, strict margin 0);
  the unequal-weight blow-up perturbation (`WBLOWUP`: `φ(C7)=3.5 > vartheta`, margin
  `−0.18233`); the prior reflection mixture (duplicate, fails `Kbar_2`/`P6`).
- **No corridor movement**, no spectral point below `vartheta(C7)`, no Lean claim.
- **Closed-bucket check:** closest Buckets **3** (Hilbert/PSD θ) and **10** (non-self-dual matrix
  cones); this work is a perturbation audit of θ, not a new PSD cone, and is killed rather than
  claiming to break any closed assumption. No other pod's files were read; all writes are inside
  `agents/p2-w16/`.
