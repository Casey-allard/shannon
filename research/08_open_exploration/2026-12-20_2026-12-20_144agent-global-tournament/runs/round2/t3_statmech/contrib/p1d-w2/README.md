# p1d-w2 — Round 2 T-3: entropy mechanisms with signed cancellation vs Θ(C7)

**Agent:** `p1d-w2` · **pod:** `pod1_transplant` · **subteam:** `statistical_mechanics` · **workstream:** T-3 (ORD-6)
**Write directory (only):** `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t3_statmech/contrib/p1d-w2/`
**Status:** `killed` — all fresh entropy candidates fail the current shared gate; **no survivor, no all-d proof, no corridor movement**.

## 0. One-screen verdict

I audited entropy-based routes (positive/annealed hard-core, signed/alternating Shearer, Rényi/Sibson/Tsallis/negative-order, Körner/graph entropy, signed/complex Gibbs, Möbius-inverted/Ursell, belief-propagation/loop correction) against the closed Bucket 1–28 assumptions from Round 1 / SYNC_01, and ran three concrete quantitative entropy-inspired candidates on all 14 v7 gate graphs:

| candidate | C5 | C7 | Cbar7 | v7 gate result |
|---|---:|---:|---:|---|
| `T3-P1D-W2-ANNEALED-ENTROPY-500` | 2.2592982032 | 3.3137617247 | 2.3134403153 | **FAIL** (6 failed checks, v7) |
| `T3-P1D-W2-TSALLIS-QLOG-Q2-L100` | 1.0100810085 | 1.0101008686 | 1.0100867232 | **FAIL** (19 failed checks, v7) |
| `T3-P1D-W2-SIGNED-IE-R2-L2` | 8.2431739835 | 12.5427900616 | 15.1737942334 | **FAIL** (5 failed checks, v7) |

All candidates were rerun under the current gate (`GATE_VERSION 2026-12-20-v7`, updated mid-run from v6); every `gate_result.json` records `gate_version: "2026-12-20-v7"` and `passed: false` (gate exit code 2). No candidate enters the pool.

**Exact no-go for the whole positive annealed family:** for every `λ>1`, `Z(Cbar7,λ)=1+7λ+7λ² > 1+5λ+5λ²=Z(C5,λ)`; because `x↦ln x / ln λ` is strictly increasing, `φ_λ(Cbar7)>φ_λ(C5)` — Gate 0 monotonicity `Cbar7≤C5` fails for **all** `λ>1`. The same exact argument kills every Tsallis `q`-log deformation (`q≠1`) for all `q,λ>1`. Moreover the windows for `C7<θ` and `C7_sq≤C7²` are disjoint: numerical crossings `λ(C7=θ)=463.6771` vs `λ(C7_sq/C7²=1)=182.6849`; `λ(C5_sq/C5²=1)=66.1585`; `λ(C5=√5)=918.0950`. At the chosen `λ=500`, `C7<θ`, `C5≥√5` and `Cbar7>θ_comp` all pass, but Gate 0 monotonicity and both `C5_sq`, `C7_sq` submultiplicativity fail. Signed truncations do not rescue positivity: `r=1` yields negative `Z` (no real entropy) and `r=2` overestimates `Z` (C7: true `Z=127` vs truncated `5967`) and fails Gate 3 at `C7=12.5428≫θ`.

## 1. Inputs / prior art consulted

Read first: `ROUND2_BRIEF.md`; current `checks/verify_candidate.py` (v7; v6 inspected earlier the same session); `SYNC_01.md`; `MASTER_OBSTRUCTION_MAP_APPEND_01.md` (entropy/kill entries). Round-1 artifacts frozen and not modified (own Round-1 `README.md`/`output.json` only read as reference).

Targeted prior-art reads:
- `research/08_open_exploration/2026-12-18_founding_lab/seats/entropy.md` L1–108 (Körner/graph entropy, Rényi/Sibson, SDPI/EPI, difference entropy, W32.3 filter).
- `research/02_discovery_stages/stage14/seminar/pos1_ub_corner.md` L74–103 (signed clique-complex covers collapse to α; odd-cycle credit fails C5²; Shearer roots).
- `research/02_discovery_stages/stage14/seminar/pos2_ub_corner.md` L11–34 (non-quadratic Tsallis/Rényi corners, Lozanovskii interpolation, rank-discrepancy).
- `research/02_discovery_stages/stage15/seminar/pos2_ub_class6.md` L20–51 (Gibbs/Helmholtz free-energy minimax, Tsallis-2, Rényi-2, boundary-slope kill).
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle15/sift/cycle15_sift.md` L9–33 (Körner entropy exact values, MKS splitting, α*=3.5).
- `research/05_exact_theta_stages/stage38_full_frontier_attack/phase0_blackboard/00_HISTORY_CHECK_STAGE38.md` Door 7 (L109–135, high-fugacity chiral Lee–Yang / Guerra–AS2–1RSB is the only unsealed direction; no low-fugacity expansion).

Archive searches run on wick: `"Renyi entropy"`, `"Tsallis entropy"`, `"Korner entropy"`, `"graph entropy"`, `"Mobius entropy"`, `"belief propagation loop correction"`, `"loop calculus"`, `"signed Shearer"`, `"negative-order entropy"`, `"complex Gibbs measure"`, `"alternating Shearer"` (all 8 diagnostic hits each; no new unsealed entropy theorem found). No other pod's Round-2 outputs read.

## 2. Exact computation: all 14 v7 graphs

Command (from workspace root):
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t3_statmech/contrib/p1d-w2/script.py \
  --json-out research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t3_statmech/contrib/p1d-w2/output.json
```
Exit 0, ~0.2 s runtime, pure stdlib + numpy; no `__pycache__`, no binaries. Exact independence polynomials by brute force for `n≤10` and exact transfer matrices for the 49-vertex products; spectra by `numpy.linalg.eigvalsh`.

| key | n | m | α | independence polynomial (ascending) | Z(1) | λ_min | λ_max |
|---|---:|---:|---:|---|---:|---:|---:|
| Kbar_2 | 2 | 0 | 2 | `[1,2,1]` | 4 | 0 | 0 |
| Kbar_3 | 3 | 0 | 3 | `[1,3,3,1]` | 8 | 0 | 0 |
| Kbar_4 | 4 | 0 | 4 | `[1,4,6,4,1]` | 16 | 0 | 0 |
| P3 | 3 | 2 | 2 | `[1,3,1]` | 5 | −1.414214 | 1.414214 |
| C4 | 4 | 4 | 2 | `[1,4,2]` | 7 | −2 | 2 |
| P6 | 6 | 5 | 3 | `[1,6,10,4]` | 21 | −1.801938 | 1.801938 |
| C9 | 9 | 9 | 4 | `[1,9,27,30,9]` | 76 | −1.879385 | 2 |
| Pet | 10 | 15 | 4 | `[1,10,30,30,5]` | 76 | −2 | 3 |
| C5 | 5 | 5 | 2 | `[1,5,5]` | 11 | −1.618034 | 2 |
| C7 | 7 | 7 | 3 | `[1,7,14,7]` | 29 | −1.801938 | 2 |
| Cbar7 | 7 | 14 | 2 | `[1,7,7]` | 15 | −2.246980 | 4 |
| C5_sq | 25 | 100 | 5 | `[1,25,200,600,575,10]` | 1411 | −2.854102 | 8 |
| C7_sq | 49 | 196 | 10 | `[1,49,980,10388,63553,229908,486668,576856,346381,81095,980]` | 1,796,859 | −3.405813 | 8 |
| C7_x_Cbar7 | 49 | 343 | 7 | `[1,49,833,6027,19257,25823,11515,14]` | 63,519 | −5.009689 | 14 |

Exactness cross-checks (all true): `C5_sq` matches archived `[1,25,200,600,575,10]`; `C7_sq` matches the Round-1 exact transfer polynomial; `C7_x_Cbar7` has degree 7, `i_7=14`; all coefficients positive integers. Full 14-term adjacency spectra and exact integers are in `output.json` (`graphs`, `polynomial_checks`).

## 3. Candidate A — positive annealed hard-core entropy (`T3-P1D-W2-ANNEALED-ENTROPY-500`)

Definition: `Z_G(λ)=Σ_k i_k(G) λ^k`, `φ_λ(G)=ln Z_G(λ)/ln λ`, evaluated at `λ=500`. All 14 values (exact integer `Z` values in `output.json` / candidate `output.json`):

| key | φ_500 | key | φ_500 |
|---|---:|---|---:|
| Kbar_2 | 2.0006430020 | C7 | **3.3137617247** |
| Kbar_3 | 3.0009645030 | Cbar7 | 2.3134403153 |
| Kbar_4 | 4.0012860040 | C5_sq | 5.3880622602 |
| P3 | 2.0009632221 | C7_sq | 11.1331235998 |
| C4 | 2.1121778208 | C7_x_Cbar7 | 7.5816164141 |
| P6 | 3.2238737910 | C5 | 2.2592982032 |
| C9 | 4.3546291276 | Pet | 4.2608998329 |

**v7 gate result:** `passed: false`, exit code 2, **6 failed checks**:
`gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq`.
Passes Gate 2 `C5≥√5`, Gate 3 `C7<θ−margin` (margin `0.00390548`), `Cbar7>θ_comp+margin` (`+0.203524`), complement duality (`7.6659≥7`), all `Kbar_m≥m`, all known α anchors.

**Parameter-window kill (all λ>1):**
- Exact: `Z(Cbar7,λ)−Z(C5,λ)=2λ+2λ²>0`; `ln(·)/ln λ` strictly increasing ⇒ `φ_λ(Cbar7)>φ_λ(C5)` for every `λ>1` ⇒ **Gate 0 monotonicity fails for every λ**. Empty feasible window already from this single exact inequality.
- Numerical crossings (bisection on the exact integer polynomials): `λ(C7=θ)=463.67712334`; `λ(C7_sq=C7²)=182.68493485`; `λ(C5=√5)=918.09500021`; `λ(C5_sq=C5²)=66.15852165`; `λ(C7=3.2588400662)=1848.23862518`; `λ(Cbar7=θ_comp)=4.8816×10^7`. Thus `C7<θ` needs `λ>463.677` while `C7_sq≤C7²` needs `λ<182.685`, and `C5_sq≤C5²` needs `λ<66.159`; disjoint windows.
- At `λ=100`: `C5_sq/C5²=1.012515>1`, `Cbar7>C5`, `C7=3.426870>θ`; at `λ=1000`: `C5=2.233135<√5`, `C7=3.281989`, `C7_sq/C7²=1.022020`, `Cbar7>C5`; at `λ=500` the two submultiplicativity failures are the decisive Gate-1 kills. Full scan at `λ=1.01,1.1,2,5,10,100,180,500,1000,5000,100000` is in `output.json`.

## 4. Candidate B — Tsallis `q`-logarithm deformation (`T3-P1D-W2-TSALLIS-QLOG-Q2-L100`)

Definition: `log_q(x)=(x^{1−q}−1)/(1−q)` (`q≠1`), `φ_{q,λ}(G)=log_q(Z_G(λ))/log_q(λ)`, evaluated at `q=2, λ=100`. Values on 14 graphs are in `candidates/tsallis_qlog_q2_l100/output.json` (≈1.0100–1.0101; e.g. `C5=1.0100810085`, `C7=1.0101008686`, `Cbar7=1.0100867232`, `Kbar_2=1.0100019903`).

**v7 gate result:** `passed: false`, exit code 2, **19 failed checks**: 9 known-lower-bound anchors (`C5_sq,C7,C7_sq,C7_x_Cbar7,P3,C4,P6,C9,Pet`), 4 monotonicities (`Cbar7_le_C5,P3_le_Kbar_2,C4_le_Kbar_2,P6_le_Kbar_3`), 3 validity anchors (`Kbar_2,Kbar_3,Kbar_4`), `gate2.C5`, `gate3.Cbar7_above_vartheta`, `complement_duality.C7_Cbar7`.

**All-(q,λ) exact obstruction:** for every `q≠1` and every `λ>1`, `log_q` is strictly increasing on `(0,∞)` and `Z(Cbar7,λ)>Z(C5,λ)` ⇒ `φ_{q,λ}(Cbar7)>φ_{q,λ}(C5)`; Gate 0 monotonicity fails for all parameter values. For `q>1`, `log_q` is bounded, so `φ(Kbar_m)→1/(1−λ^{1−q})` independent of `m` and cannot satisfy `Kbar_m≥m` for all `m` (at `q=2,λ=100`, `φ(Kbar_2)=1.010002<2`); for `q<1`, the deformation blows up and fails `C7<θ` and submultiplicativity (scan `q∈{0.5,2,3}`, `λ∈{10,100,1000}` in `output.json`).

## 5. Candidate C — signed / Möbius-truncated edge inclusion–exclusion entropy (`T3-P1D-W2-SIGNED-IE-R2-L2`)

Definition: edge inclusion–exclusion gives the exact identity
`Z_G(λ)=Σ_{A⊆E} (−1)^{|A|} λ^{|V(A)|}(1+λ)^{n−|V(A)|}`.
Truncate at `r` edges: `Z_G^(r)(λ)=Σ_{|A|≤r} (−1)^{|A|} λ^{|V(A)|}(1+λ)^{n−|V(A)|}`, and set `φ^(r)_λ(G)=ln Z_G^(r)(λ)/ln λ` when positive. Evaluated at `r=2, λ=2` (it genuinely includes signed cancellation beyond the positive hard-core sum).

Values (all 14): `Kbar_2=3.169925`, `Kbar_3=4.754888`, `Kbar_4=6.339850`, `P3=3.459432`, `C4=6.022368`, `P6=9.709084`, `C9=16.586591`, `Pet=20.022515`, `C5=8.243174`, `C7=12.542790`, `Cbar7=15.173794`, `C5_sq=49.594843`, `C7_sq=89.564109`, `C7_x_Cbar7=91.198769`. Exact truncated integers `Z^(2)` are in `candidates/signed_ie_r2_l2/output.json`.

**v7 gate result:** `passed: false`, exit code 2, **5 failed checks**:
`gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate3.C7_below_vartheta`.
It passes C5, Cbar7 anchors, all Kbar, all submultiplicativity and complement duality, but fails C7<θ (`12.54279≫3.31767`) and monotonicity.

**Signed-cancellation kill:** at `r=1`, `Z_G^(1)(λ)=(1+λ)^{n−2}[(1+λ)^2−|E|λ^2]` is **negative** on every graph with ≥3 edges (at `λ=2`: `C5=−297`, `C7=−4617`, `Cbar7=−11421`, `C5_sq`, `C7_sq`, `C7_x_Cbar7` also negative; explicit table for `λ=1.1,2,5` in `output.json`). Negative `Z` has no real logarithm, so no real entropy/Gibbs probability exists. At `r=2,λ=2`, the truncation overestimates massively: true `Z(C7,2)=127` vs truncated `5967`; signed Bonferroni truncations alternate without yielding an upper bound in the required direction.

## 6. Entropy-route ledger and closed Bucket 1–28 assumptions

| route | what it gives / prior verdict | closed bucket / exact assumption hit | signed assumption that would have to break |
|---|---|---|---|
| positive hard-core Gibbs/annealed entropy `ln Z/ln λ` | Candidate A: monotonicity fails ∀λ; windows disjoint; all-d d-th-root limit is Θ itself (Round 1) | **Bucket 7** entropic/tree-locality; F19-C1 no extensive pressure; Round-1 `(ln Z)^{1/d}→Θ` | already positive; must leave low-fugacity analyticity / extensivity (Door 7) |
| signed / alternating Shearer, signed clique covers | Stage 14 Thm U2: unrestricted signed clique LP collapses exactly to α (unsound on C5²); odd-cycle credit fails C5² (`4.93<5`); our r=1 IE negative | **Bucket 1** nonnegative cover → fractional clique cover 3.5; **Bucket 7** | negative weights destroy subadditivity/concavity `H(X)≤ΣwH(X_C)`; need a new nonnegative signed-weight entropy theorem |
| Rényi / Sibson / Tsallis / negative-order | entropy-scout: every Renyi order of symmetric channel gives `2.5, 3.5`; Tsallis/Rényi corners killed Stage 14/15; q-log fails ∀q | **Bucket 9** Rényi continuum `ϑ_α≥ϑ`; **Bucket 14** (q-log candidate) | α<0/nonconcave: concavity and Kbar anchors fail; no order returns `C5=√5` and `C7<θ` |
| Körner / graph entropy / Marton relative entropy | `exp(max_P H(G,P))=χ_f(G)=7/3<α(C7)` (not upper, nonmultiplicative); complement `=α*=`fractional clique cover `7/2=3.5`; θ-corner relative entropy `=ϑ` exactly | **Bucket 7** entropic + **Bucket 1**; cycle15 S15.1 | entropy is submodular/nonnegative; only θ-corner recovers ϑ, no strict gain |
| signed/complex Gibbs measures, chiral Lee–Yang | `|Z_G(z)|≤Z_G(|z|)` gives wrong direction for upper bound; zeros make ln undefined; low-fugacity LY-Blindness; high-fugacity chiral only Door 7 open | **Bucket 28** Lee–Yang/chiral flux; **Bucket 3** positivity; cycle29 radius collapse | positivity/analyticity: need high-fugacity `z=Ω(1)` nonperturbative global observable |
| Möbius-inverted entropy / Ursell cumulants / free cumulants | W1-OPALG-03: `p1,p2` multiplicative, `κ_4(C5²)=−25/16<0`, p3/p4 positivity refuted; Round-1 radius `0.263,0.0732,0.0212`; alternating truncations not bounds | **Bucket 3** PSD positivity + **Bucket 28** independence roots; W1-OPALG-03 | cumulant positivity fails; need a summable positive-definite (PSD) cumulant functional |
| belief propagation / loop-corrected / Kikuchi / 1RSB cavity | Bethe/Kikuchi `~(7/3)^d`/`1.75^d` (underestimates Θ); loop series alternating, converges only dilute; 1-body Guerra `→ϑ` symmetric; no all-d interpolation | **Bucket 7** tree-locality + **Bucket 9** Fourier saddle + **Bucket 3** PSD if convexified; PHYSICS anatomy | tree-locality/replica-symmetry/definite derivative sign; only Door 7 high-fugacity nonconvex chirally asymmetric interpolation remains |
| positive Shearer entropy / hypergraph containers | collapses to fractional clique cover `C7=3.5>θ`, `C5=2.5`; FI-4 sign defect `D_Sh−S≥0` missing | **Bucket 1** + **Bucket 7**; W1-IT-03 | nonnegative Shearer cannot use odd-cycle cancellation; need signed/fractional-defect theorem |

**General obstructions (exact):**
1. **Supermultiplicativity of positive partition functions.** For every `λ>0`, `Z_{G⊠H}(λ)≥Z_G(λ)Z_H(λ)` (products of independent sets are independent). Any `φ=log Z/ln λ` is superadditive in log; Gate 1 submultiplicativity demands the reverse comparison on `G²`, which fails for `C7_sq` at `λ>182.685` and `C5_sq` at `λ>66.159`.
2. **Reversed monotonicity.** `Z(Cbar7,λ)>Z(C5,λ)` for all `λ>0`; every increasing-log transform (including all Tsallis `log_q`) reverses the required `Cbar7≤C5` order.
3. **Shearer collapse.** Positive Shearer/Körner/complement entropy equals fractional clique cover `3.5` on C7 — above `ϑ(C7)`. The only signed version (Stage 14 Thm U2) collapses to `α` and is unsound on `C5^2`.
4. **Signed positivity.** Entropy subadditivity/Jensen needs nonnegative weights. Signed/complex weights make `Z` negative/complex (our `r=1` IE is negative on every graph with ≥3 edges), destroying the log and all probability inequalities.
5. **Direction.** Positive Gibbs annealed bounds tend to `α(G)` as `λ→∞` and their all-d `d`-th-root limits tend to `Θ(C7)` itself (Round 1), so they cannot certify a strict gap below `ϑ(C7)` without proving the open theorem.

**No surviving candidate.** The only unsealed statistical-mechanics direction remains map Door 7 (high-fugacity nonconvex chiral Guerra/AS2/1RSB or chiral-fugacity Lee–Yang with an `Ω(d)` observable), which is not an entropy functional and has no rigorous all-d construction.

## 7. Gate records and files

All candidate runs under current gate (v7):

| candidate dir | manifest | gate_result | passed | failed count |
|---|---|---|---:|---:|
| `candidates/annealed_entropy_500/` | `manifest.json` | `gate_result.json` | false | 6 |
| `candidates/tsallis_qlog_q2_l100/` | `manifest.json` | `gate_result.json` | false | 19 |
| `candidates/signed_ie_r2_l2/` | `manifest.json` | `gate_result.json` | false | 5 |

Each candidate dir contains `manifest.json`, `evaluate.py` (self-contained, 14 keys), `output.json` (exact evaluator stdout), `gate_result.json`, `gate_stdout.txt`, `gate_stderr.txt`. Gate command (exit 2 expected for failed candidates):
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  <campaign>/checks/verify_candidate.py --manifest <candidate>/manifest.json --json-out <candidate>/gate_result.json
```
Evidence files in this directory: `script.py`, `output.json`, `run_log.txt`, `run_stderr.txt`, `commands.log`, `submission.json`, `README.md`. No writes outside this directory; Round-1 artifacts untouched; no `__pycache__` or binaries.
