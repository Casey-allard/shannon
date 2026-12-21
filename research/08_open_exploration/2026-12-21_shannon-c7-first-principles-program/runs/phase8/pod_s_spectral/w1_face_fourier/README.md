# Phase 8 / Pod S / worker `c7-s-w1` — `u1`-face entropy floor / Rényi-2 collision target

**Write scope:** only `runs/phase8/pod_s_spectral/w1_face_fourier/`. Rules unchanged: pinned compute command; no git/installs/`__pycache__`/protected or other-pod writes; prior dirs read-only.

## Bottom line

1. **Exact face reformulation.** At `u1=1/(2cos(pi/7))`, `W_{u1}=I+u1 A(C7)` has eigenvalues `1+2u1 cos(2πk/7)`, zero exactly for `k=±3`. Hence for `p∈Δ`,
   ```
   p ∈ P_n := ker R_n ∩ Δ  <=>  Fourier p̂ is supported on {0} ∪ Z,
   Z = F7^n \ B^n,  B={0,±1,±2},
   <=> p̂(ξ)=0 for all ξ∈B^n\{0}.
   ```
   `dim ker R_n = 7^n−5^n+1` (n=1,2,3: 3,25,219). Equivalently `p` agrees with uniform on the `5^n`-dimensional Fourier box `B^n`; all marginals lie in corresponding `P_k`.
2. **Linear-code/uniform-subgroup class solved (Phase 7).** If `p` is uniform on `H=K^⊥` for a linear hitting code `K≤F7^n` (every nonzero codeword has a coordinate in `{3,4}`), Alon–Füredi gives `dim K ≤ n/3`, hence `H(p)=(n−k)ln7 ≥ (2/3)n ln7`; direct sums of `K0=span(1,2,3)` attain equality. At n=3, `K=span(1,2,3)` gives `|H|=49`, `H=2ln7=3.89182029811` exactly the floor, `||p||_2^2=1/49=7^{-2}=7^{-2n/3}`, and the uniform point is a vertex (equality rank on support =49; residual `9.1e-16`).
3. **General `p∈P_n`: no proof and no counterexample.** The clean sufficient **Rényi-2 target**
   ```
   ||p||_2^2 ≤ 7^{-2n/3}  for all p∈P_n
   ```
   implies `H(p) ≥ H_2(p) = -log||p||_2^2 ≥ (2/3)n ln7`. Numerically it holds in every probe:
   - n=1: all vertices `H=1.5276377848 > 1.2972734` floor; max collision `0.2308510 < 0.2732759` target.
   - n=2: random LP vertices (300) min `H=2.9134494`, max collision `0.0608271`; earlier/lead adaptive max collision `0.06317316`, min `H=2.8465343` (same vertex) — both below target `0.07467971`, above floor `2.59454687`.
   - n=3: 60 random vertices min `H=4.4785908`, max collision `0.0133111`; hyperplane uniform gives collision `1/49=0.0204081633` (equality to target) and `H=2ln7` (equality to floor), and is a local max of collision (linear oracle `1_H` is a fixed point to `4e-16`).
   No `p∈P_n` with entropy below `(2/3)n ln7` or collision above `7^{-2n/3}` was found.
4. **Extreme points / convex hull question.** Not all extreme points are uniform on subgroups or uniform-code distributions. At n=2 there is no dimension-1 hitting code (Alon–Füredi `n≥3k` would require n≥3), yet `P_2` has non-uniform vertices (support 21, unequal weights, min entropy ≈2.8465). Thus `P_n` is not the convex hull of uniform-code/subgroup distributions. The hyperplane n=3 point is a vertex and attains the floor, so the candidate min entropy is `2ln7` at n=3 and `≈2.8465` at n=2.
5. **Proof attempts / exact missing lemma.** Fourier–Parseval gives `||p||_2^2 = 7^{-n} Σ_ξ |p̂(ξ)|^2`, so the Rényi-2 target is equivalent to a Fourier-energy bound `Σ|p̂(ξ)|^2 ≤ 7^{n/3}` for a positive-definite function `p̂` supported in `{0}∪Z` with `p̂(0)=1`. Support uncertainty `|supp p||supp p̂|≥7^n` is far too weak here (`|supp p̂|` can be almost `7^n`); entropy-uncertainty/support bounds give only `o(n)`; Alon–Füredi applies to linear subspaces/hitting codes but not to general weighted supports. No compression/PSD/polynomial proof was completed. **Exact missing lemma:** prove `||p||_2^2 ≤ 7^{-2n/3}` (or directly `H(p)≥(2/3)n ln7`) for all `p∈ker R_n∩Δ`; or exhibit a counterexample. This would give `nΔ≥n[(2/3)ln7−lnθ]` and `R≥0.08172655709>1/16` on the full `u1` face.

## Ledger

| id | item | status | evidence |
| :--- | :--- | :--- | :--- |
| F1 | Fourier face `P_n={p̂ supported {0}∪Z}`, dim `7^n−5^n+1` | **proved/verified** | `submission.md` §1 |
| F2 | linear-code uniform class entropy floor/equality | **proved (Phase7 + Alon–Füredi)** | `submission.md` §2 |
| F3 | Rényi-2 collision target samples n=1,2,3 | **numerically holds; no counterexample** | `outputs/01_face_vertices.json`, `02_renyi2_collision.json` |
| F4 | n=3 hyperplane equality + vertex | **verified exact** | `01_face_vertices.json` |
| F5 | n=2 extreme points non-uniform, P_2 not convex hull of codes | **observed/computed** | `01_face_vertices.json` |
| F6 | proof of collision/entropy floor for general `P_n` | **OPEN — exact missing lemma** | `submission.md` §3 |

## Files

- `scripts/01_face_vertices.py` — Fourier constraints, random LP vertices n=1,2,3, entropy/collision/support, n=3 hyperplane vertex check.
- `scripts/02_renyi2_collision.py` — adaptive linear-oracle collision search n=2,3; hyperplane fixed point.
- `scripts/03_make_summary.py` — writes `outputs/summary.json`.
- `outputs/01_face_vertices.json`, `outputs/02_renyi2_collision.json`, `outputs/summary.json`.
- `README.md`, `submission.md`.

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase8/pod_s_spectral/w1_face_fourier/scripts
for s in 01_face_vertices.py 02_renyi2_collision.py 03_make_summary.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
```
`01` ~30 s, `02` ~22 s. No `__pycache__`. No finite-only `Theta(C7)` claim.
