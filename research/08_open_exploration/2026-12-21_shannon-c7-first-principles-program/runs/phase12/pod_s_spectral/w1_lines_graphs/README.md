# Phase 12 / Pod S / worker `c7-s-w1` — m=4 independent-line quotient graphs `Q_H=C7^{⊠4}/H`

**Write scope:** only `runs/phase12/pod_s_spectral/w1_lines_graphs/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

1. **Line/orbit classification verified independently:** 400 projective lines in F7^4; **360** satisfy `H∩D4={0}`, `D4={0,±1}^4`; under signed coordinate permutations (`2^4·4!=384`) there are **8 orbits** with reps/sizes exactly
   `(0,0,1,2)24, (0,1,1,2)48, (0,1,1,3)48, (0,1,2,3)32, (1,1,1,2)32, (1,1,1,3)32, (1,1,2,2)48, (1,1,2,3)96` (sum360).
2. **π is not injective on D4 generally; degree varies.** For `H=(0,0,1,2)`, D4 elements `(0,0,1,1)` and `(0,0,0,6)` differ by `H`, so `π(D4\{0})` collapses. Degrees `=|S|`, `S=π(D4\{0})` distinct cosets, are
   `0012:62, 0112:68, 0113:74, 0123:80, 1112:72, 1113:78, 1122:76, 1123:80` (all even; not always80). The previous "degree80 always" was false; lead's corrected degree list is confirmed.
3. **Spectrum:** `λ_k=Σ_{s∈S}ω^{k·s}` over **distinct** `S`, `k∈H^⊥` (NOT the product formula unless π injective). Independent numerical adjacency diagonalization matches character eigenvalues to `≤2.0e-13` for all eight. Inertia/distinct-eigenvalue counts are all distinct across the 8 reps (see table), so **no two orbit reps are isomorphic** (including same-degree `0123` vs `1123`, degree80); no extra `GL(2,7)`/other isomorphism merges types. Translation subgroup gives `|Aut|≥343`; exact Aut orders not computed.
4. **Theta LP values; SIX theta-tight, FIVE theta'-tight.** Delsarte/Lovasz theta LP for normal abelian Cayley:
   `θ(Q_H)=N μ_0`, `N=343`, maximize over `μ_k≥0` on `H^⊥`, `Σμ=1`, `h(s)=Σ μ_k cos(2πk·s/7)=0` for `s∈S`.
   Results (our independent LP + explicit primal X certificates):
   | rep | degree | θ(Q_H) | distinct eig | inertia (+,-,0) | theta-tight target `θ^4/7=17.307456172184565` |
   | :--- | ---: | ---: | ---: | :--- | :--- |
   | (0,0,1,2) | 62 | **11.006915699018** | 11 | (29,314,0) | no |
   | (0,1,1,2) | 68 | **17.307456172184** | 47 | (115,228,0) | **YES (theta-tight)** |
   | (0,1,1,3) | 74 | **16.576864043046** | 47 | (125,218,0) | no |
   | (0,1,2,3) | 80 | 17.307456172185 | 32 | (117,226,0) | YES |
   | (1,1,1,2) | 72 | 17.307456172185 | 35 | (123,220,0) | YES |
   | (1,1,1,3) | 78 | 17.307456172185 | 41 | (129,214,0) | YES |
   | (1,1,2,2) | 76 | 17.307456172185 | 50 | (119,224,0) | YES |
   | (1,1,2,3) | 80 | 17.307456172185 | 32 | (113,230,0) | YES |

   Thus **theta-tight reps are SIX:** `(0,1,1,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),(1,1,2,3)`. Non-tight: `(0,0,1,2)` and `(0,1,1,3)`.
   **Discrepancy resolution:** the memo/lead's initial five-theta list had `(0,1,1,2)=17.18019613`, `(0,1,1,3)=15.36702499`; our LP gives `17.307456172184` and `16.576864043046`. We built explicit `X` from the LP `μ` for all reps: `Tr X=1`, `X_edge=0` (residual `≤2.3e-17`), `X≽0` (min eig `≥−4.7e-17`), objective equals `Nμ0`; hence `(0,1,1,2)` truly has θ at target, and `(0,1,1,3)` is16.576864 (not15.367). Lead has now resolved: **SIX θ-tight, FIVE θ'-tight (excluding (0,1,1,2))**; the memo-five was θ' count/mislabel.
5. **Equality implication (coset lift valid without injectivity).** For every n,
   ```
   α^H(C7^{⊠4n}) = 7^n α(Q_H^{⊠n})       (H^n-invariant independent sets)
   ```
   Proof: if A independent in Q_H^n, its preimage has size 7^n|A| and is independent in C7^{4n} (an edge in preimage would give an edge between quotient cosets); conversely if I⊂C7^{4n} is H^n-invariant and independent and two quotient cosets were adjacent, representatives u∈I,v∈I? Since I is H^n-invariant, both full cosets would lie in I, contradicting independence. This uses only the simple quotient Cayley adjacency `π(x)−π(y)∈S`; it does **not** require π to be injective on D4 or the map to be a covering. (Round edges collapse but the bijection of independent sets holds.)
   Hence `Θ(C7)^4 = lim α(C7^{4n})^{1/n} ≥ 7 Θ(Q_H)`, so `Θ(Q_H)≤Θ(C7)^4/7≤θ^4/7`. Since `Θ(Q_H)≤θ(Q_H)`: **if ANY ONE theta-tight Q_H has `Θ(Q_H)=θ(Q_H)=θ^4/7`, then `Θ(C7)^4≥7θ^4/7=θ^4` and `Θ(C7)=θ`.** Any one of the six suffices; conversely `Θ(C7)=θ` does not force each/any Q_H theta-tight (one-way). For non-tight reps `θ(Q_H)<target` so they cannot give equality.
6. **m=3 comparison.** For `H=span(1,2,3)≤F7^3`, Q_H has N=49, `S=π(D3\{0})` size/degree **26** (injective for this H), connected; character spectrum matches adjacency to `1.9e-14`; θ(Q_H)=**5.216754752740526** = θ^3/7; known α(Q_H)=4 (Phase 1/2); spectrum rank etc normal abelian Cayley. In m=4 N=343, degrees vary62–80 due collisions, θ target θ^4/7; α open (lead 100 s HiGHS independent set≥14, α≤17; w3 alpha task). Both are normal Cayley quotients on F7^{m−1}; m4 loses the product/injective connection-set formula.

## Files / reproduce

- `scripts/01_lines_graphs_theta.py` — line enumeration/orbits, degrees, adjacency spectra/character formula, inertia, θ LP, m3 comparison.
- `scripts/02_theta_primal_check.py` — explicit primal X from LP μ for all 8 reps; trace/edge/PSD checks resolving six-vs-five discrepancy.
- `outputs/01_lines_graphs_theta.json`, `outputs/02_theta_primal_check.json`.
- `README.md`, `submission.md`.

Run pinned: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_lines_graphs_theta.py` (~9 s); `02_theta_primal_check.py` (~6 s). No `__pycache__`. No finite-only `Theta(C7)` claim.
