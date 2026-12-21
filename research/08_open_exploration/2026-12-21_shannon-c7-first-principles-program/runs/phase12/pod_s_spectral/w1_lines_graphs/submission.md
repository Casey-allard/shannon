# Phase 12 submission — `c7-s-w1`: m=4 independent-line quotient graphs `Q_H=C7^{⊠4}/H`

**Scope:** Phase 12, Pod S, task-105. Write scope only this directory.
**Verdict:** line/orbit classification, degrees, spectra, theta values and equality implication verified. Six theta-tight orbit types (lead resolved; five theta'-tight); memo-five discrepancy explained by wrong LP values for (0,1,1,2)/(0,1,1,3). Θ(Q_H) theta-tightness remains open (no Θ(C7) bound). No finite-only `Theta(C7)` claim.

## 1. Line enumeration and orbit classification (independent)

Projective lines = `(7^4−1)/(7−1)=400`; line rep normalized first nonzero=1.
`H=span(v)` is independent wrt `D4={0,±1}^4` if no nonzero `c v` (`c∈F7*`) lies in D4. Count **360**; excluding 40 non-independent lines.
Signed coordinate permutation group (`2^4·4!=384`) action on projective lines gives **8 orbits**:

| rep | size | degree `|S|` |
| :--- | ---: | ---: |
| (0,0,1,2) | 24 | 62 |
| (0,1,1,2) | 48 | 68 |
| (0,1,1,3) | 48 | 74 |
| (0,1,2,3) | 32 | 80 |
| (1,1,1,2) | 32 | 72 |
| (1,1,1,3) | 32 | 78 |
| (1,1,2,2) | 48 | 76 |
| (1,1,2,3) | 96 | 80 |

Sizes sum360; matches independent enumeration. **π is not injective on D4 generally:** for H=(0,0,1,2), D4 elements `(0,0,1,1)` and `(0,0,0,6)` differ by `(0,0,1,2)∈H`. So `S=π(D4\{0})` is a set of distinct cosets of size 62–80 (not always80); degree=|S|. The earlier "injectivity ⇒ degree80" assumption was false; corrected degrees confirmed against lead (order 0012,0112,0113,0123,1112,1113,1122,1123).

## 2. Graph structure, spectrum, inertia, isomorphism

`Q_H` is the simple normal Cayley graph on `G=F7^4/H≅F7^3` (343 vertices), connection set `S=π(D4\{0})` distinct; symmetric, loopless, regular, connected. Character group of G is `H^⊥={k∈F7^4:k·H=0}`; for each `k∈H^⊥`
```
λ_k = Σ_{s∈S} exp(2π i (k·s)/7)   (distinct S; real since S=-S).
```
Not the product formula `∏(1+2cos(...))−1` unless π injective. We built the 343×343 adjacency matrix for each rep and compared `eigvalsh` with sorted `{λ_k}`: max abs diff `8.5e-14,7.8e-14,9.2e-14,1.03e-13,1.21e-13,1.71e-13,1.99e-13,8.5e-14` for reps in table order.

| rep | degree | θ(Q_H) | # distinct eigenvalues | inertia (+,-,0) | spectrum min/max |
| :--- | ---: | ---: | ---: | :--- | :--- |
| (0,0,1,2) | 62 | 11.006915699018 | 11 | (29,314,0) | −17.8407, 62 |
| (0,1,1,2) | 68 | 17.307456172184 | 47 | (115,228,0) | −19.4446, 68 |
| (0,1,1,3) | 74 | 16.576864043046 | 47 | (125,218,0) | −21.0484, 74 |
| (0,1,2,3) | 80 | 17.307456172185 | 32 | (117,226,0) | −22.6523, 80 |
| (1,1,1,2) | 72 | 17.307456172185 | 35 | (123,220,0) | −14.7506, 72 |
| (1,1,1,3) | 78 | 17.307456172185 | 41 | (129,214,0) | −15.4155, 78 |
| (1,1,2,2) | 76 | 17.307456172185 | 50 | (119,224,0) | −13.9487, 76 |
| (1,1,2,3) | 80 | 17.307456172185 | 32 | (113,230,0) | −17.2174, 80 |

All eight inertia signatures are pairwise distinct; hence no two orbit reps are graph-isomorphic, including `(0,1,2,3)` vs `(1,1,2,3)` (both degree80, inertia (117,226) vs (113,230)). No extra GL(2,7)/other isomorphism merges types. Aut contains the translation subgroup F7^3 of order343; exact larger Aut order not computed (spectral/inertia invariants already separate).

## 3. Theta LP and six-vs-five resolution

For a normal abelian Cayley graph, translation averaging of the Lovasz theta SDP gives
```
θ(Q_H) = N μ_0,
maximize over μ_k≥0 (k∈H^⊥), Σ_k μ_k=1, h(s):=Σ_k μ_k cos(2π k·s/7)=0 ∀s∈S.
```
Equivalently h is positive definite, h(0)=1, h|_S=0, objective Σ_z h(z)=Nμ0. We solved this LP (HiGHS) for all 8 reps and built explicit `X_{xy}=h(y−x)/N` from the optimal μ (with `μ_{±k}=y_k/2`, `μ_0` variable): checked `Tr X=1`, `X_{xy}=0` on all edges (max residual `≤2.3e-17`), `X≽0` (min eig `≥−4.7e-17`), and `⟨J,X⟩=Nμ0` (objective matches LP). Values:
```
0012 11.006915699018      0112 17.307456172184
0113 16.576864043046      0123 17.307456172185
1112 17.307456172185      1113 17.307456172185
1122 17.307456172185      1123 17.307456172185
```
with target `θ^4/7 = (7cos(π/7)/(1+cos(π/7)))^4/7 = 17.307456172184565`.

**Theta-tight reps (SIX):** `(0,1,1,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),(1,1,2,3)`.
Non-tight: `(0,0,1,2)=11.006915699`, `(0,1,1,3)=16.576864043`.

**Memo/lead initial five discrepancy.** The initial lead values `(0,1,1,2)=17.18019613`, `(0,1,1,3)=15.36702499` disagree with our independent LP/primal certificates `17.307456172184` and `16.576864043046`. Our explicit primal `X` for `(0,1,1,2)` is feasible with objective above17.18 (and matches target17.307456), while for `(0,1,1,3)` LP optimum is16.576864 (primal X feasible at16.576864). Lead has now resolved: **SIX θ-tight, FIVE θ'-tight (excluding `(0,1,1,2)`)**; the memo's "five theta-tight" was the θ'-count/mislabel. No other source of non-isomorphism.

## 4. Equality implication with non-injective π (coset lift)

Although π is not injective on D4 (edges collapse; map is not a covering), for every n:
```
α^H(C7^{⊠4n}) = 7^n α(Q_H^{⊠n}),
```
where `α^H` is the maximum size of an H^n-invariant independent set in C7^{4n}.
- If `A` is independent in `Q_H^n`, its preimage `π^{-n}(A)` has `7^n|A|` points. If two were adjacent in C7^{4n}, their cosets would be adjacent in Q_H^n, contradiction. So `α^H≥7^n α`.
- If `I` is H^n-invariant and independent in C7^{4n}, its image `A=π^n(I)` is independent in Q_H^n: if cosets C,C' were adjacent, there are reps u∈C,v∈C' with u−v∈(D4\{0})^n; H^n-invariance puts all of C,C' in I, so u,v∈I are adjacent, contradiction. Hence `α^H=7^nα`.

Therefore `Θ(C7)^4 = lim_n α(C7^{4n})^{1/n} ≥ 7 Θ(Q_H)`, so
```
Θ(Q_H) ≤ Θ(C7)^4/7 ≤ θ^4/7.
```
Also `Θ(Q_H)≤θ(Q_H)`. **If ANY ONE theta-tight rep satisfies `Θ(Q_H)=θ(Q_H)=θ^4/7`, then `θ^4/7=Θ(Q_H)≤Θ(C7)^4/7≤θ^4/7`, hence `Θ(C7)^4=θ^4` and `Θ(C7)=θ`.** This is an existence ("any one of the six") condition; no need all. Conversely `Θ(C7)=θ` only gives `7Θ(Q_H)≤θ^4`; it does not force any `Q_H` theta-tight. The two non-theta-tight reps have `θ(Q_H)<target`, so cannot force equality. No finite-only `Theta(C7)` claim; theta-tightness/Θ(Q_H) remains open.

## 5. Comparison with m=3 Q_H

For `H=span(1,2,3)≤F7^3`: `N=49`, `S=π(D3\{0})` size/degree **26** (π injective for this H), connected; character spectrum `λ_k=Σ_{s∈S}ω^{k·s}` matches adjacency to `1.9e-14`; `θ(Q_H)=5.216754752740526=θ^3/7`; known `α(Q_H)=4` (Phase 1/2 history). m=4: `N=343`, degrees62–80 due non-injective π, target `θ^4/7`; α open (lead's 100s HiGHS found ≥14, α≤17; w3 alpha task). Both are normal abelian Cayley quotients on F7^{m−1}; m=4 lacks the product/injective connection-set formula of m=3.

## 6. Files

- `scripts/01_lines_graphs_theta.py` — enumeration, orbit classification, graph build, degrees, adjacency/character spectrum+inertia, theta LP, m3 comparison. `outputs/01_lines_graphs_theta.json`.
- `scripts/02_theta_primal_check.py` — explicit primal theta X certificates for all 8 reps. `outputs/02_theta_primal_check.json`.
- `README.md`, `submission.md`.

Reproduce with pinned command; `01` ~9 s, `02` ~6 s. No files outside scope; no git/installs/`__pycache__`.
