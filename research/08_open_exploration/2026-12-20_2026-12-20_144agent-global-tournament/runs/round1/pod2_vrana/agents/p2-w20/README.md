# p2-w20 — `rank_asymmetry`: asymmetric / field-weighted / multiset-rank Haemers audit

**Status:** `killed` (no gate-passing candidate). **Subteam:** `rank_asymmetry`. **Pod:** `pod2_vrana`.
**No candidate directories were created.** The shared verifier is currently `GATE_VERSION 2026-12-20-v5` (14 Species-2 keys: Kbar_2..4, P3, C4, P6, C9, Pet, C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7); because no variant passed the screening gate, this worker produces zero `evaluate.py` / `gate_result.json` pairs. All work is in `script.py`, `output.json`, `script_stdout.txt`, `submission.json`.

## Headline

Every asymmetric-rank / field-weighted / multiset-rank Haemers twist tested either

1. reduces exactly to a closed bucket (**plain Haemers/minrank**, **fractional Haemers `H_f^F`** = 7/2 on `C7` for every field/division ring, **characteristic-p slice rank**, **catalytic Haemers**), and therefore fails **Gate 3** at `C7`; or
2. fails **Gate 1 validity / submultiplicativity** or **Gate 2** with an exact witness (new order-asymmetric fitting relaxation, non-monotone field mixes, zero row weights, two-colour geometric/min mixes, distinct-characteristic mixing).

No variant survives. No candidate is submitted.

## Exact numbers

Calibration (exact branch-and-bound; see `output.json:constants.alpha_gate_graphs`):

| graph | Kbar_2 | Kbar_3 | Kbar_4 | C5 | C7 | Cbar7 | C5_sq | C7_sq | C7_x_Cbar7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| alpha | 2 | 3 | 4 | 2 | 3 | 2 | 5 | 10 | **7** |

Thresholds: `sqrt(5)=2.2360679775`, `vartheta(C7)=3.3176672073940954`, `vartheta(Cbar7)=2.109916264174742`.

Exact plain Haemers minrank over **GF(2)** by exhaustive search over all `2^{|E|}` symmetric fitting matrices (`output.json:plain_gf2_exhaustive`):

| graph | minrank_GF2 | rank histogram |
|---|---:|---|
| C5 | **3** | `{3:5, 4:15, 5:12}` |
| C7 | **4** | `{4:7, 5:28, 6:49, 7:44}` |
| Cbar7 | **3** | `{3:21, 4:315, 5:2268, 6:6804, 7:6976}` |

All-field / division-ring closure values feeding the ledger (prior theorems, cited below):
`minrank_F(C5_sq)=7` (exact, `H` and every `F`), `minrank(C7_sq) in [13,14]` (13 from Bukh–Cox `H_f=12.25`; 14 clique cover), `minrank(C7 x Cbar7) in [9,11]`; `H_f(C5)=2.5, H_f(C7)=3.5, H_f(Cbar7) in [7/3,3], H_f(C5_sq)=6.25, H_f(C7_sq)=12.25, H_f(C7 x Cbar7) in [49/6,10.5]`.

## General obstructions (written proofs)

1. **Integer rank dichotomy.** Let `phi` be any integer-valued rank functional that is a valid upper bound on `alpha` for every power and is submultiplicative. Then
   `phi(C7)^2 >= phi(C7^2) >= alpha(C7^2)=10`, so `phi(C7) >= sqrt(10)=3.16227766`; integrality gives `phi(C7) >= 4 > vartheta(C7)=3.317667`. Hence **no plain or asymmetric integer rank bound can pass Gate 3**, independently of how its zero pattern is relaxed.
2. **Two-colour monotonicity.** With `H_E(G)=H(G)` (edge-fitting rank) and `H_N(G)=H(complement G)` (non-edge-fitting rank, bounding `omega`), any nondecreasing combination `F(H_E,H_N)` valid on `Kbar_m` must satisfy `F(m,1)>=m`, since `H_N(Kbar_m)=H(K_m)=1`. Monotonicity then forces `F(H_E(C7),H_N(C7)) >= F(4,1) >= 4 > vartheta(C7)`. The fractional version is forced to `>= H_f(C7)=3.5 > vartheta(C7)`. Linear/geometric/max/min instances are in `output.json:variants.two_colour_*`.
3. **Field mixing.** Row-side over `F_p`, column-side over `F_q` with `p != q`: `F_p tensor_Z F_q = 0` (in `F_2 tensor F_3`, `1⊗1=(3*1)⊗1=1⊗(3*1)=0`), so no nonzero entry exists; rank 0 fails validity. Same characteristic extension fields have identical rank on base-field matrices, so the two-sided rank reduces to plain minrank.
4. **Row/column weights.** Nonzero diagonal `D_r M D_c` preserves rank exactly; zero weights break validity (`Kbar_2`, `M=I_2`, `D=diag(1,0)` gives rank `1 < 2`). Entrywise Hadamard weights `M_0 o W` tile exactly the fitting-matrix affine space, so the infimum is plain minrank.
5. **Asymmetric correction / triangular support.** A symmetric fitting matrix plus a strictly upper-triangular correction `A` still gives a valid bound (`M[I,I]` upper triangular with nonzero diagonal for every independent set `I`). It interpolates from plain Haemers (`A=0`, fails Gate 3) to order-asymmetric rank (unrestricted support, next section). Its `C7` value is integer in `{3,4}`, so the integer-rank dichotomy kills every correction rank `t`; a literal `rank(S)-rank(A)` subtraction is not a bound (`Kbar_2`, `S=I_2`, `A=diag(0,1)` gives rank 1 < alpha 2).
6. **Multiset/blowup rank.** `H^{(k)}(G)=minrank_F(G[Kbar_k])/k`; `k=1` is plain Haemers, while `inf_k` is fractional Haemers. Theorem A21.1 gives the exact odd-cycle value `ceil((2m+1)k/2)/k` for all `k` and all fields, already `5/2` on `C5` and `7/2` on `C7` at `k=2`; the limit is 7/2, failing Gate 3.

## New exact witness: order-asymmetric fitting rank (killed)

Fix an ordering `pi` and permit `M_ij` arbitrary below the diagonal (in `pi`) while requiring `M_ii != 0` and `M_ij=0` for non-edges above the diagonal. For every independent set `I`, `M[I,I]` is upper triangular with nonzero diagonal, hence nonsingular: `alpha(G) <= rank(M)` remains valid. This genuinely weakens the symmetric Haemers zero pattern.

Exact GF(2) witnesses (`output.json:order_asymmetric_witnesses`; matrices written in permuted order):

* **C5**, order `pi=[0,2,3,1,4]`, `rank_GF2 = 2`: rows `[1,0,0,1,1]`, `[1,1,1,1,0]`, `[0,1,1,0,1]`, `[1,1,1,1,0]`, `[0,1,1,0,1]`.
* **C7**, order `pi=[2,5,0,3,6,4,1]`, `rank_GF2 = 3`:
  `[[1,0,0,1,0,0,1],[0,1,0,0,1,1,0],[0,0,1,0,1,0,1],[1,1,1,1,0,1,0],[1,0,1,1,1,0,0],[0,1,0,0,1,1,0],[1,1,0,1,1,1,1]]`.

Consequences (all exact):

* `phi(C5)=2 < sqrt(5)` -> **Gate 2 fails**.
* `phi(C7)=3 < vartheta(C7)` passes the `C7` side of Gate 3, but validity on the strong square forces `phi(C7_sq) >= alpha(C7_sq)=10 > 9 = phi(C7)^2` (**Gate 1 submultiplicativity fails**), and `phi(C5_sq)>=5>4=phi(C5)^2`; a direct search finds `phi(Cbar7) in [2,3]` (natural order gives 3). `C7 x Cbar7` has `alpha=7`, so any `phi(C7)=3, phi(Cbar7)<=2` also violates Gate 1 there.
* Over `GF(2)`, for the `C7` witness, `N=M7^T=S+A` with `S` symmetric fitting (zeros on permuted non-edges, nonzero diagonal) and `A` strictly upper triangular: `rank_GF2(N)=3`, `rank_GF2(S)=7`, `rank_GF2(A)=4`. Thus an asymmetric correction of rank 4 lowers this symmetric fit to rank 3, but no multiplicative functional results (the natural-ordered integer relaxation is 4 on C7, failing Gate 3).
* The fixed natural order gives `C5=3, C7=4, Cbar7=3`, exactly matching plain Haemers (fails Gate 3 at C7).

## Variant ledger (all `gate_passed=false`; all 23 rows with nine-graph values in `output.json:variants`)

| variant | C5 | C7 | Cbar7 | decisive failed gate(s) |
|---|---:|---:|---:|---|
| plain Haemers minrank (any field/non-symmetric) | 3 | 4 | 3 | Gate3 C7 |
| fractional Haemers `H_f^F` | 2.5 | 3.5 | 7/3..3 | Gate3 C7 |
| field max / average / weighted-geometric minrank | 3 | 4 | 3 | Gate3 C7 |
| field min minrank (on gate values) | 3 | 4 | 3 | Gate3 C7 |
| two-sided distinct-characteristic rank | 0 | 0 | 0 | Gate1 Kbar_2..4 |
| two-sided same-characteristic extension | 3 | 4 | 3 | Gate3 C7 |
| row/column nonzero diagonal scaling | 3 | 4 | 3 | Gate3 C7 |
| row/column zero-allowed scaling | 0 | 0 | 0 | Gate1 Kbar_2..4 |
| entrywise Hadamard weighting | 3 | 4 | 3 | Gate3 C7 |
| multiset rank k=1 / limit H_f | 3 / 2.5 | 4 / 3.5 | 3 / 7/3..3 | Gate3 C7 |
| two-colour H_E+H_N | 6 | 7 | 7 | Gate3 C7 |
| two-colour sqrt(H_E H_N) | 3 | 3.464 | 3.464 | Gate1 Kbar validity + Gate3 C7 |
| two-colour max | 3 | 4 | 4 | Gate3 C7 |
| two-colour min | 3 | 3 | 3 | Gate1 Kbar validity + submult |
| order-asymmetric rank, GF(2), min over orders | 2 | 3 | 2..3 | Gate2 C5 + Gate1 C5_sq,C7_sq,C7xCbar7 |
| order-asymmetric rank, natural order | 3 | 4 | 3 | Gate3 C7 |
| division-ring minrank / fractional | 3 / 2.5 | 4 / 3.5 | 3 / 7/3..3 | Gate3 C7 |
| catalytic Haemers ratio | >= | >=3.5 | >= | Gate3 C7 |
| characteristic-p P3 slice rank | >=3 | >=4 | >= | Gate3 C7 |

## What is proved vs numerical/cited

* **Proved (written proof here):** integer-rank dichotomy, two-colour monotonicity, field-mixing tensor-zero/extension-invariance, row/column scaling and Hadamard reduction, triangular principal-minor validity.
* **Computer-assisted exact arithmetic (this script):** all GF(2) minranks on `C5,C7,Cbar7` (exhaustive), exact GF(2) order-asymmetric witnesses and their rank/pattern verification, exact `alpha` on all nine gate graphs, all gate checks.
* **Prior closure theorems cited:** Bucket 2/16 `H_f^F(C7)=7/2` in all characteristics/division rings (Theorem A21.1, `cycle21_algebra.md`); Bucket 28 catalytic Haemers and multiplicativity (Bukh–Cox); Bucket 8/11/28 characteristic-p `P3` slice rank (diagonal flattening rank `>= minrank_F(C7)=4`); Bucket 23 non-convex Schatten-p; `cycle18_algebra.md` Theorem A18.1 (quaternion/division-ring zero-pattern: `minrank_H(C5_sq)=7`, `minrank_H(C7)=4`, `minrank_H(C7_sq)>=12`); `cycle8_algebra.md` clique-cover upper bounds (`C7_sq<=14`, `C7 x Cbar7<=11`); `MASTER_OBSTRUCTION_MAP_2026-12-20.md` Buckets 1–28; `2026-12-19_haemers-minrank-stage38-continuous/README.md`; `2026-12-20_2026-12-20_curvature-asymmetry/` for the rank-inequality convex-corner / curvature-asymmetry prior kills.
* **Numerical/interval only:** plain minrank on large products (certified intervals above; AP minimization is non-convergent and not used for claims); `phi(Cbar7) in [2,3]` for order-asymmetric GF(2); the six-product upper bounds for order-asymmetric GF(2) come from plain tensor products and are not tight.

## Reproduce

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w20
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

Runtime ~1.3 s; deterministic; no `__pycache__`; no candidate `evaluate.py` because no variant passed. `checks/verify_candidate.py` is now GATE_VERSION `2026-12-20-v5` (14 keys); zero candidate `gate_result.json` files are produced by this worker.
