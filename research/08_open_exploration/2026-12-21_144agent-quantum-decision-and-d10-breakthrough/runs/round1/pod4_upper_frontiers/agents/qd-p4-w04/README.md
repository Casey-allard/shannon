# qd-p4-w04 — Fractional Haemers over F_7 at blowup k>=3 (C_7)

**Agent:** `qd-pod4/qd-p4-w04` (Pod 4, upper-bound frontiers)
**Assignment:** Fractional Haemers over F_7 at blowup k>=3; screen against Bucket 16
(exact submodularity proof H_f^F(C7)=7/2 over every field) and Bucket 28 / Bukh–Cox
multiplicativity; re-derive multiplicativity; independently verify the k=1
fractional-Haemers certificate over F_7 with explicit exact fitting matrices and F_7
ranks; certify k=3,4 values versus theta(C7); test block/asymmetric/characteristic-7
variants; honest verdict. Record that exp168–173 are absent from this checkout.

## VERDICT: **KILL** (no open survivor)

Over F_7 the fractional Haemers bound is exactly **H_f(C7;F_7) = 7/2 = 3.5**, strictly
above **theta(C7) = 3.317667207394096...**; it is **multiplicative** under the strong
product (Bukh–Cox), so every finite blowup/strong-power value is >=7/2 and can never
dip below theta(C7). Block/asymmetric/characteristic-7 variants do not break closure:
asymmetric and variable-block representations are already covered by the same field-
independent Grassmann/submodularity certificate; dropping non-edge-zero conditions
fails validity (e.g. rank_F7(J_7)=1 < alpha(C7)=3). No valid submultiplicative
functional below theta(C7) was found. The closed assumption is that finite-k or
characteristic-7 block variants of fractional Haemers might dip below theta; they do not.

## 1. Definitions (Bukh–Cox, arXiv:1802.00476, Theorem 3 / Prop. 4 / Prop. 7)

A *d-representation* of G over F is a block matrix M indexed by V(G) with
`M_vv = I_d` and `M_uv = M_vu = 0_d` whenever `uv` is a non-edge. Then
`H_f(G;F) = inf_d rank_F(M)/d = inf_{n,d} n/d` over `(n,d)`-representations
`A_v,B_v in F^{n x d}`, `A_v^T B_v = I_d`, `A_u^T B_v = A_v^T B_u = 0` for non-edges.
Equivalently `H_f(G;F)=inf_k minrank_F(G[Kbar_k])/k` (lexicographic independent-set
blowup) and, by Prop. 7, the same infimum over rank-r representations with arbitrary
block sizes and `rank(M_vv)>=r`. All four formulations are valid over every field,
including F_7. The strong-product power analogue is `G^{boxtimes k}`.

## 2. Multiplicativity re-derived (over every field)

- **Upper bound** `H_f(G boxtimes H) <= H_f(G) H_f(H)`: if `M` is a `d1`-representation
  of G and `N` a `d2`-representation of H, then `M (x) N` is a `d1 d2`-representation
  of `G boxtimes H` (diagonal blocks `I_{d1}(x)I_{d2}=I_{d1d2}`; a non-edge in the
  strong product has a non-edge coordinate, hence a zero block). Over a field
  `rank(M (x) N)=rank(M) rank(N)`, so rank/d multiplies.
- **Lower bound** `H_f(G boxtimes H) >= H_f(G) H_f(H)`: let `M in M_F^d(G boxtimes H)`
  and group rows by `V(G)`: `[M]_{uv}` has blocks `M_{(u,x)(v,y)}`. Each diagonal
  `[M]_{vv}` is a d-representation of H, so with `r = min_v rank([M]_{vv})`,
  `H_f(H) <= r/d`. Non-edge blocks `[M]_{uv}` vanish, so `M` is a rank-r representation
  of G and (Prop. 7: restrict each diagonal block to an r x r invertible minor and
  row-reduce to `I_r`) `H_f(G) <= rank(M)/r`. Multiplying gives
  `H_f(G) H_f(H) <= rank(M)/d`; infimum over M gives the reverse inequality. Hence
  equality, valid over F_7.

Concrete F_7 check in the script: the explicit 2-block representation `M_2` has rank 7
and `B_2^T B_2 = 2 I_7`, so `M_2^{(x)k}` is a `2^k`-block representation of
`C7^{boxtimes k}` of rank `7^k`; `rank/d = (7/2)^k` for k=1..4 (see Section 4).

## 3. Field-independent lower bound and k=1 exact F_7 certificate

**Grassmann/submodularity certificate (all fields, hence F_7).** Let M be a d-block
representation of C_7[Kbar_k] with rank R = n, so `M = U W^T` with
`U_v,W_v in F^{kxR}`, `U_v W_v^T=I_k`, `U_u W_v^T=0` for non-edges. Put
`X_v = row(U_v)` (dim k) and `W~_v = row(W_v)^perp` (dim R-k). Then
`X_u subset W~_v` for non-edges and for any independent set S, `U_S W_S^T=I_{|S|k}`
forces `dim(sum_{v in S} X_v)=|S|k`. For C_7 with a=5,b=6:
`J={1,3}` is independent and non-adjacent to both a,b, so
`dim(W~_a cap W~_b) >= |J|k = 2k`;
`I={0,2,4}` is independent and every element is non-adjacent to at least one of a,b, so
`dim(W~_a + W~_b) >= |I|k = 3k`. The modular identity
`dim(W~_a)+dim(W~_b)=dim(intersection)+dim(sum)` gives
`2(R-k) >= 5k`, i.e. **R >= ceil(7k/2)**. This argument uses only the field axioms
and nondegeneracy of the dot product; it applies verbatim to asymmetric blocks
(`M_uv != M_vu^T`) and variable block sizes. `verify_f7_fractional_haemers.py`
checks the independent-set/non-adjacency hypotheses explicitly.

**k=1 explicit certificate over F_7.** `M_1 = B_1 B_1^T` where `B_1` is the incidence
matrix of the clique partition `{{0,1},{2,3},{4,5},{6}}` (4 cliques covering all 7
vertices):
```
M_1 =
[[1,1,0,0,0,0,0],
 [1,1,0,0,0,0,0],
 [0,0,1,1,0,0,0],
 [0,0,1,1,0,0,0],
 [0,0,0,0,1,1,0],
 [0,0,0,0,1,1,0],
 [0,0,0,0,0,0,1]]
```
It fits C_7 over F_7 (diagonal 1, zero on all 14 non-edges) and exact modular Gaussian
elimination gives **rank_F7(M_1)=4 = ceil(7/2)**; the lower bound is 7/2, so
minrank_F7(C7)=4 and H_f^{(k=1)} value is 4. Exhaustive enumeration of **all
7^7 = 823,543 symmetric 1-block fitting matrices over F_7** confirms min rank 4
(histogram: rank 4:168, 5:7008, 6:129290, 7:687077). A 4,000-sample asymmetric d=1
screen found minimum rank 5 (>=4), consistent with the proof; no rank-3 matrix exists.

## 4. Blowup k=1..4 and strong powers k=1..4

Exact F_7 ranks of the explicit fitting matrices `M_k = B_k B_k^T` (cliques are matchings
of the `Kbar_k` blowup; for odd k one leftover copy of C_7 is partitioned into 3 edges +
1 singleton):

| k (blowup / blocks d) | N=7k | rank_F7 | lower bound ceil(7k/2) | rank/k | compared with theta(C7)≈3.317667 |
|---:|---:|---:|---:|---:|---|
| 1 | 7 | 4 | 4 | 4 | >theta |
| 2 | 14 | 7 | 7 | 7/2=3.5 | >theta |
| 3 | 21 | 11 | 11 | 11/3≈3.6667 | >theta |
| 4 | 28 | 14 | 14 | 7/2=3.5 | >theta |

Thus finite block-blowup values over F_7 are all >=7/2>theta; no dip below theta.
Explicit `B_k`, `M_k`, clique lists are in `certificates_f7.json`; exact mod-7 ranks
and fitting checks are in the script output.

For **strong-product powers** the exact homomorphism/multiplicativity result gives
`H_f(C7^{boxtimes k};F_7)=(7/2)^k`, and since ordinary minrank is the `d=1` case,
`minrank_F7(C7^{boxtimes k}) >= ceil((7/2)^k)`:

| k | tensor block d=2^k | rank_F7=7^k | rank/d=(7/2)^k | minrank lower bound | theta(C7)^k exact interval | separates? |
|---:|---:|---:|---:|---:|---|---|
| 1 | 2 | 7 | 7/2 | 4 | (3.317667207, 3.317667207) | yes |
| 2 | 4 | 49 | 49/4=12.25 | 13 | ≈11.006915699 | yes |
| 3 | 8 | 343 | 343/8=42.875 | 43 | ≈36.517283269 | yes |
| 4 | 16 | 2401 | 2401/16=150.0625 | 151 | ≈121.152193205 | yes |

No finite-k minrank (or fractional value) can dip below `theta(C7)^k`: it is bounded
below by `(7/2)^k > theta(C7)^k`.

**Exact algebra for the comparison.** With `rho = 2cos(pi/7)` (minimal polynomial
`rho^3 - rho^2 - 2rho + 1 = 0`, certified root in a narrow rational interval by
monotone bisection), `theta(C7) = 7rho/(2+rho) = -1 + 6rho - 2rho^2` (exact in Q(rho)),
so exact rational interval evaluation gives theta(C7) ∈ certified interval with
display 3.317667207394096. Exact θ^k coefficients in Q(rho):
k=1: `-1+6ρ-2ρ²`; k=2: `21-56ρ+28ρ²`; k=3: `-245+686ρ-294ρ²`;
k=4: `2793-7840ρ+3528ρ²`. The script proves `(7/2)^k - theta^k > 0` by exact rational
interval arithmetic (lower bounds positive), and `theta < 7/2` because
`7/2 - theta` is certified positive (`≈0.182332793`). No float is used in any proof.

## 5. Block / asymmetric / characteristic-7 variants screened

| Variant | Valid? | Submultiplicative? | Outcome over F_7 |
|---|---|---|---|
| Standard d-block representations (sym, d=1..4) | yes (Haemers) | yes (Bukh–Cox, equality) | exact ceil(7k/2); >=7/2>theta — **closed** |
| Asymmetric blocks `M_uv != M_vu^T` | yes (proof holds for arbitrary M) | yes | same lower bound >=7/2; random 4000-sample min rank 5; **no break** |
| Variable block sizes d_v / rank-r representations | yes (Prop. 7 equivalence) | yes | same H_f=7/2; **no break** |
| Prime characteristic 7 special adjacency | yes | yes | `A(C7)` has rank 7, `A-2I` rank 5, `(A-2I)^3 !=0`, `(A-2I)^4=0` (char poly `(x-2)^7`, min poly `(x-2)^4`); yet the field-independent subspace certificate still forces R>=ceil(7k/2); explicit minrank 4. **no break** |
| Drop non-edge-zero blocks | **NO** | n/a | `J_7` has rank 1 < alpha(C7)=3: fails validity/Gate 1 — rejected |
| Strong-power finite k=3,4 minrank dip below theta^k | valid standard object | yes | impossible: minrank >= (7/2)^k > theta^k — **KILL** |

## 6. exp168–173 status

`exp168`, `exp169`, `exp170`, `exp171`, `exp172`, `exp173` are **not present in this
checkout** (filesystem search under the shared work dir found no matching files/paths;
also no such prior artifacts exist in the campaign root or repository research dirs).
This is recorded as a limitation/provenance note; no claims depend on them.

## 7. Evidence files and reproduction

All paths relative to this worker directory:

- `verify_f7_fractional_haemers.py` — standalone runnable exact verifier (stdlib only;
  optional numpy for the 823,543-matrix exhaustive check).
- `captured_output.txt` — captured stdout+stderr of the run, exit 0.
- `results.json` — structured numeric/exact results.
- `certificates_f7.json` — explicit `B_k`, `M_k`, cliques for k=1..4.
- `refs/bukhcox.txt` (and `.html`) — fetched Bukh–Cox arXiv:1802.00476 text used for
  the re-derivation (external reference, not a claim source).
- `submission.json` — machine-readable summary.

Reproduce (from this directory):
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_f7_fractional_haemers.py
```
(Sets ~55s because the exhaustive 7^7 symmetric check takes ~54s; set
`SKIP_EXHAUSTIVE=1` for a ~1s run.)

## 8. Limitations / honesty

- The lower-bound proof is an analytic re-derivation of Bukh–Cox Prop. 4 / Cycle-21
  Thm A21.1, verified against the downloaded paper; it is not kernel-formalized in
  Lean here. All reported matrices and ranks are exact over F_7 (modular Gaussian
  elimination), and exact comparisons use Fraction arithmetic in Q(rho).
- The exhaustive 1-block check covers symmetric fitting matrices only; asymmetric and
  variable-block cases are covered by the general proof plus a random screen (no
  exhaustive asymmetric search was run, per brief's ban on re-running non-symmetric
  Haemers minrank on C7^2).
- Explicit tensors are given for k=1..4; general-k claims follow from multiplicativity
  and the all-k subspace certificate rather than explicit enumeration.
- Verdict is **KILL**: fractional Haemers over F_7 (and its block variants) is a
  valid, multiplicative upper-bound point at 7/2 > theta(C7); it cannot move the
  Theta(C7) corridor. No open survivor.
