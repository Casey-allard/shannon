# qd-p4-w20 — Group tensors `f(x+y+z)` on `(Z/7)^d`, exact `F_p` ranks, and the `C7^⊠3` diagonal-method screen

**Verdict: KILL (honest negative).** No genuinely new multi-copy/asymmetric upper bound on
`α(C7^⊠3)` arises from the group-tensor family `T_f(x,y,z)=f(x+y+z)` on `G=(Z/7)^d`.
No bound below `θ(C7)^3 = 36.517666` or `α(C7^⊠3)=33` is produced; no corridor movement.

## What was computed (exact, integer arithmetic)

`group_tensor_ranks.py` (pinned Python, `-B -W error`, <9 s) builds
`T_f(x,y,z)=f(x+y+z)` on `G=(Z/7)^d` (`d=1,2,3`; `|G|=7,49,343`) for four natural
functions supported on the problem's difference geometry
(`B={0,±1}^d`, adjacency box):

| `d` | `f` | support | `F_2` | `F_3` | `F_5` | `F_7` | `F_11` | `F_29` | `F_43` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | `delta0` | 1 | 7 | 7 | 7 | 7 | 7 | 7 | 7 |
| 1 | `1_B` | 3 | 7 | 6 | 7 | 7 | 7 | 7 | 7 |
| 1 | `1_{G\B}` | 4 | 6 | 7 | 7 | 7 | 7 | 7 | 7 |
| 2 | `delta0` | 1 | 49 | 49 | 49 | 49 | 49 | 49 | 49 |
| 2 | `1_B` | 9 | 49 | 36 | 49 | 49 | 49 | 49 | 49 |
| 2 | `1_{G\B}` | 40 | 48 | 37 | 48 | 49 | 49 | 49 | 49 |
| 3 | `delta0` | 1 | 343 | 343 | 343 | 343 | 343 | 343 | 343 |
| 3 | `1_B` | 27 | 343 | 216 | 343 | 343 | 343 | 343 | 343 |
| 3 | `1_{G\B}` | 316 | 342 | 217 | 343 | 343 | 343 | 343 | 343 |

Entry = exact `F_p` rank of the circulant `C[x,s]=f(x+s)`, which is **exactly** the
`F_p` rank of every one of the three mode flattenings of `T_f`
(columns with equal `y+z=s` coincide; every `s` occurs).  No floating point is
used in any rank decision.

Exact structural facts checked by the script:

1. **Fourier diagonalisation (semisimple regime).** If `char p ∤ |G|`, then over the
   splitting field `T_f` is `GL`-equivalent, via the character basis, to the diagonal
   tensor with entries `\hat f(ξ)`. Hence **tensor rank = slice rank = partition
   rank = #\{ξ : \hat f(ξ) ≠ 0\} = rank(C_f)`**. For `p ≡ 1 (mod 7)` the characters are
   already in `F_p`; the script independently computes `\#{ξ:\hat f(ξ)≠0}` in `F_29`
   and `F_43` for all 12 cases and asserts equality with the modular Gaussian rank
   (`PASS`). For `p=2,3,5,11` the modular rank is the exact base-field flattening
   rank and equals the Fourier support over `\overline{F_p}`; the rank over the base
   field is at least that value (`p=7` is the non-semisimple characteristic-7 case:
   only the flattening rank, `rank(C_f)`, is recorded there).
2. **`C7`-box Fourier collapse mod 3.** `1_B` has exact Fourier support `6^d` in
   characteristic 3 (`rank(C)=6^d` for `d=1,2,3`: `6,36,216`), and full support
   `7^d` over `F_2` and `F_5`; no characteristic gives a rank drop for `delta0`.

## Main structural no-go (proved + machine-checked for `d=1,2,3`)

**Theorem.** For every `d ≥ 1` and every field, **no nonzero group tensor**
`T_f(x,y,z)=f(x+y+z)` on `G=(Z/7)^d` is weakly fitting (or clique-fitting) for
`C7^⊠d`.

*Proof.* Weak fitting requires `T_f(u,u,u)=f(3u) ≠ 0` for all `u ∈ G`, and
`T_f(x,y,z)=0` whenever the distinct elements of `{x,y,z}` are pairwise
non-adjacent in `C7^⊠d`. Fix any `u` and any coordinate `i`, and put
`a = 2 e_i`, `x = u-a`, `y = u`, `z = u+a`. In `Z/7`, the pairwise differences
are `±a` and `±2a`, i.e. `±2 e_i` and `∓3 e_i`; neither lies in the adjacency
box `B={0,±1}^d`. Thus `{x,y,z}` is an independent triple, yet
`T_f(x,y,z) = f(x+y+z) = f(3u) = T_f(u,u,u) ≠ 0`, a contradiction. ∎

The script checks all `7^d·d` such triples (`7, 98, 1029` for `d=1,2,3`):
pairwise differences outside `B`, sum `≡ 3u`, **0 violations**.

Consequence: the standard sound inequality `α(G^⊠d) ≤ pr(T) ≤ sr(T)` for
weakly fitting tensors (prior gen-2 Proposition 3.2 / `wsr`,`wpr`) **does not
apply to any nonzero group tensor**. The only remaining diagonal route is the
tree/clique-fitting class already closed in Bucket 30 / gen-2 Theorem 10:
`pr(T) ≥ minrk(C7^⊠3) ≥ H_f(C7)^3 = (7/2)^3 = 42.875`, which is above
`θ(C7)^3=36.517666` and above `α=33`; that route cannot beat the closed
Lovász/theta wall either.

## Cap-set / 3-AP connections and CLP comparison (closed buckets)

- The CLP/cap-set 3-AP tensor is `T_AP(x,y,z)=f(x+z-2y)`. Since `y↦-2y` is an
  invertible linear map on each mode, all three tensor ranks of `T_AP` equal
  those of the symmetric group tensor `f(x+y+z)` over any field. In
  characteristic 3 the two relations coincide (`-2 ≡ 1 mod 3`), which is why
  `1[x+y+z=0]` is diagonal on cap sets there.
- In characteristic 7 the symmetric tensor `f(x+y+z)` has diagonal
  `f(3a)=f(0)` only at `a=0` (3 is invertible), so it is **not** diagonal on
  3-AP-free sets; the correct 3-AP tensor is the mode-twisted form above.
  Its single-copy polynomial/slice-rank bound over `F_7` is the already-screened
  Bucket 11 result (degree `D≤9` infeasible, first feasible `D=10`, rate
  `Γ_7(10/3)=7.000000`). Bucket 8's characteristic-`p` `P_3` slice-rank screen
  and Bucket 30's diagonal-slice Haemers floor `7/2` also cover this family.
- No multi-copy/asymmetric lift is obtained: in splitting characteristics all
  three ranks are pinned at the Fourier support (`=rank(C_f)`), and in
  characteristic 7 the group tensor only reproduces the closed single-copy
  flattening/CLP data.

## What closed assumption is broken?

**None.** The attempted new assumptions were (i) weak-fitting without tree
fitting and (ii) an asymmetric/multi-copy tensor-rank lift. (i) is impossible
for nonzero group tensors (theorem above); (ii) does not arise because the
splitting-characteristic ranks collapse exactly to the single-copy Fourier
support, and the non-splitting `F_7` value is only the closed flattening rank.
This is a kill of the group-tensor ansatz, not a corridor claim. Overlaps with
peer scopes: none — `w16` (asymmetric subrank/slice lifts), `w17` (CLP/Hasse),
`w18` (flattenings/Koszul–Young), `w19` (Strassen), `w01–w05` (fractional
Haemers); this seat only screens the additive group-tensor family
`f(x+y+z)` and reports exact ranks.

## Files / reproduction

- `group_tensor_ranks.py` — runnable exact computation
- `group_tensor_ranks.out` — captured stdout (all rows + PASS)
- `group_tensor_ranks.json` — machine-readable ranks, no-go counts, verdict
- `group_tensor_ranks.err` — empty stderr
- `submission.json` — structured deliverable

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error group_tensor_ranks.py > group_tensor_ranks.out
```

No `__pycache__`, no binaries, no git commands, no protected paths touched.
