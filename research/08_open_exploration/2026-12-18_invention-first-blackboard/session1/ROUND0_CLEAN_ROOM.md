# Round 0 clean-room pack — Θ(C₇)

**Read only this document. Do not read other files in this repository, do not search the
archive, and do not use the web during Round 0.**  This is the protected generation round.
Ideas are allowed to be wrong, half-formed, or familiar-sounding; the point is to create
objects and questions, not to audit them.

## 1. The problem

Let `C7` have vertex set `Z/7Z = {0,1,...,6}` and edges between consecutive residues
(`i ~ i+1` mod 7).  For `n >= 1`, the **strong product** `C7^{⊠n}` has vertex set
`(Z/7Z)^n`; two distinct words `x,y` are adjacent iff in every coordinate `x_i-y_i` is
`0`, `1` or `-1` mod 7.

A **code** is a set of words with no two adjacent (equivalently, no two confusable).
Let `alpha(C7^{⊠n})` be the maximum code size.  The Shannon capacity is

```
Theta(C7) = lim_{n -> infinity} alpha(C7^{⊠n})^{1/n}
          = sup_n alpha(C7^{⊠n})^{1/n}.
```

The limit exists by Fekete because `alpha(G^{⊠(m+n)}) >= alpha(G^{⊠m}) alpha(G^{⊠n})`.

**Goal.** Determine `Theta(C7)`.  The open possibility is that it is strictly below the
Lovász theta value `theta(C7)`, or that it equals it.

Known exact small values:
`alpha(C7) = 3`, `alpha(C7^2) = 10`, `alpha(C7^3) = 33`.

Certified bounds:

```
3.2588407547461085 < Theta(C7) <= theta(C7) = 7 cos(pi/7)/(1+cos(pi/7)) = 3.3176672073940954.
```

So the unknown gap is about 1.8% wide.  The question of whether `Theta(C7) < theta(C7)` is
open.

## 2. A positive template: Lovász's C5 proof

For C5 (`Z/5Z`, adjacent mod ±1), `alpha(C5)=2`, and a partition into five independent
pairs gives `alpha(C5^2) >= 5`; the code `{(i, 2i mod 5) : i in Z5}` has size 5 and is
independent (for a nonzero difference `d`, either the first coordinate differs by ±2 or
the second does).

Lovász's theta bound gives an upper bound for every graph and is multiplicative under
strong products:

- For unit vectors `u_i` and a unit handle `c` with `u_i ⟂ u_j` whenever `i,j` are
  nonadjacent, any independent set `S` satisfies
  `|S| min_i <u_i,c>^2 <= sum_{i in S} <u_i,c>^2 <= 1`, by Bessel's inequality.  Thus
  `alpha(G) <= 1/min_i <u_i,c>^2`; `theta(G)` is the minimax value
  `min_{(u,c)} max_i 1/<u_i,c>^2` over all orthonormal representations, and
  `theta(G ⊠ H) <= theta(G) theta(H)`.
- For C5, take `u_i = (cos phi, sin phi cos(2 pi i/5), sin phi sin(2 pi i/5))` and
  `c = (1,0,0)`, with `cos^2(phi) = 1/sqrt(5)`.  Nonadjacent vertices (difference ±2)
  are orthogonal because `cos^2 phi + sin^2 phi cos(4 pi/5) = 0`.  This gives
  `theta(C5) = sqrt(5)`.
- Hence `sqrt(5) = 5^{1/2} <= Theta(C5) <= theta(C5) = sqrt(5)`, so `Theta(C5)=sqrt(5)`.

This is an example of a successful mechanism, not a restriction on the methods you may
invent.

## 3. Useful elementary facts (free to use or ignore)

- `alpha(G ⊠ H) >= alpha(G) alpha(H)`.
- If a graph parameter `f` satisfies `f(G) >= alpha(G)` for all graphs and
  `f(G ⊠ H) <= f(G) f(H)`, then `Theta(G) <= lim_n f(G^{⊠n})^{1/n} <= f(G)`.
- `alpha(C7^{⊠n})` is an integer; if `Theta(C7) = theta(C7)` the limit need not be
  attained at any finite `n`.
- The clique number of `C7` is 2 (C7 is not self-complementary).

## 4. What Round 0 asks for

Without filtering and without looking anything up, write:

1. **10 restatements** of the problem in different languages (spectral, combinatorial,
   probabilistic, geometric, algebraic, algorithmic, logical, physical, ...);
2. **10 new definitions / objects / invariants** — a name, a precise definition, one
   first property or question, and a small example if possible;
3. **5 conjectures or identities** with explicit quantifiers;
4. **3 wild analogies or translations** from outside graph capacity, formalized enough
   that someone could try to test them;
5. **3 "if I had a genie" requests**: the missing object/theorem you would most like to
   have.

Do **not** include prior-art checks, "why this is already known", kill/keep rankings, or a
falsifier column.  Those belong to a later round.  Mark speculation as speculation.
