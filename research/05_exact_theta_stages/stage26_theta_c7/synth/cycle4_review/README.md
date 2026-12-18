# Independent checks for cycle four

## Physical lower bound

The 700-coordinate packing has strict endpoint **3.258840750715091243438808121824**. The certificate appends 42 physical rectangles and exchanges 599 individual five-coordinate words in incumbent factors. The exchanges preserve each affected rectangle's cardinality and increase the number of words outside the ordinary neutral neighborhood. The additions have the following sizes. The three width-seven books use the same two rectangles. [Full physical factors and rows](physical_rows.json) · [Original-row edits and terminal integer](../../primal/cycle4_physical/physical_changes.json)

| Side book | New rectangles | Total added words |
| --- | ---: | ---: |
| Shared width seven, and each of the two width-seven role overrides | 2 per book | 55,138,304 per book |
| Shared width nine | 18 | 13,646,656,113,178,368 |
| Width-nine horizontal override for operands 155 and 15 | 18 | 11,652,763,144,302,336 |

The independent verifier reconstructs the frozen 700-coordinate packing from the original physical catalogs. It then applies edits by source, source row and factor slot, retaining the given edit order within each original row. Each resulting factor is checked in the five-dimensional heptagon graph. Fresh catalog indices give every changed rectangle its own book-specific selection. Shared and role-specific counts are recomputed from actual points.

The final replay accounts for all **205,088,467** unordered side-rectangle pairs, the recursive separation identities, and all **242,011,000** terminal pairs. Pairwise separation proves that the Cartesian-product counts sum without duplicate physical words. The checker recomputes the 360-digit mass and confirms both integer inequalities bracketing its 700th root at 30 decimal places. [Independent verifier](verify.py) · [Exact replay output](result.json)

Run the two verifiers from `research/05_exact_theta_stages/stage26_theta_c7`. Set `SRC` to the absolute directory containing the pinned Ahmed and Sparks checkouts from the [physical source recipe](../kernel700/README.md#reproduction).

```sh
python3 -B primal/cycle4_physical/verify_changes.py "$SRC/ahmed" "$SRC/sparks" \
  synth/cycle4_review/physical_rows.json primal/cycle4_physical/physical_changes.json
python3 -IB synth/cycle4_review/verify.py "$SRC/ahmed" "$SRC/sparks" \
  --edits primal/cycle4_physical/physical_changes.json
```

## Exceptional pairs in dimension fourteen

If a code in `C₇¹⁴` contains two words whose signed-coordinate difference has nonzero absolute entries `(2)`, `(3)` or `(1,3)`, it has at most **19,573,093** words. Let `a=1/(2cos(π/7))`. The heptagon Gram matrix has diagonal one, entries `a` on edges and zero elsewhere. Its tensor powers represent distinct codewords by orthogonal unit vectors, and the constant handle with all correlations one has squared norm `θⁿ`, where `θ=7/(1+2a)`.

In the coordinates where the exceptional pair differs, retain the sites outside both closed neighborhoods. For displacement two they are 4 and 5, with handle `(v₄+v₅)/(1+a)`. For displacement three only site 5 survives. For displacement `(1,3)` the rational coefficients in the verifier give a handle with correlation at least one on all 31 residual sites. All coefficients are positive. The checker encloses `a` between `5549581320873/10¹³` and `5549581320874/10¹³` using its cubic equation. Lower endpoints bound correlations and upper endpoints bound squared norm. For each displacement of dimension `k`, the resulting handle `h` satisfies `2+‖h‖²<θᵏ−3/100`.

Let `z` denote the common tail of the two words. Write `g` and `g′` for the constant handles on their differing and common coordinates. The residual handle in dimension fourteen is

$$h\otimes v_z+g\otimes(g'-v_z).$$

Its summands are orthogonal because `⟨g′,v_z⟩=1`. Its correlation at `(x,y)` is `1+⟨v_z,v_y⟩(⟨h,v_x⟩−1)`. If the tail correlation is positive, membership in the remaining code forces `x` into the checked residual set. Thus every remaining codeword has correlation at least one. Bessel's inequality bounds their number by the squared norm. Restoring the two exceptional words yields `|C|<θ¹⁴−3/100<19,573,094`. [Independent rational check](check_pair_upper.py)

## The exception-free theta-prime relaxation

Strengthen the graph by also declaring the three exceptional differences confusable. Schrijver's graph parameter `θ′` for this strengthened graph still equals `θⁿ` in every dimension `n≥4`. The independent checker reconstructs the physical kernel on every sorted cyclic-distance shape in dimensions 4, 5, 6 and 7, respectively 35, 56, 84 and 120 shapes. It uses the declared spectral weights and a separate real-cyclotomic basis `1,t,t²` with `t=2cos(2π/7)` and `a=t²−1`. For each fixed physical shape it sums the characters over signed permutations of each frequency. Its recursion fixes a physical coordinate and deletes one occurrence of its assigned frequency. It checks positive spectral weights, kernel value one at the origin, zeros on every forbidden difference, and nonnegative values on every remaining shape. [Spectral inputs](../../dual/cycle4_upper/exception_free_certificates.json) · [Independent orbit calculation](check_pair_upper.py)

After division by `7ⁿ`, the resulting positive semidefinite, entrywise nonnegative translation kernel has trace one and is a primal feasible matrix for `θ′`. Only the trivial character contributes to its objective, giving `7ⁿ/(1+2a)ⁿ=θⁿ`. Tensoring the four base certificates covers every `n≥4`. A nonzero ordinary confusable difference gives a forbidden projection in some block. A single exceptional coordinate remains exceptional in its own block. For a split `(1,3)` the blocks containing its two coordinates each have a zero kernel value. The Lovász bound for the physical graph gives the matching upper estimate. This computation establishes the relaxation value for exception-free codes. The integer cap in the preceding section applies to codes containing an exceptional pair.

Run `python3 -IB synth/cycle4_review/check_pair_upper.py` from `research/05_exact_theta_stages/stage26_theta_c7`.
