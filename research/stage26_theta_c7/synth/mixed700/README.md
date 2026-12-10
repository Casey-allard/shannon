# Independent physical audit of length-700 codes

The strongest audited construction has

$$3.258840750512030026069398059684 < M^{1/700} < 3.258840750512030026069398059685.$$

Six new Cartesian product rows at widths seven, eight and nine give this endpoint. The verifier rebuilds 433 physical families, checks 204,579,724 side-row pairs and all 242,011,000 terminal pairs, and records the exact 360-digit cardinality. The row packet has SHA-256 `c1c8b8f9f3049302a426983987f51de9378aa8459fbf6a77b85dab414e5ffe1b`. [New physical rows](../../primal/mixed700/cycle3_appended_rows.json) · [Independent output](cycle3-appended-rows.json)

The preceding construction expands one physical factor from 26 to 45 five-coordinate words in each of two width-nine books. Its verifier checks that all 19 additions preserve independence, verifies outside counts, and then replays every side row and terminal rectangle. Its edit packet has SHA-256 `0dd5628da1ec5f4ac89b56d097357b1f78fcaa98b9ab2393c4b024924e6f63c3`. [Physical edit](../../primal/mixed700/cycle3_physical_extension.json) · [Independent verifier](verify_cycle3_extension.py) · [Exact result](cycle3-physical-extension.json)

The preceding construction uses three horizontal replacements for distinct operand classes at widths seven, seven and nine. Its physical replay verifies 204,543,578 side-row pairs, 433 family states and all 242,011,000 pairs of terminal rectangles. The combined role selector has SHA-256 `2c481c9800e5284f1a90f1fe5b70e986765ce497c6ffddaaeae6659a01a77941`. [Exact replay](cycle3-role-books.json) · [Selector](../../primal/mixed700/cycle3_role_masks.json)

The preceding construction changes a single horizontal width-seven book in three instructions. Its replay derives 427 physical family states, checks 107,078,647 pairs of side rows and proves separation for every pair of the 22,001 terminal rectangles. It gives **Θ(C₇) > 3.258840750499041103495688991451**. The role mask has SHA-256 `e31743c630c108f7906f59c1bb2f9151ab919610a81a306705f9127550ce5abc`. [Exact cardinality and side counts](role-mincut-books.json) · [Role selection](../../primal/mixed700/role_mincut_masks.json)

The shared-book minimum-cut selection has 106,081,069 side-row pairs at widths 3 through 9. The replay derives its 425 physical family states and proves separation for every pair of the 22,001 terminal rectangles. Its exact root lies strictly between `3.258840750499006377651695167198` and `3.258840750499006377651695167199`. The shared mask file has SHA-256 `6749e9c7a5606ccc428c1fde0fece94218d2faecfd84c29b454dc4f20ff4e29e`. [Exact cardinality and side counts](mincut-books.json) · [Minimum-cut selections](../../primal/mixed700/mincut_masks.json)

## Earlier constructions

The role-specific code has a 700th root strictly between `3.258840750457388115736651264134` and `3.258840750457388115736651264135`. The selected-row code has an exact count whose 700th root lies strictly between `3.258840750456331762483223691858` and `3.258840750456331762483223691859`. The whole-book code has the corresponding bracket `3.258840750238792847802290239647` to `3.258840750238792847802290239648`. The lower endpoints apply to the Shannon capacity of the seven-cycle. The upper endpoints apply to the individual witness roots.

| Audit quantity | Whole books | Selected rows |
|---|---:|---:|
| Pairs of side rows checked, widths 3 through 9 | 105,833,469 | 105,918,423 |
| Verified five-letter blocks per terminal word | 140 | 140 |
| Physical family states | 425 | 425 |
| Pairs of alternatives in distinct internal union states | 1,511 | 1,511 |
| Terminal rectangles / distinct permitted terminal labels | 22,001 | 22,001 |
| Pairs of terminal rectangles checked | 242,011,000 | 242,011,000 |

The full 360-digit cardinalities and the physical sizes and outside counts for each side book are in the two replay outputs. [Whole books](whole-books.json) · [Selected rows](component-books.json)

## Physical counting argument

Call a pair of words close if every coordinate differs by 0 or ±1 modulo seven. This includes equality. Two sets are separated when they contain no close pair across the sets. A separated pair of sets is disjoint, and the union of pairwise separated independent sets is independent. Within a Cartesian product of independent sets, any two different words differ in a factor that separates them. Aligned Cartesian products are mutually separated if some slot has separated factors.

1. The replay recovers the seven base families from the BPZ seed and verifies each five-letter factor directly. It calculates the full closed neighborhood of each factor by enumerating the 243 offsets of each point. Labels in either donor library refer to the same audited state precisely when their complete physical sets agree. The original length-ten code is a union of separated two-factor rectangles. The code checks each of Inan’s 272 deletions for membership and every insertion against all retained and previously inserted points. The prescribed maps are coordinate permutations with coordinatewise reflections and translations on the cycle, so they preserve closeness.

2. A side row denotes a Cartesian product of physically independent five-letter factors. For each row the replay starts with the bits of all predecessor rows. For each slot it clears the bits corresponding to a separated factor in that slot. It requires the result to be empty. This checks every pair in the selected book, including pairs whose rows came from different sources. Consequently one can sum the products of the factor cardinalities to count physical vertices. The same pair test is used for the terminal rectangles.

3. Each ordinary neutral family consists of products with even parity, with seed `N` assigned even and `A` or `D` assigned odd. The replay checks this directly on the binary substitution, and reversing the ports preserves `N` and the union of `A,D`. For each transformed five-letter point compute the set of parities for which it is close to the corresponding seed family. A product avoids the ordinary neutral family exactly when a factor admits no parity, or when all admit a single parity and their sum is odd. With per-factor counts `S` for all points, `U` for nonempty masks, `T` for singletons and `D` for the even-only count minus the odd-only count, the number outside is `product(S) − product(U) + (product(T) − product(D))/2`. A book's inside and outside subsets are separated because the book is independent and the subsets are disjoint. Its outside subset is separated from any ordinary neutral family of the same width by the parity test.

4. The replay builds the actual sets represented by each of the 264 instructions. Binary and ternary instructions produce explicit lists of Cartesian products. In a heterogeneous node, the neutral port consists of the auxiliary neutral port times right `N`, the horizontal outside set times right `D`, and the vertical outside set times right `A`. The new `A` and `D` use their corresponding auxiliary port times right `N`, together with the corresponding inside side set times right `D` or `A`. An ordinary node's own side partitions into `N` inside and `A,D` outside. Before accepting any union, the replay checks every pair of its constituent rectangles through its children. The terminal separation checks descend by the same rule to the physical seeds and the two verified flat-book predicates. This induction proves independence within each family and validates each sum and product used to compute its cardinality.

5. The terminal grammar expands each `K4a` word by `S3b` in positions one, two and four. Its 22,001 ten-port label words occur exactly once in the archived parent/tail layout. Every rectangle has the block lengths `(40, 80, 55, 40, 80, 55, 175, 40, 80, 55)`. The separation test covers every pair, so their sum of volumes counts distinct physical vertices. For each run the replay checks `L^700 < M × 10^21000 < (L+1)^700` by integer exponentiation. Concatenating independent copies of the length-700 set yields capacity at least `M^(1/700)`.

## Role-specific books

For an `h` instruction, both the outside and inside subsets in the horizontal role multiply the same right `D` family. The corresponding vertical subsets multiply the same right `A` family. When the right factors coincide, a valid physical witness on the left is therefore required. The verifier assigns the same book identity only to exactly equal inventories of canonical physical rows. It grants separation between inside and outside leaves only when their identities agree. Across different books another independently verified coordinate, or the outside-versus-ordinary-neutral predicate, must supply the witness. Flips simply reindex the resulting physical port families. All internal and terminal pair checks use the same recursive rule.

The first role-specific certificate replaces the horizontal side at ordered operand IDs `(33, 15)` and the vertical side at `(34, 0)`. The replay derives 3 and 9 affected raw instructions, respectively. The 2,401 parent layout and 22,001 terminal rectangles give the exact cardinality recorded in the output. Its 429 physical states pass 1,511 internal union-pair tests. The default and exceptional side books pass 115,444,821 row-pair tests. [Role-specific output](role-books.json) · [Role-specific masks](../../primal/mixed700/role_component_masks.json)

## Reproduction

Use Python 3.10 or later, the pinned Ahmed checkout at `312ee77f931dfef8236a60d63e6828c9f71e71d8` and the pinned Sparks checkout at `708730d9ba17032513c8e515c315d2201c7fe967`. The program verifies the hashes of all six upstream inputs and imports only the Python standard library. Ahmed supplies the BPZ, Inan and LVfa data and his H012 factor and row files. Sparks supplies the December 7 X002 factors and row files. The mixed selection is identified by SHA-256 `55236084a3a5f08f418c0430ea471ed7369d6f39159b6278771e3adffdc86001`. [Ahmed source](https://github.com/mustafa-sec/shannon-capacity-c7/tree/312ee77f931dfef8236a60d63e6828c9f71e71d8) · [Sparks source](https://github.com/zpsparks2026/falsifai-c7-shannon-capacity/tree/708730d9ba17032513c8e515c315d2201c7fe967) · [Selection](../../primal/mixed700/component_masks.json)

Run the following from this directory, substituting your checkout paths.

```sh
python -I verify_cycle3_extension.py replay.py /path/to/ahmed /path/to/sparks \
    ../../primal/mixed700/mincut_masks.json ../../primal/mixed700/cycle3_role_masks.json \
    ../../primal/mixed700/cycle3_physical_extension.json \
    --append ../../primal/mixed700/cycle3_appended_rows.json
python -I replay.py /path/to/ahmed /path/to/sparks \
    --selection ../../primal/mixed700/mincut_masks.json \
    --roles ../../primal/mixed700/cycle3_role_masks.json \
    --lower 3258840750502150136322809799879
python -I replay.py /path/to/ahmed /path/to/sparks \
    --selection ../../primal/mixed700/mincut_masks.json \
    --roles ../../primal/mixed700/role_mincut_masks.json \
    --lower 3258840750499041103495688991451
python -I replay.py /path/to/ahmed /path/to/sparks \
    --selection ../../primal/mixed700/mincut_masks.json \
    --lower 3258840750499006377651695167198
python -I replay.py /path/to/ahmed /path/to/sparks
python -I replay.py /path/to/ahmed /path/to/sparks \
    --selection ../../primal/mixed700/component_masks.json \
    --lower 3258840750456331762483223691858
python -I replay.py /path/to/ahmed /path/to/sparks \
    --selection ../../primal/mixed700/component_masks.json \
    --roles ../../primal/mixed700/role_component_masks.json \
    --lower 3258840750457388115736651264134
```

This is a finite computational verification. The Python replay independently implements the geometric and counting checks. Each source checkout retains its own data attribution and license terms.
