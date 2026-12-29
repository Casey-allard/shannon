# A physical decoding check for Ocean

We use the [pinned Ocean data of Rethna Pulikkoonattu and Pavan Shivaram](OCEAN.md) and their choice of tables, public plans, substitutions and terminal patterns. Our proof treats the extracted lists as an untrusted proposed code. We check separation directly and evaluate its weight separately. The rate test below varies the rational argument. This is a written proof with computation, outside Lean.

## What is being counted?

A partial word specifies some pitches in a common finite layout. Two words must differ by ±2 or ±3 modulo seven in some position fixed by both. This condition survives any completions. Equivalently, for two fully specified five-pitch blocks, their boxes obtained by adding all binary five-vectors modulo seven must be disjoint. Each generated alternative must be separated even when two alternatives have the same statistics.

[Extraction](../checks/ocean_extract.py) assigns different identifiers to physically different block lists even when their four-sign counts agree. It outputs 83,741 nodes including unused nodes, 124 physical lists and 299,592 rows in 4,240 plans. Only the resulting pinned data and two pinned JSON files are premises of the independent checks. No assertion about correctness of the optimizing compiler is needed.

## Public coordinates

Remove exits 700 and 11554 (little-endian base seven). Use the ordinary reference $E=N$ and $O=A\cup D$ with sizes 320 and 45. Their union is separated. A width $k$ reference is even if an even number of its blocks lie in $O$. Write
$$f(a,b,c,d,e)=(4-a,5+c,4-e,-b,2+d)\pmod7.$$
This is an isometry of order four preserving the exit set. For each of the four successive images starting at the identity, record +1 if compatible only with even, −1 only with odd, and 0 if compatible with both. Compatibility means that some reference word lacks a separating pitch. The checks exclude the fourth possibility on every starting block. Independent choices of reference blocks make signs multiply across disjoint intervals. Any free whole block permits both parities. Applying $f^q$ cycles the four entries left by $q$.

Start every slot with the corresponding full reference product. In each new round, read only the previous round. Each plan row combines a private label string with a public expression. On the public interval use the following semantics.

* A physical list occupies one block. A wildcard leaves an interval free. A sum takes alternatives, a product concatenates. Widths inferred by intersection for sums and addition for products have unique splits at every reachable product in its context.
* An earlier slot reserves its whole public interval, including its internal stars. Carry its private coordinates along unchanged. Emit its public part unchanged or acted on by $f$. Partition by whether the **fourth emitted sign** is −1. The negative part is separated from $f$ of the even reference since its inverse image is compatible only with odd.
* Before completion a filter tests the first sign of the occupied part, treating free intervals as multiplicative identities. Flags 0 and 1 select the complement of +1 and +1 respectively. Flags 2 and 3 select zero and nonzero.

Within one plan allocate the same auxiliary positions for every occurrence of the same earlier slot at the same absolute public interval and orientation, including both halves. Allocate separate spare intervals to distinct keys. Pad unused positions by stars. Product factors use disjoint keys. Thus complementary filters on the same expression partition one separated family with identical placement. The same holds for the two parts of a call. Every layout is finite by induction.

[Decoding](../checks/ocean_decode.py) checks physical boxes, exit avoidance, signs, all sibling pairs in sums and all pairs of rows lacking a private witness. For products one aligned separating factor suffices. For unequal groupings, split at common boundaries, expand sums universally and allow filters to be dropped when proving separation of supersets. To use the negative-part rule above, certify actual membership in the rotated even reference by inverse rotation of each physical block and multiplication of its parity. Unknown membership contributes 0, which cannot certify this rule. The remaining primitive tests are disjoint boxes and complementary partitions. All 4,240 plans passed with 43,771 reachable node-width pairs and 14,049,866 distinct cached comparisons in apart.

Only after a raw alternative is chosen, fill the unreserved positions in increasing order according to its free count and sign bin. Use a rotated initial product, a rotated earlier slot with fresh auxiliary space, or leave the positions entirely free, resetting the four signs to zero when any free block remains. Earlier witnesses survive. Distinct fillings of a single alternative separate by induction. This use of shared coordinates explains why a per-block sign count alone would be insufficient.

## Private coordinates

[The weight checker](../checks/ocean_mass.py) also proves the private induction. Each role denotes a separated family. Each edge in full requires cross separation. At exposed subtrees also maintain the ordinary roles and edges in plain. At a leaf the checker explicitly unions disjoint boxes and checks all required edges in each orientation, exchanging A with D and H with V together. It checks both encoded and unencoded alphabets.

For a join interpret each two-letter term as a product, with star denoting one empty choice. The function join checks each distinct pair of terms within a role and every pair across a required edge for a separating child. At joins with slot positions, the left child carries an unencoded ordinary reference on its physical blocks. At each active position place a previous slot on those blocks, with its own auxiliary space shared by its two halves. Here the partition uses the **first** sign, without rotation. This proves exactly the extra edges pq, rs, uv and qN, sN, vN when used. No separation between unrelated slots is assumed.

On an exposed subtree the right child is plain, with no active slots. There T,I,G coincide with N,A,D by induction. The checker verifies this substitution on plain trees and checks the ordinary recursion on exposed trees. In particular N is NN plus all four products of A,D with A,D. The union of A,D is odd by the other two recursions. This proves the reference invariant without assuming T equals N on an active subtree. Ordinary roles in this recursion use no auxiliary positions. At a join without slot positions only the full relation is needed. Use the same private trees across all rows, disjoint from the public layout. The terminal triples are checked pairwise against full. They contain no stars and each role fixes at least one block by descent through an occupied right factor.

## Prefixes and the rate

First reserve 21 aligned blocks per encoded private leaf. The checker finds 30 isolated words in the reduced seed alphabet, removes them from the ordinary choices on those leaves and allows zero through twenty of them before a final ordinary choice. Such positions are never exposed to public substitution, since every left child of a join with slot positions is unencoded. Next reserve 13 aligned blocks per block everywhere, allowing zero through twelve universal exits before each occupied block. All other blocks avoid both exits, also after rotation. Pad by stars. At a previously separating position, differing prefixes separate at the first mismatch or the first unmatched exit. Equal prefixes preserve the ordinary witness. The same argument distinguishes alternative encodings of a single word.

Thus a fixed block costs $z=t^{-5}\sum_{j=0}^{12}(2t^{-5})^j$, and an encoded leaf choice costs $z\sum_{j=0}^{20}(30z)^j$. The checker sums over alternatives and multiplies on products using nonnegative integer units of $2^{-192}$ with divisions rounded down. Splitting a histogram by subtraction removes an exact subsum of its integer bins. The remainder is the sum of the retained lower bounds. Terminal weight therefore bounds $\sum_w t^{-d(w)}$ from below, where $d(w)$ counts fixed pitches.

For common layout length $M$ and $a_n=\alpha(C_7^{\boxtimes n})$, fill all free coordinates and the tail independently for each partial word. Then $a_n\ge\sum_w a_{n-d(w)}$ for $n\ge M$. If the weight exceeds one it still does at some $r>t$ by continuity. Since $d(w)>0$, induction gives $a_n\ge r^n\min_{j<M} a_j r^{-j}$. This is the step that gives a strict Shannon capacity bound.

## How far can tuning go?

The [Champagne cover](EXTERNAL.md) assumes a fixed allowed alphabet per position. Ocean allows message-dependent rotations. Closing all private seed words and public lists under all four rotations gives 1,352 words. The old witness misses 210. We solved the enlarged output-cover LP and recovered rational values by elimination on its support. The [new certificate](../data/ocean372.txt) and [integer check](../checks/ocean_cover.py) suffice without a solver. Its first line gives a denominator $D$. The remaining 1,285 output cells have positive weights summing to $372D$, and every allowed box contains weight at least $D$.

Independently sample a cell at every block with probabilities proportional to these weights. A partial word with $b$ occupied blocks accepts with probability at least $372^{-b}$. Different messages accept disjoint events. Thus **even arbitrary schedules** restricted to these whole blocks and whole stars have weight at most one at $372^{1/5}=3.26669500135\ldots$. This includes both prefix operations. It rules out reaching the Lovász value by tuning this grammar. It says nothing about arbitrary five-pitch blocks or cuts inside blocks. The [322-word core test](../G111.md#exact-answer-for-the-proposed-core) gives an even smaller ceiling for that particular alternative.

## Reproduction

Set OCEAN to the external directory at the [pinned revision](OCEAN.md). From the campaign directory with Python 3.11 or later, use fresh processes. Only the candidate generator and optional comparison import third-party project code. The two verifiers and cover check read data only.

~~~bash
checks="$PWD/checks"
tmp=$(mktemp -d)
cd "$OCEAN"
python3 -I -B "$checks/ocean_extract.py" "$tmp/atoms.json"
python3 -I -B "$checks/ocean_decode.py" "$tmp/atoms.json"
python3 -I -B "$checks/ocean_cover.py" "$tmp/atoms.json"
python3 -I -B "$checks/ocean_mass.py" "$tmp/atoms.json" 3.25885888368975 2247
python3 -I -B "$checks/ocean_route.py" "$PWD" 2247 325885888368975
~~~

The generated file digest is d8a178f266b873faebd135fa4d8d4593f5354af73d1245ec74e1d0d06c81dfa7. Two extractions agreed byte for byte. The independent arithmetic run used the development version of the evaluator. The packaged version adds digest, route, label and ordinary induction checks. We compared the arithmetic functions and checked all private templates and the first three integer checkpoints with the packaged version. The full public decoding check ran separately.

The upstream integer comparison reproduced the published margin at 3.25885888350982. At 3.25885888350983 with only 1,950 rounds it reproduced the positive [earlier intermediate result](OCEAN.md). At **3.25885888368975** with 2,247 rounds its lower excess numerator was 29861845120966546815381649855357987253455561 at scale $10^{50}$.

The separate fixed-point calculation at this higher rate gives excess at least
$$
1874458398306673969727122649238488044934616099296658/2^{192}>0.
$$
This proves $\Theta(C_7)>3.25885888368975$ by the finite filling argument above. The difference from the public Ocean rate is 0.00000000017993. The extra digits measure slack in the same construction. They do not establish the optimal rate of this schedule.

## Repeated final route

At rate 3.258858884 the [instrumented comparison](OCEAN.md) on Wick gave the following signed excess numerators at scale $10^{50}$. Each round beyond 2,247 repeats the final route, reading only the previous round. The same separation induction applies at any finite depth.

| Depth | Numerator |
|---:|---:|
| 2247 | -4096075675116895684032755205213694406585830782 |
| 4282 | -1600455934998120317567513860948292406559786 |
| 4283 | 1906498769922250047068425394176805364477836 |

The independent run at the same rate gave the exact lower excess
$$
119672867371915279861625733116548711669722053130716/2^{192}>1.90649\cdot10^{-8}
$$
at depth 4,283. The numerator at 4,282 was $-100462247269866137905723879469263175568488361817817$. The wrapper used the committed evaluator with only the loop, reporting and exit condition changed to continue until positive or no longer increasing after the schedule. The 2,084 common checkpoints agreed in sign, with absolute discrepancy below $1.3\cdot10^{-27}$ by integer cross multiplication. These checks include every round from 2,247 through 4,283. Only the positive lower certificate at the specified finite depth is needed.

**Conclusion.** $\Theta(C_7)>3.258858884$. This exceeds the [public Ocean figure](https://teorth.github.io/optimizationproblems/constants/9a.html) by 0.00000000049018, using 2,036 additional copies of the last route. The unrestricted upper bound remains unchanged. This computation is outside the Lean project.

A negative lower estimate does not determine the sign of the true weight. Reproduce at depth 4283 by changing the two arguments of ocean_mass.py to 3.258858884 and 4283 or using 4283 and 325885888400000 with ocean_route.py.
