# Use earlier choices when filling an Ocean slot

**Strict lower bound.** The schedule below gives $\Theta(C_7)>3.2588588840205$. It improves the previous [round-4,283 audit](OCEAN_AUDIT.md#repeated-final-route) by $2.05\cdot10^{-11}$. This remains well below the Lovász upper bound. The certificate is computational and the final transfer is a written proof.

## What changed

[Conditional reuse](REUSE.md) improved a five-group subalphabet. Its bottleneck was the assumption that choosing among those five groups would suffice to compete with the larger code. Apply the idea inside [Pulikkoonattu and Shivaram's Ocean construction](OCEAN.md) itself. Their [public benchmark and earlier optimization history](https://teorth.github.io/optimizationproblems/constants/9a.html) already include reverse-mode trajectory selection. Here the variable is which earlier family supplies **each active pair of alternatives inside a private tree**, even when the same public plan is used throughout. No new source alphabet or public communication is needed.

Take the [audited inputs and conventions](OCEAN_AUDIT.md). A slot of width $k$ holds a family of partial words using $k$ public blocks and a finite private layout. A join in a private tree can replace an even/odd pair of alternatives by the two parts of such a slot on the left child's blocks. Both parts use the same source family. Which family is best depends on how much the rest of the tree uses each part. A family with a smaller total can give a larger final code.

The immutable schedule fixes these private choices whenever a plan recurs. I first changed 94 active indices in the [terminal forest](../data/ocean_terminal.json) by maximizing its weight one address at a time using the archived split masses of the audited round 4283. Those changes help in that state but hurt in some earlier states. For example, at 3.258858884001 the original and changed margins in round 3 are approximately −0.000505733 and −0.000507132. This is why moving the same final assignment to the opening rounds is unsafe as an optimization heuristic.

## The adaptive schedule

Use the first 100 original routes. Then use the last route 1,182 times, changing the private choices in each repetition. Use the changed terminal forest with the last repetition's choices. The term adaptive refers to how the schedule was found. The entire codebook is specified before transmission.

The [certificate](../artifacts/ocean_slots.json.xz) is XZ-compressed JSON containing two equally ordered arrays. Each of 10,073 keys gives the original subtree, mode, private encoding flag and first member p, r or u of the pair. The corresponding list gives one earlier slot number per repetition, numbered from zero. Start from the original template on every lookup, including the 94 changes when looking up a terminal node. No rewrite changes a leaf, a join, a public expression or an inactive index. At a join without slot positions both children are ordinary private trees. Otherwise recurse on the left in spine mode unless already plain, always unencoded. The right uses the parent's encoding flag and is plain unless the parent is in main mode. These conventions remove any dependence on traversal order.

## Why the extra choices are legitimate

Induct on the round. Each available source has the specified width, is internally separated, and has the four public signs in the audit. A private replacement at an active pair chooses **one** previous source of the left width. Split it at first sign −1. The two parts separate because they partition that source with a single common placement. The negative part separates from N because its public word can only meet the odd reference. This proves the required edges pq and qN, or their counterparts rs and sN, uv and vN. An arbitrary new choice for a different pair need not separate from this one. The join checks never use such a comparison.

Different private choices can need different auxiliary lengths. At each node reserve space for the designated source, sharing it between its two parts. Pad unused positions by stars. Use disjoint private intervals for different product factors and keep the same private tree across all rows of a given plan. Thus a separating child stays aligned. Each exposed ordinary reference remains unchanged by the private choices. The checks of the full and plain relations in [the audit](OCEAN_AUDIT.md#private-coordinates) apply without alteration.

The public plans, including their previous-round calls, rotations, filters and completions, are unchanged. They require the inductive guarantees of previous sources and the private relations just verified. In particular the public proof does not require the same private substitutions to recur at successive depths. This proves the induction. The terminal triples separate by the full relation. Each has a fixed block by descent through a nonempty right factor.

For a finite layout of size $M$ let $d(w)$ count occupied pitches. A single strict test
$$
 \sum_w t^{-d(w)}>1
$$
is sufficient. Increase $t$ slightly while preserving the inequality. Fill the unused pitches of each word and the tail with a code of length $n-d(w)$. Induction on $n\ge M$ gives the strict bound on capacity as in the audit. No convergence of the slot iteration or of its search gradients is required.

## Integer evidence

At $t=3.25885888402$, starting with the initial reference products, the independent data-only calculation gave the following signed lower excesses. The common denominator is $2^{192}$.

| Round | Numerator |
|---:|---:|
| 1,150 | −221033540044978199347374126050284690015413479975651896 |
| 1,200 | 56982338450899067146553217425332070541094891618661588 |
| 1,282 | 7019538841865057492246229672235492056870263251201833318 |

The second calculation with Ocean's compiler and integer evaluator gave
$$
\frac{111827705488552851477451105725260295237951877141}{10^{50}}
$$
at round 1,282. The two lower estimates differ by less than $4.05\cdot10^{-31}$. Both full replays used the same compressed schedule, SHA-256 c0269ce1a4adae48defe8ea8d44ed089bc065b587fac7aac1dc5e20489c9bb2b. The search prototype and the standalone scripts have different input wrappers. The data-only standalone script was also compared at the changeover through round 150. The two full calculations share the mathematical construction. Neither is a Lean formalization.

At 1,282 the excess exceeds 0.00111827. This is a weight margin, not an additive capacity gain. The public separation replay checked 4,240 plans and 14,049,866 cached comparisons. The private checker verifies the 9,983 plan keys and the complete 10,073 keys including the terminal, with every choice in range for its width. A negative lower estimate at an earlier depth has no upper-bound implication.

## How the choices were found

For exploration only, approximate the last route as a differentiable map of the vectors of four-sign bin masses. At a split with candidates $(p_j,q_j)$ and downstream sensitivities $(a,b)$ choose a common index maximizing $a p_j+b q_j$. Accumulate derivatives when the same subtree is reused. Propagate the masses forward and a normalized vector of sensitivities through the transpose of the current derivative. Recompute the choices each round. This is a heuristic for the nonlinear recursion. Holding the choices fixed across ten successive rounds failed in a pilot at 3.2588588841. Neither a negative pilot nor an improving derivative bounds what other schedules can do.

The first search interpolated the opening state and gave some equal subtree keys separate variables because calls with implicit and explicit default arguments had different cache entries. Saving just one variable per key lost choices. The first 1,283-round export looked positive in memory but replayed with lower excess about −0.0289765 in both integer implementations. This failed export is excluded. The corrected search used the round-100 integer state at the tested rate and accumulated sensitivities at a single variable per key. Of the 10,073 keys, 9,333 change value during the schedule. A size or a derivative estimated during search is never used as a verification premise.

## Reproduction

Follow [Ocean reproduction](OCEAN_AUDIT.md#reproduction) through extraction and public decoding. In that same pinned directory run the following with the same checks and tmp variables.

~~~bash
python3 -I -B "$checks/ocean_mass.py" "$tmp/atoms.json" 3.25885888402 1282 --adaptive
python3 -I -B "$checks/ocean_adaptive.py"
~~~

The [first implementation](../checks/ocean_mass.py) reads data only. It chooses each index at the split, checks the width, and uses integer units of $2^{-192}$. The [second implementation](../checks/ocean_adaptive.py) checks the external manifest and imports Ocean. It rewrites the private trees before evaluation and uses Ocean's original integer arithmetic at scale $10^{50}$. Its public plans are compiled before any rewrites. The two implementations share the input witness and differ in compilation, treatment of the private choices, rounding and scale.

For the terminal-only control append --retuned to the original mass or route command instead. This leaves the routes unchanged. The [whole-block cover](OCEAN_AUDIT.md#how-far-can-tuning-go) still caps this alphabet at $372^{1/5}$, so the schedule cannot by itself resolve equality at the Lovász rate.

## Finer threshold on the same schedule

At $3.2588588840205$, the two lower excesses at round 1282 were respectively
$$
\frac{2577773127029483179241532990229864981826396221153486689}{2^{192}},
\qquad
\frac{41066295174052770316991617214162216074359094168}{10^{50}}.
$$
Both exceed .00041066 and their difference in absolute value is below $8\cdot10^{-31}$. This raises the previous certified threshold by $5\cdot10^{-13}$. No plan or choice changed. The first run supplied the trial as a decimal and the second used a wrapper on f2f0eab5 changing only the trial numerator and testing positivity in place of the old expected integer. Both integers are now pinned. In the same pinned directory run

~~~bash
python3 -I -B "$checks/ocean_mass.py" "$tmp/atoms.json" 3.2588588840205 1282 --adaptive
python3 -I -B "$checks/ocean_adaptive.py" --fine
~~~

## Where can another message fit?

[CONTACT](CONTACT.md) discussed missing contacts at individual substitutions. Drop its requirement that every particular reference contact lift in the same half. Ask a weaker question across **all** halves and all public rows together, allowing the contacting message to change.

**Public projection lemma.** Before expanding the two universal exits, fix any public plan from the 4,240 audited plans at any round. Consider any fully specified candidate on its public blocks such that each block separates from both exit words. Some member fails to separate from it everywhere on those blocks. This concerns the projection onto public coordinates only. The contacting member may differ on private positions. Consequently an additional message which leaves all private coordinates empty and obeys the same exit restriction cannot be inserted. The assertion extends to partial candidates admitting such a completion. It does not exclude a private distinction, a change of exits, or exchanges.

**Proof.** Give a single block its set of contacts among the 124 physical lists. The [decision diagram check](../checks/ocean_projection.py) computes these from the exact binary output boxes for every eligible input. There are 1,704 different sets and 44 inclusion-minimal sets. Each eligible block also touches the initial reference, proving the base case. The exit set is invariant under the public rotation, so the induction hypothesis applies to rotated earlier slots by rotating the candidate back.

At a fixed offset in the candidate choose one contacting member of each earlier source of the required width and orientation. Use the same choice in both halves of a call. A Boolean records the half receiving that witness. At a leaf the condition is membership of its list in the contact set. A wildcard accepts all. Products require both factors and sums require any summand. At each filter, given a contacting child, consistently select one such child witness for that expression, width and position before deciding which half accepts it. A Boolean for the child and the partition records this decision. When no child is available its Boolean is arbitrary. This construction proceeds in expression order. A filter never creates a contact on its own. The tests at this step refer to the raw expression before final completion.

For each plan the union over its public rows is identically true in the diagram, even allowing arbitrary assignments of the Booleans to the shared keys. For fixed Booleans the tests are monotone in the contact sets, so testing minimal sets suffices. A true expression gives a real contact on all occupied blocks by the consistent choices just described. Each private role is nonempty. The leaf lists are nonempty and each join role contains at least one term that uses neither half of a slot, so induction suffices even when some halves are empty. For a completion on the unused blocks apply the induction hypothesis to that subsequence of the candidate, or use the initial reference, or leave it free, as its rule specifies. This completes the induction.

Run the following in the pinned directory after extraction.

~~~bash
python3 -I -B "$checks/ocean_projection.py" "$tmp/atoms.json"
~~~

## When can an unused position carry data?

The projection lemma leaves open whether every public contact could be defeated on private positions. [CONTACT](CONTACT.md) required every old reference contact to survive in its own half. Drop that hypothesis. A different message can witness each new contact, and either half can supply it.

Work before the 13-block universal exit expansion. Complete the private 21-block leaves by including the all-escape BN alternatives of CONTACT. A candidate is eligible if every block of its fully specified layout separates from the two universal exits. This restriction applies also in auxiliary space. A partial candidate admitting such a completion inherits any impossibility of insertion. Contact means that no jointly fixed pitch separates the two messages.

**Private induction.** Assume every earlier slot has an eligible-candidate contact on its entire layout. On any left interval with an active pair, pick one such contact and retain just the letter of its half. Do this independently for all three pairs. Repeated choices of a given half throughout that join refer to the same placement. No term asks for two conflicting choices on the left. For an inactive pair, N and the union of A and D supply the two halves. At least one is touched since the ordinary reference is a product of the five-note references. Thus allowing any of the eight assignments is conservative even with inactive pairs.

Use the six minimal leaf sets in CONTACT with the ordinary aliases N,A,D included. At an exposed join retain these three ordinary roles via their own recursion. Close the leaf sets under all pairs of exposed children and the eight assignments, discarding supersets. The [checker](../checks/ocean_joint.py) obtains 36 minima. This also covers plain children because T,I,G there equal N,A,D and the same ordinary recursion applies. Next close the leaves under ordinary joins of two main children and joins with an exposed left child and main right child, again with arbitrary halves. This gives 12 minima. Each closure argument uses monotonicity of union and product in the contact sets. For all $12^3$ triples at least one of the 18 terminal rows is touched in all columns. This last step uses no information on tree sizes or repetition counts.

**Joint coverage result.** All 4,240 plans passed the following test. By induction from the initial references, every eligible candidate on a slot or the terminal forest contacts an existing message across the entire layout. This holds at every finite depth with arbitrary valid choices of earlier sources under the audited placement and partition rules. Therefore no eligible insertion can enlarge the completed family while retaining every message. The proof allows candidates outside the original alphabet. It leaves open exchanges, the missing prefix branches of the original incomplete family, candidates with no eligible completion and other layouts. This is a maximality result for a specific construction, with no change to the unrestricted capacity bounds.

**Public induction test.** For each plan and each combination of the 12 private profiles in its two or three columns, keep only rows touched in every private column. A missing column represented by a star accepts every candidate. Intersect row masks to perform this restriction. On the surviving expressions use the public projection diagram, taking every earlier call witness on its full layout. Its auxiliary positions are shared exactly as in the decoding proof. A filter on a child can still choose the same contacting member wherever its partition is tested. Completions use distinct auxiliary space and satisfy the same induction hypothesis on any unreserved subsequence. All private factors of the surviving row have compatible witnesses because their layouts are disjoint.

To test a union of diagram nodes, split at the earliest remaining variable. Keep every later node, replace all nodes at this variable by their corresponding children, and test every distinct branch. Constant true suffices and constant false contributes nothing. A successful subset covers any superset. This tests arbitrary choices of halves even when they cannot arise simultaneously. The base case is the eligible reference coverage in the projection check.

~~~bash
python3 -I -B "$checks/ocean_joint.py" "$tmp/atoms.json"
~~~

## G123 adversarial review

[G123](../G123.md) flagged two implicit checks. The pinned wildcard is a constant. Every private join term has an occupied right factor, so the descent proving positive terminal length works. Both conditions are now explicit assertions. Public decoding passed again on all 4,240 plans. The independent adaptive rewrite looks up each original template, mode, encoding flag and pair before replacing indices, starting afresh at every round. The changed terminal integers identify the templates for the final adaptive choices. The terminal-only control instead uses those integers literally. Its 4,283-round replay at 3.258858884001 gave positive excess in integer units of $10^{-50}$ equal to 405620712991424184183711892281166239911201136. This is below the adaptive endpoint.

Two proposed shortcuts fail. A four-pitch cylinder can be confusable with $3^4$ other four-pitch inputs including itself. The proposed count used $2^4$, the output box size, so its guarantee of at least 1,681 available cylinders does not follow. Direct enumeration with the pinned seed gives 781, 689, 777, 770 and 728 even-only cylinders avoiding the exits, in order of omitted coordinate, least significant first. Each omission excludes 162 cylinders from the exits alone. Releasing pitches also requires all the cross comparisons in the [deletion test](OCEAN.md#can-a-private-block-give-back-a-note).

For the upper direction, G123 varied axis and diagonal edge weights independently in a two-coordinate matrix with unit diagonal and zeros on distinguished pairs. Its tensor energy at a uniform independent set is the reciprocal size, but an unrestricted claim for real weights fails. A diagonal edge of weight $-2$ gives energy $-1/2$ on its uniform pair. For nonnegative weights the optimum upper estimate over both parameters already contains the original question. At both weights one, move all mass of any adjacent pair to whichever endpoint costs less. The quadratic part on this pair is constant at fixed total and the external contribution is linear. Repetition leaves independent support, so the simplex minimum on each tensor power is exactly the reciprocal independence number. The same holds for both weights at least one by monotonicity. This argument works on all calibration graphs. A finite scan alone supplies no uniform improvement.
