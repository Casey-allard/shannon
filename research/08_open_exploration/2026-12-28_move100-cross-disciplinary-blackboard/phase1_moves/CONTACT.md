# Which unused sequences can be filled in Ocean?

The [single reversal](FLIP.md) used two arrangements. The [earlier deletion test](OCEAN.md#can-a-private-block-give-back-a-note) fixed one private leaf. Here allow an arbitrary new partial message across an entire forest, including changes across every leaf. A placement is legal if it separates from each old message at a jointly occupied pitch. Keep old messages intact.

## A missing branch that can be filled

Consider the 21-block encoded private leaf in the [Ocean audit](OCEAN_AUDIT.md#prefixes-and-the-rate). Thirty words common to roles B and N are separated from each other and every remaining leaf word. The original prefix operation allows up to twenty of them followed by an ordinary word. **Add every string of 21 common words to both B and N** before forming the derived roles, updating all aliases by the same unions. Any old occupied choice has an ordinary word where the new string has a common word. Two distinct new strings separate at their first difference. No required comparison separates B from N or two roles inheriting the same common word. These leaves are private and never substituted into public reference coordinates.

Consequently at the exact audit block price $z=t^{-5}\sum_{j=0}^{12}(2t^{-5})^j$, this adds $(30z)^{21}$ to each of B and N on such a leaf, with no loss elsewhere. This is a strict positive addition to the already checked terminal family since BBB descends through BB to an encoded leaf, all B choices are nonempty and no old choice is removed. This very small gain concerns the partial family at a fixed price. It does not certify a new decimal endpoint.

## A complete private forest before substitutions

Use any three finite ordered binary trees, either orientation at each leaf, the ordinary no-slot join of the audit and its 18 terminal triples. Initially use full five-note seed words including the two exits. A role is a set of partial words. Concatenation takes arbitrary independent choices in the children. A star denotes one completely empty interval.

**After these choices no new partial message can be inserted.** This remains true if leaves are replaced by complete prefix trees as below. There is no restriction on the new message's alphabet, locations, number of fixed notes or dependence across sites. This is maximality under insertion only.

A candidate touches a role if it fails to separate from some member. It suffices to consider fully specified candidates, since witnesses of separation survive every completion. An exhaustive five-note test gives the following six minimal sets of roles touched, before expanding aliases.

~~~
BN   ABV   BDH   DHV   AHV   ABD
~~~

In detail the 32 common words belong to B and N only and are isolated within the leaf alphabet. A candidate touching one has at least BN. All others have one of 25 possible contact sets, whose inclusion minima are the six above. These sets are invariant as a family under exchanging A with D and H with V.

Expand aliases exactly as in the audit. If the two child contact sets are $P,Q$, a parent role touches the candidate precisely when some term $uv$ in that role has $u\in P,v\in Q$, including the star in every set. This rule is monotone. Start with the expanded leaf sets, repeatedly adjoin all pairwise parent results and discard supersets. The [checker](../checks/contact.py) obtains seven minimal sets closed under this operation up to taking supersets. Induction covers arbitrary tree shapes. On all $7^3=343$ triples a terminal row is touched in all three positions. Taking the three witnesses together proves the claim. The checker also verifies the required separation relations independently at the leaf, join and terminal levels.

For a complete prefix version, reserve any subset of the 32 isolated choices as prefix symbols. Use up to $d-1$ of them before an ordinary choice from the reduced leaf, and include the all-prefix branch of length $d$ as BN. For any full candidate, at each step where a reserved choice is touched follow one such choice. If this continues to the end, BN is touched. At the first failure all original contacts are retained by the reduced leaf since no removed choice is touched. Thus the same induction applies. Nested prefixes can be completed by assigning unfinished branches BN, with each earlier step genuinely a reserved symbol. This statement about private coding does not modify the public signs or exits of the audited construction.

## Necessary loss at an active substitution

In the full private join, an active pair replaces the ordinary even and odd reference choices on a left interval by two families with extra space. Fix a candidate in the larger layout. If each occurrence preserves every reference contact of that candidate in its corresponding half, any old contact lifts through the replacement. The reason is that each product term uses just one choice on the interval, with its own reserved auxiliary space. The ordinary N,A,D roles still obey their reference recursion on exposed subtrees. Inducting up the three trees recovers a terminal contact. Hence for insertion into a forest with complete private leaves, some substitution must lose an actual reference contact. Losing one is necessary and may be insufficient. This argument does not assume that the 4,283-round family preserves all contacts.

Reproduce using the pinned file in the external Ocean directory.

~~~bash
python3 -I -B "$checks/contact.py" pairpass3/strongest.json
~~~

The exhaustive step is specific to the physical heptagon lists. No uniform obstruction to capacity follows for other codes or calibration graphs.
