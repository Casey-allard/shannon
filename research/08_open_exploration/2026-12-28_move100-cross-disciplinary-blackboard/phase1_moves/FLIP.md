# A change of phase at a chosen position

The [707-word code](THREE.md#a-construction-on-707-words) committed two sites at a time. Keep exactly those physical groups but vary the stopping position. This raises the proved rate of this subalphabet from above 367.0373 to **above 367.452343** per five-note block. The [full Ocean lower benchmark](OCEAN_AUDIT.md) exceeds 367.5596.

## Construction

Set aside the 32 common words. In the order of THREE, let the neutral group be 0, markers $M_0,M_1$ be 1,4 and backgrounds $H_0,H_1$ be 3,2. The neutral and marker groups have size $k=5$ each and backgrounds have size $335-k$. Each group is internally separated. The neutral separates from either background, markers separate from each other across signs and $M_s$ separates from $H_s$. Use only these guarantees.

Fix a window of $n$ blocks. For each prescribed group at a site allow all members independently. Choose one of these patterns.

* At position $i$ put $M_s$. Before it use $H_{1-s}$ and after it use $H_s$ through position $n$. Allow either sign and every position.
* At positions $i<j$ put neutral words. Use $H_0$ everywhere else through $j$ and finish at $j$.

Two first-kind patterns marked at the same position separate by sign or by an internal choice. For positions $i<j$ and signs $s,t$, if $s=t$ they separate at $j$, otherwise at $i$. Against a second-kind pattern at least one neutral sees a background. Two different neutral pairs separate at the first differing membership, before either pattern has ended or on its last site. Consequently one can start a fresh code immediately after a finish without telling the decoder when this happened.

At candidate noncore rate $r$ put $h=(335-k)/r$ and $z=k/r$. The sum of inverse powers by length is
$$
 F_n=2nz h^{n-1}+z^2\sum_{j=2}^n(j-1)h^{j-2}.
$$
The [integer and rational checks](../checks/ocean_cover.py) give $F_{112}>1$ at $r=335.452343$. Run the same command as in THREE. By continuity increase $r$ slightly. For length $m\ge n$ take the union of all patterns with arbitrary noncore suffix codes of the remaining lengths. Induction from the first $n$ lengths gives at least $c r^m$ choices for a fixed $c>0$. Restoring common sites by the binomial theorem gives $c(32+r)^m$.

## Where this particular formula runs out

At $r=3.258858884^5-32$ the best window lengths for $k=5,6,7$ are respectively 108, 93 and 81. Only seven crosses one. The checker compares both neighbors exactly, sufficient because
$$
 F_{n+1}-F_n=z h^{n-1}[2h-n(2(1-h)-z)]
$$
has just one sign change. Six and seven are hypothetical group sizes.

Allow any five-note word to be neutral, even one touching multiple words of either seed. If both seeds are retained as their marker and background partitions plus common words, each neutral must touch only markers on each side. Hence its two seed neighborhoods must be cross separated. The checker exhausts all 16,807 words and finds exactly the ten alternatives $J$ pass. Their five edges force $k\le5$ for these seeds. A different decoding pattern can use more information than the group separations. The window calculation gives no upper bound on such codes. All numerical statements are specific to these lists or the indicated hypothetical sizes.

## Optimizing the rule over the movable seeds

Allow both seeds independently to be any of the four rotations and any of their 243 [full single-block transversals](ESCAPE.md#the-alternatives). Allow any common core of size $s$, unequal nonempty marker groups of sizes $a\le b$ after relabeling, and a nonempty neutral group of size $k$ from the entire channel. Each remaining seed is partitioned into its markers and background. Require the same group separations as above, including common words separated from every noncore choice. Use one such assignment throughout a window and either background on the nonneutral sites of the two-neutral patterns. This optimizes the **stated recurrence**, with its independent full groups. Jointly chosen subgroups across sites and other patterns are outside the optimization.

The best rate is exactly $32+r_*$, where $F_{112}(r_*)=1$ with $k=5$ in the original formula and
$$
335.452343<r_*<335.452344.
$$
In particular the seemingly available extra neutral choices after rearrangement cannot reach Ocean this way.

### Necessary counts

Write $J$ for the ten alternatives and $p_i(j)$ for the unique original neighbor of $j\in J$ in seed $i$. Each of the five conflict edges of $J$ allows at most one of its endpoints to replace its neighbor per seed. The remaining 357 fixed words on each side never change.

For a potential neutral word $x$, all its closed neighbors in each modified seed must be markers. Therefore the two sets of neighbors must be cross separated. The [checker](../checks/flip_opt.py) enumerates all possible neighborhoods by intersecting the three options on each edge with the closed neighborhood of $x$ before forming products. A conflict between fixed words permits immediate rejection. Rotation and exchange of sides reduce the cases to relative rotations 0, 1, 2. Only 1 admits candidates, exactly the 30 words
$$
j,\ p_0(j),\ p_1(j)\qquad(j\in J).
$$
A neutral group uses at most one from each triple. The two original endpoints could both be absent only by replacing both with $j$, which would put $j$ in both marker groups. This proves $k\le10$.

Each neutral $j$ or $p_i(j)$ requires the corresponding slot on side $i$ as a marker, whether it now contains $p_i(j)$ or $j$. For any nonempty set of $t$ neutral endpoints from the opposite side, the checker finds at least $t+4$ neighbors in the fixed part of side $i$. These are additional compulsory markers. Thus $a,b\ge k$ and $a+b\ge 2k+4$ if any endpoint occurs. If all neutrals lie in $J$, at most five can be chosen. There are only 32 original common words, so at least $s-32$ core words must be in $J$, each excluding its entire edge from neutral use. Hence $s\le37$ and in this case $k\le\min(5,37-s)$.

The two modified seeds always have a perfect matching by closed confusability. The checker builds one on the fixed parts and ten mutually disjoint alternating paths from $p_0(j)$ to $p_1(j)$ through matched pairs there. If neither endpoint changes, switch the matching along its path to include both. Otherwise the two new slot contents touch each other directly. Each common word has to match itself since both seeds are separated. Markers cannot match each other. Consequently $a+b\le m=367-s$.

### All window lengths by convexity

For noncore rate $r=m+0.452343$ put $x=(m-a)/r$, $y=(m-b)/r$. The largest pattern mass with these counts is
$$
 B_n=\frac{a+b}{r}\sum_{i=0}^{n-1} x^i y^{n-1-i}
 +\frac{k^2}{r^2}\sum_{j=2}^n(j-1)x^{j-2}.
$$
The second term uses the larger background, which suffices for decoding. With $c=(k/(a+0.452343))^2<1$ the normalized slack is
$$
 (1-B_n)x^{1-n}=(1-c)x^{1-n}+c[x+n(1-x)]
 -\frac{a+b}{r}\sum_{i=0}^{n-1}(y/x)^i.
$$
It is convex on the nonnegative integers since $0<y\le x<1$. Once the slack so normalized stops decreasing it cannot become smaller later. The integer check scales $1-B_n$ by $(10^6r)^n$ and compares successive values with the corresponding factor $10^6rx$. It uses the largest allowed $k$ for each triple by monotonicity, reducing five to four for the separately evaluated winning counts.

Of 1,154,934 triples only $(m,a,b)=(335,5,5)$ with $k=5$ can cross one. There $n=112$ crosses and both neighbors fail, so the sign change formula excludes all other lengths. The winning mass decreases strictly in rate, giving the stated root. The computation uses only the pinned seed. From the external Ocean directory run

~~~bash
python3 -I -B "$checks/flip_opt.py" pairpass3/strongest.json
~~~

This calculation relies on the heptagon lists. It gives no ceiling for unrestricted codes or for the weighted pentagon with arbitrary schedules.
