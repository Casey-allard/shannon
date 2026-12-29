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
