# Testing the rate of Ocean

[Pulikkoonattu and Shivaram, pinned input](https://github.com/geekymode/shannon_capacity_graph_c7/tree/10a932dacede34df40c42ff605f6d847c3bb9eff/experiments/c7-cascade/ocean_325885888350982) · [Public status](https://teorth.github.io/optimizationproblems/constants/9a.html) · [Replay wrapper](../checks/ocean_route.py)

**Historical first replay.** The [subsequent independent audit](OCEAN_AUDIT.md) supersedes this provisional status. The construction, schedules and arithmetic routines are the authors'. We varied the depth and rate. Unlike the [Champagne audit](EXTERNAL.md), in this first replay we had not independently reconstructed every public substitution. A successful arithmetic replay cannot alone validate that logic. No new unconditional project endpoint is claimed.

## Shortening and extending

Take the first $d$ routes, reusing the last route if $d>2247$. Keep the terminal forest and every option unchanged. Zenith checks the same slot counts on every route. Each entry reads only the preceding round. At each join keep a common private placement for both parts of a call and the same suffix for comparisons requiring it. Unrelated calls can use disjoint spare coordinates padded by stars. The ordinary even reference is fixed. The sign rotation and unturned partition each put the second part outside the required reference. Completing free positions preserves separation already present elsewhere. Apply the 30-symbol prefix only at private leaves never exposed to a public substitution. Apply the two universal exits on all occupied blocks in aligned positions. Each prefix family is finite and separated at the first differing exit or at the final ordinary symbol. These arguments and a separate review support arbitrary finite depths, subject to Ocean's option-level checks.

Let $W_d(t)=\sum_w t^{-f(w)}$ over the resulting partial words with $f$ fixed pitches. If the layout is valid and $W_d(t)>1$, filling the free positions proves $\Theta>t$ by the [finite recurrence](EXTERNAL.md). Do not infer monotonicity in $d$. The first run used Ocean's integer recurrence at $t=3.25885888350983$, printing the terminal weight at intermediate rounds and clearing the caches between rounds. Here are the lower-rounded excess numerators at scale $10^{50}$.

| Depth | Excess numerator |
|---:|---:|
| 1900 | -318565510231456942049316029369459010255815292 |
| 1950 | 38546309211062403296504019112077032842818116 |
| 2247 | 2500573462950326867448134708375976434428855671 |

The positive values give a conditional improvement of $10^{-14}$ over the public figure. A negative lower enclosure proves nothing. The interval between two rounded lower values is useful for choosing another rate to test. It does not certify extrapolation, even though the exact weight is convex.

## Can a private block give back a note?

Instead of requiring whole free blocks, remove one pitch from each of one or two new rows at a single encoded private leaf. This breaks the intact-block hypothesis of the fixed cover. Keep the two universal exits, the 30 private escapes, the other labels and every mandatory comparison in the full join relation fixed. For each of the 14 labels and both orientations, a line is legal externally iff all seven fillings avoid the forbidden words. Test each legal line and every separated pair. Delete exactly the old words confusable with the proposed lines. Then permit arbitrary full replacements compatible with the retained words, the lines and all external obligations. The gain is computed on the final nonescape block. The omitted pitch can be left free in every prefix case.

If $k$ words were removed and $\ell$ lines added, a strict gain needs $r+\ell t>k$ for $r$ full refills. For $3<t<3.5$ this is $r\ge k-3\ell$. Bucket each admissible refill by its first old blocker. All its blockers must be among the deletions. Enumerate all separated subsets up to the required size by choosing a first element and retaining only compatible later elements. **None of the 3,013,947 label-orientation and line choices works.** Counts include repeated equivalent labels. A control with old words 0, 2 and 4 on one open line detects the gain. Additional deletions, changes to multiple labels or a different escape policy are outside this calculation.

## Reproduction

Use a clean copy of the pinned Ocean directory as the absolute path in OCEAN. The wrapper hashes the manifest and inputs, writes only a temporary schedule and rate and invokes the authors' unmodified integer checker. Run from the campaign with the project environment.

~~~bash
python3 -B checks/ocean_route.py "$OCEAN" 1950 325885888350983
python3 -B checks/ocean_route.py "$OCEAN" 2247 325885888350983
tmp=$(mktemp -d)
python3 -B checks/ocean_lines.py "$OCEAN/pairpass3/strongest.json" > "$tmp/domain"
clang++ -O3 -std=c++17 checks/ocean_lines.cpp -o "$tmp/lines"
"$tmp/lines" < "$tmp/domain"
unlink "$tmp/lines"
unlink "$tmp/domain"
rmdir "$tmp"
~~~
