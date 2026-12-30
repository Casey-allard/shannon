# Passing the occupied-list test at any attainable rate

[Vacancy span](VACANCY_SPAN.md) requires all but a vanishing fraction of messages to see a list spanning the handle, on every bounded block of the main coordinates after normalization. The same auxiliary words can supply all these contacts. Unlike [selective erasure](RECORD.md), the support test never charges how many words depend on each supplier. The following construction works at any attainable rate, including the unknown capacity.

## Construction

Take a separated length-d code A of size $m>1$. Use N copies with block distance greater than $2r$, where $1\le r=o(N)$. A greedy choice of centers in $A^N$ retains at least
$$
 m^N\Big/\sum_{i=0}^{2r}\binom Ni(m-1)^i.
$$
The log loss is $o(Nd)$ even for varying d since $\log m\le d\log7$. Write $n=Nd$. For each center x use all y that change at most r physical positions of x and separate from x. Their number L is independent of x by translation and at most $\sum_{i=1}^r\binom ni6^i$. Thus $q=\lceil\log_2 L\rceil=o(n)$. Let $p=q+\lceil\sqrt n\rceil$. Assign distinct $t_y\in\{-1,1\}^q$ within each center. Send
$$
 (x,b,0^q)\quad(b\in\{-1,1\}^p),\qquad
 (y,0^p,t_y)\quad\text{for each such y}.
$$
Within each kind the tags separate distinct words of one center. Across kinds the tags are always confusable and the main words separate. Between centers at least one differing block remains unchanged on both sides. This checks the original channel on all pairs. The helper fraction is at most $2^{-\lceil\sqrt n\rceil}$. Both extra lengths are sublinear. The resulting log rate differs from $\log(m)/d$ by $o(1)$. One can take a sequence of optimal base powers and let N grow to realize the capacity in the limit, without presupposing its value.

## Every block at once

For every central message and every nonempty block J of at most r main letters, the exterior list contains the original J label and **every** label separated from it. Just change those positions and take the corresponding helper. The five vectors at one letter consisting of the original and its four separated alternatives are a basis by [the path Gram calculation](CONTACT_ODDS.md#local-test-and-missing-rectangles). Their product basis is entirely present. In fact the span is the full physical space. The same central messages work on all these blocks with no exception depending on J.

This answers the occupied-list question even with growing r. It does not establish any sufficiency result. In particular the rate argument only reproduces what is supplied as input.

## Two failures that distinguish the stronger tests

* On any single main letter, after removing all helpers the exterior list of each central message reduces to its own label. Distinct central tags at the same center separate and other centers differ on more than two blocks. For each fixed label take its central messages as U. They are independent in the contact graph. The defect after deletion is $1-1/T$ on U. Some such U has at least one seventh of central mass. The [deletion inequality](COLOR_PRESSURE.md#what-deleting-suppliers-costs) fails by a constant at unit weights as the penalty tends to zero. This diagnoses these specific words, not every possible normalization of them.
* Even before deletion the test on **unused** positions detects the tags. Remove any one main site. Take the central exteriors and fix the first of the p tag symbols to 3, retaining both choices of every remaining bit. This is still independent by the center distance and remaining bits. It is separated from every original exterior at that first tag, since 3 separates from $0,1,-1$. All its lists are empty and it has half the central size. This violates the vanishing exterior conclusion at unit weights. The constructed family was never claimed to maximize the weighted objective.

[Finite replay](../checks/shared_helpers.py) checks the construction with overlapping two-site tests. The unrestricted proof uses the construction above, not extrapolation of that example.
